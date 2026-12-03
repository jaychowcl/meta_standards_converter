# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Unified request orchestration; handlers and domain services perform conversion."""

from __future__ import annotations
from meta_standards_converter.distribution import metadata_distribution
from meta_standards_converter.conversion_logging import logged_conversion, measured
import os
from meta_standards_converter.conversion_logging import stage, item_scope, emit, statistics, bind
import tempfile
from collections.abc import Mapping
from contextlib import ExitStack
from dataclasses import replace
from pathlib import Path
from urllib.parse import urlsplit

from meta_standards_converter.runtime_contracts import get_resource_profile
from meta_standards_converter.retrieval import RetrievalPolicy, RetrievalService
from meta_standards_converter.sources.json import SourceLoadResult
from .contracts import (
    ConversionBatchResult,
    ConversionItemResult,
    Diagnostic,
    InputError,
)
from .discovery import (
    _local_magetab_inputs,
    detect,
    expand,
    kind_name,
    manifest_specs,
    is_url,
    read_text,
    xml_kind,
)
from .handlers import default_handlers
from .options import METADATA_INPUTS, METADATA_TARGETS, TARGETS, INPUT, OUTPUT, RUNTIME_DEFAULTS, settings
from .publication import publish_jsons, publish_tables, publish_magetab
from .routes import select_route
from .requests import (PreparationPolicy, RuntimeOptions, input_settings,
                       output_settings, merge_input_options)
from . import outcomes
from meta_standards_converter.sources.contracts import RequestMetrics
from meta_standards_converter.sources.errors import MetadataSourceError


def source_label(source):
    if isinstance(source, (str, os.PathLike)):
        value = str(source)
        if value.lstrip().startswith(("{", "[", "<")):
            return "inline document"
        if is_url(value):
            url = urlsplit(value)
            return f'{url.scheme}://{url.hostname or ""}{url.path}'
        return value
    if isinstance(source, (tuple, list)):
        return "input collection"
    return type(source).__name__


class ExecutionContext:
    def __init__(self, converter, runtime, target, outfile, outdir, stack):
        self.converter = converter
        self.runtime = runtime
        self.target = target
        self.outfile = Path(outfile) if outfile is not None else None
        self.outdir = Path(outdir) if outdir is not None else None
        self.destination = self.outfile or self.outdir
        self.stack = stack
        self.reserved = {Path(p).resolve() for p in runtime["reserved_paths"]}
        self.protected_inputs = set()
        self.input_options = {}
        self.output_options = {}
        self.profile = get_resource_profile(
            runtime["resource_profile"], overrides=runtime["resource_overrides"]
        )
        self.policy = RetrievalPolicy(
            resource_profile=self.profile,
            allowed_hosts=frozenset(runtime["allowed_hosts"]),
        )
        self._retrieval = None
        self._services = {}
        from meta_standards_converter.metadata.session import PreparationSession
        self.session = PreparationSession()
        from .preparation import MetadataPreparation
        self.preparer = MetadataPreparation(self)
        self.stage = "input"

    def service(self, key, factory):
        # Default instances are operation-local. Injected instances retain caller ownership.
        if key in self.converter.services:
            return self.converter.services[key]
        if key not in self._services:
            self._services[key] = factory()
        return self._services[key]

    def geo_source(self):
        from meta_standards_converter.sources.metadata import GEOMetadataSource
        return self.service("geo_source", lambda: GEOMetadataSource(resource_profile=self.profile))

    def ae_source(self):
        from meta_standards_converter.sources.metadata import MAGETabMetadataSource
        return self.service("ae_source", lambda: MAGETabMetadataSource(resource_profile=self.profile,
            allowed_hosts=self.runtime["allowed_hosts"]))

    def localize(self, source):
        source = str(source)
        if is_url(source):
            if self._retrieval is None:
                cache = self.stack.enter_context(
                    tempfile.TemporaryDirectory(prefix="msc-input-")
                )
                self._retrieval = self.service(
                    "retrieval", lambda: RetrievalService(cache, policy=self.policy)
                )
            return self._retrieval.localize(source)
        path = Path(source)
        if not path.exists():
            raise InputError("missing_file", "Input path does not exist")
        return str(path)

    def text(self, source):
        if isinstance(source, str) and source.lstrip().startswith("<"):
            if len(source.encode()) > self.profile.max_xml_bytes:
                raise InputError("input_too_large", "XML exceeds input byte limit")
            return source
        return read_text(self.localize(source), self.profile.max_xml_bytes)


class Converter:
    """Route validated input objects to supported destinations.

    ``services`` injects existing converters or sources by their documented names.
    ``handlers`` adds/replaces handlers implementing kind/probe/validate/load.
    """

    def __init__(self, *, services=None, handlers=None, metadata_only=False):
        self.metadata_only = metadata_only or metadata_distribution()
        self.services = dict(services or {})
        self._request_metrics = RequestMetrics()
        self.handlers = default_handlers()
        self.custom_handlers = tuple(handlers or ())
        if handlers:
            self.handlers.update({h.kind: h for h in self.custom_handlers})

    def metrics(self):
        """Cumulative requests made by this converter, including failed calls."""
        return self._request_metrics

    def screen_sample_taxon(self, accession, required_sample_taxon, *, resource_profile="standard"):
        """Return a sample scope decision and an operation-local converter reusing its sources."""
        from ...metadata.species import screen
        return screen(self, accession, required_sample_taxon, resource_profile)

    def retry_preparation_operation(self, request, *, resource_profile="standard"):
        """Perform the single provider operation bound to a saved preparation receipt."""
        from .repair import fetch_operation
        return fetch_operation(self, request, resource_profile)

    def retry_ena_file_report(self, descriptor, runs, *, resource_profile="standard"):
        """Retrieve verified file metadata for one previously recorded ENA operation."""
        from ...sources.insdc import INSDCWebfetcher
        source = self.services.get('insdc_fetcher') or INSDCWebfetcher(resource_profile=resource_profile)
        return source.retry_file_report(descriptor, runs)

    def _detect(self, source, context):
        matches = [
            handler.kind
            for handler in self.custom_handlers
            if handler.probe(source, context)
        ]
        if len(matches) > 1:
            raise InputError(
                "ambiguous_input", "Multiple registered handlers recognize the input"
            )
        return (
            matches[0]
            if matches
            else detect(source, context.runtime, context.profile.max_xml_bytes)
        )

    @logged_conversion
    def convert(
        self,
        input=None,
        outdir=None,
        *,
        out_type,
        in_type="auto",
        preparation: PreparationPolicy | None = None,
        outfile=None,
        input_manifest=None,
        input_options=None,
        output_options=None,
        runtime: RuntimeOptions | None = None,
    ):
        from meta_standards_converter.diagnostics import RequestError
        try:
            if out_type not in (METADATA_TARGETS if self.metadata_only else TARGETS):
                raise ValueError(f"Unsupported output type: {out_type}")
            forced = None if in_type == "auto" else kind_name(in_type)
            preparation = PreparationPolicy() if preparation is None else preparation
            runtime = RuntimeOptions() if runtime is None else runtime
            if not isinstance(preparation, PreparationPolicy):
                raise TypeError("preparation must be a PreparationPolicy")
            if not isinstance(runtime, RuntimeOptions):
                raise TypeError("runtime must be RuntimeOptions")
            runtime = runtime.to_dict()
            if outfile is not None and outdir is not None:
                raise ValueError("outfile and outdir are mutually exclusive")
            if outfile is not None and out_type == "magetab":
                raise ValueError("MAGE-TAB writes an IDF and an SDRF. Choose a folder with --out FOLDER.")
            if self.metadata_only and (runtime["allow_processing"] or forced and forced not in METADATA_INPUTS):
                raise ValueError("Unsupported option for metadata conversion")
            base_input = input_settings(input_options)
            base_output = settings(output_options, OUTPUT[out_type], "output options")
        except (ValueError, TypeError) as error:
            raise RequestError(str(error)) from error
        result = ConversionBatchResult()
        with ExitStack() as stack:
            context = ExecutionContext(self, runtime, out_type, outfile, outdir, stack)
            planned = self._plan(input, input_manifest, forced, base_input, base_output,
                                 preparation, runtime, out_type, outfile, outdir, context)
            try:
                self._run_items(planned, context, result)
            except KeyboardInterrupt:
                for index, (spec, _, _, _, _, _, item_id, _) in enumerate(planned[len(result.items):], len(result.items) + 1):
                    pending = ConversionItemResult(item_id, source_label(spec.sources), status="skipped", execution="skipped")
                    with item_scope(pending, index=index, total=len(planned)):
                        pending.diagnostics.append(Diagnostic("interrupted_before_start", "Interrupted before this input started.",
                                                              "discovery", "info"))
                raise
        return result

    def _run_items(self, planned, context, result):
        runtime, out_type = context.runtime, context.target
        emit("batch_planned", inputs=len(planned))
        seen = {}
        stopped = False
        from meta_standards_converter.metadata.retrieval_budget import _budget_scope, _without_budget
        from meta_standards_converter.metadata.retrieval_budget import _BudgetExhausted
        from meta_standards_converter.provider_issues import collect_provider_issues
        from meta_standards_converter.magetab.findings import collect_findings
        for spec, kind, chosen, inp, out, error, item_id, preparation in planned:
            item = ConversionItemResult(
                item_id,
                source_label(spec.sources),
                in_type=kind,
                forced=bool(chosen),
                provider=kind.split("_")[0] if kind in {"sra_accession", "ena_accession"} else None,
            )
            result.items.append(item)
            with item_scope(item, total=len(planned), index=len(result.items)), collect_provider_issues(item), collect_findings(item.diagnostics), _budget_scope(
                runtime['metadata_timeout_seconds'], runtime['metadata_max_requests']):
                sources = (
                    spec.sources
                    if isinstance(spec.sources, (list, tuple))
                    else [spec.sources]
                )
                item.origins = tuple(source_label(source) for source in sources)
                if stopped:
                    item.status = "skipped"
                    item.execution = "skipped"
                    item.diagnostics.append(
                        Diagnostic("fail_fast", "Not attempted after previous failure")
                    )
                    continue
                context.preparation_policy = preparation
                context.input_options = inp
                context.output_options = out
                context.stage = "input"
                metrics_before = outcomes.snapshot(context)
                try:
                    if error is not None:
                        raise error
                    if isinstance(spec.sources, (str, os.PathLike)) and not str(
                        spec.sources
                    ).lstrip().startswith(("{", "[", "<")):
                        key = (
                            (
                                str(Path(spec.sources).resolve())
                                if not is_url(str(spec.sources))
                                else str(spec.sources)
                            ),
                            kind,
                        )
                        configuration = repr((inp, out, preparation, spec.companions, spec.metadata))
                        if key in seen:
                            if seen[key] != configuration:
                                raise InputError(
                                    "conflicting_input",
                                    "The same source has conflicting settings or bindings",
                                )
                            item.status = "skipped"
                            item.execution = "skipped"
                            item.diagnostics.append(
                                Diagnostic(
                                    "duplicate_input",
                                    "Duplicate input was not converted twice",
                                    "discovery",
                                    "warning",
                                )
                            )
                            continue
                        seen[key] = configuration
                    if kind == "remote_xml":
                        kind = xml_kind(context.text(spec.sources))
                        item.in_type = kind
                    if kind not in self.handlers:
                        raise InputError(
                            "unsupported_input", "No registered input handler"
                        )
                    context.stage = "load"
                    self.handlers[kind].validate(spec, context)
                    loaded = self.handlers[kind].load(spec, context)
                    sources = (
                        spec.sources
                        if isinstance(spec.sources, (list, tuple))
                        else [spec.sources]
                    )
                    loaded.origins = tuple(source_label(source) for source in sources)
                    loaded.companions = dict(spec.companions)
                    item.provider = loaded.provider
                    if getattr(loaded, '_native_failure', None) is not None:
                        item.error, item.retry_at = outcomes.failure(
                            loaded._native_failure, stage='load',
                            provider=item.provider, item_id=item.id)
                    bind(provider=loaded.provider)
                    item.content_id = loaded.content_id
                    item.origins = loaded.origins
                    item.companions = {
                        key: (
                            [source_label(v) for v in value]
                            if isinstance(value, (list, tuple))
                            else source_label(value)
                        )
                        for key, value in spec.companions.items()
                    }
                    route, item.route = select_route(loaded, kind, out_type)
                    emit("route_selected", level="DEBUG", provider=loaded.provider, route=list(item.route), **statistics(loaded.metadata))
                    item.diagnostics.extend(loaded.diagnostics)
                    loaded = self._prepare(loaded, context, item)
                    if loaded.metadata is not None:
                        from meta_standards_converter.sources.receipts import conversion_records, status_axes
                        item.dataset_outcomes = conversion_records(loaded.metadata.groups, item)
                        source = status_axes([stage for group in loaded.metadata.groups for stage in group.source_history])
                        publication = status_axes([stage for record in item.dataset_outcomes.values()
                                                   for stage in record["history"]])["publication"]
                        item.publication = publication
                    else:
                        source = {}
                    context.stage = "conversion"
                    with _without_budget():
                        self._export(loaded, context, item, route)
                    item.execution = "succeeded"
                    incomplete = any(
                        d.code
                        in {
                            "source_partial",
                            "source_fallback",
                            "source_failed",
                            "conversion_partial",
                            "sample_skipped",
                        }
                        for d in item.diagnostics
                    )
                    invalid = any(
                        d.code == "projection_invalid" or
                        (d.code.startswith("integrity_") and d.severity == "error") for d in item.diagnostics
                    )
                    incomplete = incomplete or source.get("completeness") in {"partial", "empty"}
                    invalid = invalid or source.get("validation") == "invalid"
                    item.completeness = "partial" if incomplete else "complete"
                    item.validation = "invalid" if invalid else "valid"
                    item.status = "partial" if incomplete or invalid or item.publication in {"blocked", "review_required"} else "complete"
                except Exception as exc:
                    item.diagnostics.extend(getattr(exc, '_msc_source_diagnostics', ()))
                    item.error, item.retry_at = outcomes.failure(
                        exc, stage=context.stage, provider=item.provider,
                        item_id=item.id,
                    )
                    item.status = "failed"
                    item.execution = "failed"
                    item.completeness = "partial" if item.artifacts else "unknown"
                    from meta_standards_converter.diagnostics import diagnose
                    diagnostic = diagnose(exc, stage=context.stage, provider=item.provider,
                                          item_id=item.id, location=(context.destination if context.stage == 'publication' else None) or item.source)
                    if isinstance(exc, MetadataSourceError):
                        item.provider = exc.provider
                    code = diagnostic.code
                    item.diagnostics.append(diagnostic)
                    if code in {
                        "type_mismatch",
                        "invalid_accession",
                        "invalid_metadata",
                        "projection_invalid",
                    }:
                        item.validation = "invalid"
                    stopped = runtime["fail_fast"]
                finally:
                    item.metrics = outcomes.delta(metrics_before, outcomes.snapshot(context))
                    self._request_metrics = outcomes.add(self._request_metrics, item.metrics)

    def _plan(self, input, input_manifest, forced, base_input, base_output,
              preparation, runtime, out_type, outfile, outdir, context):
        with stage("discovery") as discovery:
            declared = (
                manifest_specs(input_manifest, context.profile.max_xml_bytes)
                if input_manifest is not None
                else []
            )
            companion_paths = [
                v
                for spec in declared
                for value in spec.companions.values()
                for v in (value if isinstance(value, (list, tuple)) else [value])
                if isinstance(v, (str, Path)) and not is_url(str(v))
            ]
            declared_paths = [
                v
                for spec in declared
                for v in (
                    spec.sources
                    if isinstance(spec.sources, (list, tuple))
                    else [spec.sources]
                )
                if isinstance(v, (str, Path))
                and not is_url(str(v))
                and not str(v).lstrip().startswith(("{", "[", "<"))
            ]
            specs = declared + expand(
                input,
                runtime,
                output_directory=outdir,
                excluded=(
                    outfile,
                    input_manifest if isinstance(input_manifest, (str, Path)) else None,
                    *companion_paths,
                    *declared_paths,
                    *runtime["reserved_paths"],
                ),
            )
            # Manifest-owned paths must not be discovered again from the accompanying directory.
            owned = {
                str(Path(v).resolve())
                for s in declared
                for v in (
                    s.sources if isinstance(s.sources, (list, tuple)) else [s.sources]
                )
                if isinstance(v, (str, Path)) and not is_url(str(v))
            }
            specs = declared + [
                s
                for s in specs[len(declared) :]
                if not (
                    isinstance(s.sources, (str, Path))
                    and not is_url(str(s.sources))
                    and str(s.sources)[:1] not in "{[<"
                    and str(Path(s.sources).resolve()) in owned
                )
            ]
            if not specs:
                raise ValueError("At least one input or manifest entry is required")
            if outfile is not None and len(specs) > 1:
                raise ValueError("Multiple inputs need an output folder. Choose one with --out FOLDER.")
            planned = []
            ids = set()
            for index, spec in enumerate(specs, 1):
                if not isinstance(spec.companions, Mapping):
                    raise TypeError("companions must be a mapping")
                allowed_companions = {"idf", "sdrf", "features", "barcodes"}
                if set(spec.companions) - allowed_companions:
                    raise ValueError("Unknown companion role")
                chosen = kind_name(spec.in_type) or forced
                if self.metadata_only and chosen and chosen not in METADATA_INPUTS:
                    raise ValueError(f"Unsupported metadata input type: {chosen}")
                inp = merge_input_options(base_input, spec.input_options)
                out = settings(
                    base_output | output_settings(spec.output_options, out_type, partial=True),
                    OUTPUT[out_type],
                    "output options",
                )
                policy = spec.preparation if spec.preparation is not None else preparation
                if not isinstance(policy, PreparationPolicy):
                    raise TypeError("InputSpec.preparation must be a PreparationPolicy")
                error = None
                kind = chosen
                if kind is None:
                    try:
                        kind = self._detect(spec.sources, context)
                    except Exception as exc:
                        error = exc
                if self.metadata_only and kind and kind not in METADATA_INPUTS and kind != "remote_xml":
                    error = InputError("unsupported_input", f"Unsupported metadata input type: {kind}")
                if kind in INPUT:
                    settings(inp, INPUT[kind], f"{kind} input options")
                    if kind == 'magetab' and (outdir or outfile) and error is None:
                        try:
                            input_paths = _local_magetab_inputs(spec, inp, context.profile.max_xml_bytes, forced=True)
                            context.protected_inputs.update(p for p in input_paths if p.is_file())
                        except (ValueError, OSError) as exc:
                            error = exc
                    companion_roles = {
                        "magetab": {"idf", "sdrf"},
                        "matrix": {"features", "barcodes"},
                    }.get(kind, set())
                    if set(spec.companions) - companion_roles:
                        raise ValueError(f"Irrelevant companions for {kind}")
                    if spec.metadata is not None and kind not in {
                        "matrix",
                        "fastq",
                        "h5ad",
                        "anndata",
                    }:
                        raise ValueError(
                            f"Explicit metadata is not applicable to {kind}"
                        )
                if kind in {"h5ad", "anndata"} and out_type in {"h5ad", "obs"}:
                    settings(
                        out,
                        {"include_var", "include_uns"} if out_type == "obs" else set(),
                        "standalone expression options",
                    )
                if (
                    kind == "matrix"
                    and spec.metadata is None
                    and out_type in {"h5ad", "obs"}
                ):
                    settings(
                        out,
                        (
                            {"matrix_orientation", "include_var", "include_uns"}
                            if out_type == "obs"
                            else {"matrix_orientation"}
                        ),
                        "standalone matrix options",
                    )
                    if (
                        "orientation" in inp
                        and "matrix_orientation" in out
                        and inp["orientation"] != out["matrix_orientation"]
                    ):
                        raise ValueError("Conflicting matrix orientations")
                    if "matrix_orientation" in out:
                        inp["orientation"] = out["matrix_orientation"]
                item_id = spec.id or f"input_{index}"
                if not isinstance(item_id, str) or not item_id or item_id in ids:
                    raise ValueError("Input IDs must be unique nonempty strings")
                ids.add(item_id)
                planned.append((spec, kind, chosen, inp, out, error, item_id, policy))
            discovery.update(inputs=len(planned))
        return planned

    def _prepare(self, loaded, context, item):
        if loaded.metadata is not None:
            context.stage = "validation"
            issues = loaded.metadata.diagnostics
            item.diagnostics.extend(
                Diagnostic(
                    (
                        "metadata_warning"
                        if d.severity == "warning"
                        else "invalid_metadata"
                    ),
                    f"{d.path}: {d.message}",
                    "validation",
                    d.severity,
                    dataset_id=loaded.metadata.groups[0].dataset_id if len(loaded.metadata.groups) == 1 else None,
                    field=d.code.replace('_', ' '), location=d.path,
                )
                for d in issues
            )
            if any(d.severity == "error" for d in issues):
                raise InputError(
                    "invalid_metadata",
                    "Metadata failed structural or reference validation",
                )
            from .validation import validate_metadata
            validate_metadata(loaded.metadata)
            item.dataset_ids = tuple(
                g.dataset_id for g in loaded.metadata.groups
            )
            item.diagnostics.extend(
                Diagnostic("source_warning", w, "load", "warning")
                for w in loaded.metadata.warnings
                if not any(d.message == w for d in loaded.diagnostics)
            )
        context.stage = "preparation"
        before = len(loaded.diagnostics)
        loaded = context.preparer.prepare(loaded)
        item.provider = loaded.provider
        bind(provider=loaded.provider)
        item.preparation = loaded.preparation
        item.diagnostics.extend(loaded.diagnostics[before:])
        if loaded.metadata is not None:
            item.dataset_ids = tuple(g.dataset_id for g in loaded.metadata.groups)
            validate_metadata(loaded.metadata)
            from meta_standards_converter.metadata.curation import assess_curation
            for group in loaded.metadata.groups:
                for index, package in enumerate(group.packages):
                    item.diagnostics.extend(assess_curation(package, dataset_id=group.dataset_id,
                        provider=loaded.provider, package_index=index, preparation=item.preparation))
        return loaded

    @measured("conversion")
    @measured("export")
    def _export(self, loaded, context, item, route):
        target = context.target
        options = context.output_options
        if route.service == "direct_magetab":
            publish_magetab(loaded.direct_magetab, context, item)
            return
        if route.service == "expression":
            from .expression import export_expression

            export_expression(loaded, context, item)
            return
        if loaded.metadata is None:
            raise InputError(
                "metadata_required",
                "Destination requires supplied or valid embedded MSC metadata",
            )
        groups = loaded.metadata.groups
        if route.service == "json":
            publish_jsons(groups, context, item)
            return
        if route.service == "magetab":
            from meta_standards_converter.magetab.exporter import MAGETabExporter
            exporter = context.service("magetab_exporter", MAGETabExporter)
            tables = exporter.render(loaded.metadata, **options)
            publish_magetab(tables, context, item)
            return
        from meta_standards_converter.converters.json2tsv import JSON2TSVConverter

        converter = context.service("json2tsv", JSON2TSVConverter)
        # A freshly parsed deposit has no earlier MSC event. Its first recorded
        # conversion supplies the same sample status before and after save.
        groups = tuple(
            group if group.source_history else replace(
                group, source_history=tuple(item.dataset_outcomes[group.dataset_id]["history"])
            )
            for group in groups
        )
        aggregate = options.get("aggregate", False)
        selection = (
            [(item.id, replace(loaded.metadata, groups=groups))]
            if aggregate
            else [
                (
                    g.dataset_id,
                    SourceLoadResult(
                        (g,), loaded.metadata.warnings, loaded.metadata.diagnostics
                    ),
                )
                for g in groups
            ]
        )
        tables = {}
        for name, source in selection:
            table = converter.project_loaded(
                source, **{k: v for k, v in options.items() if k != "aggregate"}
            )
            item.diagnostics.extend(
                Diagnostic("projection_warning", w, "projection", "warning")
                for w in table.warnings
            )
            item.diagnostics.extend(
                Diagnostic("projection_invalid", e, "projection") for e in table.errors
            )
            tables[name] = table
        publish_tables(tables, context, item)
