# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Terminal interface to the unified Converter; domain behavior stays in the API."""

import argparse
from dataclasses import asdict, is_dataclass
import json
import logging
import os
from pathlib import Path
import sys

from meta_standards_converter.distribution import metadata_distribution
from meta_standards_converter.converters import Converter, PreparationPolicy, RuntimeOptions
from meta_standards_converter.converters.unified.discovery import (
    ALIASES, KINDS, _local_magetab_inputs, expand, is_url, manifest_specs,
)
from meta_standards_converter.converters.unified.options import METADATA_INPUTS, METADATA_TARGETS, TARGETS, INPUT, RUNTIME_DEFAULTS
from meta_standards_converter.converters.unified.publication import atomic_write
from meta_standards_converter.runtime_contracts import get_resource_profile
from .common import (
    add_logging_arguments, add_platform_handler_arguments,
    add_replacement_profile_arguments, configure_logging, parse_resource_override,
    print_platform_handlers, record_safe_cli_error, replacement_profile_from_args,
)

logger = logging.getLogger(__name__)


def _boolean(group, name, help, *, aliases=(), negative_aliases=()):
    choice = group.add_mutually_exclusive_group()
    dest = name.replace('-', '_')
    choice.add_argument('--' + name, *aliases, dest=dest, action='store_true',
                        default=argparse.SUPPRESS, help=help)
    choice.add_argument('--no-' + name, *negative_aliases, dest=dest,
                        action='store_false', default=argparse.SUPPRESS,
                        help='Disable ' + name.replace('-', ' ') + '.')


def _parser(command="msc-convert", output_type=None, default_in_type=None, *, metadata_only=False):
    metadata_only = metadata_only or metadata_distribution()
    kinds = METADATA_INPUTS if metadata_only else KINDS
    aliases = {name for name, kind in ALIASES.items() if kind in kinds}
    parser = argparse.ArgumentParser(
        prog=command,
        description='Convert accessions, files, URLs or directories through the unified Converter.',
        epilog='Defaults: automatic input detection, standard enrichment, study expansion on, '
               'output in the current directory, overwrite off. Per-input manifest settings '
               'override command-level defaults.' + ('' if metadata_only else ' Raw processing requires --allow-processing.'),
    )
    parser.add_argument('inputs', nargs='*', metavar='INPUT')
    parser.add_argument('--out-type', choices=[output_type] if output_type else sorted(METADATA_TARGETS if metadata_only else TARGETS), default=output_type)
    parser.add_argument('--in-type', choices=['auto', *sorted(kinds | aliases)], default=argparse.SUPPRESS)
    parser.add_argument('--input-manifest', default=argparse.SUPPRESS, help='Version 2.0 JSON input manifest; may accompany positional inputs.')
    if default_in_type is not None:
        parser.set_defaults(in_type=default_in_type)
    destination = parser.add_mutually_exclusive_group()
    destination.add_argument('--out', '--outdir', '-o', dest='outdir', help='Output directory (default: current directory).')
    destination.add_argument('--outfile', help='Exact single-file output; incompatible with MAGE-TAB and batch inputs.')
    listing = parser.add_mutually_exclusive_group()
    listing.add_argument('--list-input-types', action='store_true')
    listing.add_argument('--list-output-types', action='store_true')
    add_platform_handler_arguments(parser)
    preparation = parser.add_argument_group('input preparation')
    preparation.add_argument('--enrichment', choices=('standard', 'curators', 'off'), default=argparse.SUPPRESS)
    _boolean(preparation, 'expand-studies', 'Expand verified related studies (default: enabled).')
    for name, help in (
        ('peer-provider', 'Allow peer archive enrichment with standard preparation.'),
        ('linked-metadata', 'Allow linked GEO/ArrayExpress enrichment with standard preparation.'),
        ('remove-empty', 'Remove empty parsed GEO fields.'),
    ):
        _boolean(preparation, name, help)
    preparation.add_argument('--select-id', dest='selected_ids', action='append', default=argparse.SUPPRESS,
                             metavar='ID', help='Retain an explicit native sample or run identity (repeatable).')
    _boolean(preparation, 'recover-trailing-blanks', 'Recover verified trailing optional factor groups in a deposited SDRF.')
    preparation.add_argument('--evidence-dir', default=argparse.SUPPRESS)
    preparation.add_argument('--sdrf-source', dest='sdrf_sources', action='append', default=argparse.SUPPRESS,
                             help="Supply a companion SDRF (repeatable). Local relative paths can identify a file in the current folder or beside the IDF.")
    if not metadata_only:
        preparation.add_argument('--orientation', choices=('auto', 'genes-by-observations', 'observations-by-genes'), default=argparse.SUPPRESS, help='Orientation of an input matrix.')
    output = parser.add_argument_group('output construction')
    if output_type in (None, 'magetab'):
        output.add_argument('--magetab-view', choices=('detailed', 'curator'), default=argparse.SUPPRESS,
                            help='MAGE-TAB presentation of sample characteristics and run files (default: detailed).')
    for name in (('aggregate', 'allow-invalid') if metadata_only else ('aggregate', 'allow-invalid', 'include-var', 'include-uns')):
        _boolean(output, name, {'aggregate': 'Aggregate datasets within one logical metadata input.', 'allow-invalid': 'Allow outputs with projector-reported validation errors.', 'include-var': 'Include feature metadata in OBS output.', 'include-uns': 'Include unstructured metadata in OBS output.'}[name])
    add_replacement_profile_arguments(output)
    if not metadata_only:
        _expression_arguments(parser)
    runtime = parser.add_argument_group('runtime and retrieval policy')
    for name in ('overwrite', 'fail-fast', 'recursive'):
        _boolean(runtime, name, {'overwrite': 'Replace existing conversion outputs and report/log files.', 'fail-fast': 'Skip later inputs after the first unsuccessful input.', 'recursive': 'Discover inputs recursively, excluding caches and nested outputs.'}[name])
    runtime.add_argument('--resource-profile', choices=('standard', 'large'), default=argparse.SUPPRESS)
    runtime.add_argument('--resource-override', action='append', type=parse_resource_override, default=argparse.SUPPRESS, metavar='FIELD=VALUE')
    runtime.add_argument('--metadata-timeout-seconds', type=float, default=argparse.SUPPRESS)
    runtime.add_argument('--metadata-max-requests', type=int, default=argparse.SUPPRESS)
    runtime.add_argument('--insdc-default', choices=('ena', 'sra'), default=argparse.SUPPRESS)
    runtime.add_argument('--allowed-host', '--asset-host', dest='allowed_hosts', action='append', default=argparse.SUPPRESS)
    runtime.add_argument('--reserved-path', dest='reserved_paths', action='append', default=argparse.SUPPRESS, help='Reserve an additional path against discovery/publication.')
    reports = parser.add_argument_group('results and logging')
    reports.add_argument('--report-json', metavar='PATH_OR_MINUS', help='Save every finding and affected location. Use - for JSON on stdout and curator messages on stderr.')
    add_logging_arguments(reports)
    return parser


def _expression_arguments(parser):
    assets = parser.add_argument_group('expression assets and processing')
    assets.add_argument('--asset', dest='asset_specs', action='append', metavar='ACCESSION=PATH_OR_URL', default=argparse.SUPPRESS)
    assets.add_argument('--asset-manifest', default=argparse.SUPPRESS, help='Existing CSV/TSV asset manifest.')
    explicit = assets.add_mutually_exclusive_group()
    explicit.add_argument('--explicit-assets', help='JSON array of Asset field mappings.')
    explicit.add_argument('--explicit-assets-file', help='JSON file containing an array of Asset field mappings.')
    assets.add_argument('--matrix-orientation', choices=('auto', 'genes-by-observations', 'observations-by-genes'), default=argparse.SUPPRESS)
    assets.add_argument('--pipeline', choices=('auto', 'rnaseq', 'scrnaseq'), default=argparse.SUPPRESS)
    for name in ('allow-processing', 'force-reprocess', 'accept-inferred-reference', 'resume', 'force-memory'):
        _boolean(assets, name, {'allow-processing': 'Permit raw-read pipeline execution; references are still required.', 'force-reprocess': 'Rebuild from raw reads instead of using processed assets.', 'accept-inferred-reference': 'Allow a supported reference inferred from organism metadata.', 'resume': 'Resume from workflow and processing checkpoints.', 'force-memory': 'On resume, bypass the profile ceiling but retain the available-memory safety ceiling.'}[name])
    _boolean(assets, 'allow-unverified-combination', 'Deprecated compatibility option; never combines matrices.')
    for name in ('genome', 'fasta', 'gtf', 'gff', 'revision', 'params-file', 'nextflow-config', 'work-dir', 'processed-checkpoint-dir'):
        assets.add_argument('--' + name, default=argparse.SUPPRESS)
    assets.add_argument('--execution-profile', '--profile', dest='profile', default=argparse.SUPPRESS, help='Nextflow execution profile.')


def _asset_objects(args):
    raw = getattr(args, "explicit_assets", None)
    if getattr(args, "explicit_assets_file", None) is not None:
        raw = Path(args.explicit_assets_file).read_text(encoding='utf-8')
    if raw is None:
        return None
    from meta_standards_converter.expression.assets import Asset
    values = json.loads(raw)
    if not isinstance(values, list) or not all(isinstance(v, dict) for v in values):
        raise ValueError('Explicit assets must be a JSON array of Asset field mappings')
    return [Asset(**v) for v in values]


def _options(args, parser):
    cli_only = {'inputs', 'out_type', 'in_type', 'outdir', 'outfile', 'enrichment',
                'list_input_types', 'list_output_types', 'list_platform_handlers',
                'replacement_profile', 'replacement_profile_file', 'explicit_assets',
                'explicit_assets_file', 'report_json', 'verbose', 'quiet', 'log_file', 'log_format', 'log_file_level', 'progress'}
    options = {k: v for k, v in vars(args).items() if k not in cli_only and v is not None}
    overrides = options.pop('resource_override', None)
    if overrides is not None:
        options['resource_overrides'] = {}
        for key, value in overrides:
            if key in options['resource_overrides'] and options['resource_overrides'][key] != value:
                parser.error('Conflicting resource override: ' + key)
            options['resource_overrides'][key] = value
    profile = replacement_profile_from_args(args, parser)
    if profile is not None:
        options['replacement_profile'] = profile
    assets = _asset_objects(args)
    if assets is not None:
        options['explicit_assets'] = assets
    return options


def _paths(value):
    """Conservative local-path inventory for protecting auxiliary output files."""
    if is_dataclass(value):
        yield from _paths(asdict(value))
    elif isinstance(value, dict):
        for child in value.values():
            yield from _paths(child)
    elif isinstance(value, (list, tuple)):
        for child in value:
            yield from _paths(child)
    elif isinstance(value, (str, Path)) and not is_url(str(value)):
        yield Path(value).resolve()


def _auxiliary_paths(args, options, parser):
    from ..diagnostics import ReportDestinationError
    auxiliary = [Path(p).resolve() for p in (args.report_json if args.report_json != '-' else None, args.log_file) if p]
    if not auxiliary:
        return
    if len(auxiliary) != len(set(auxiliary)):
        raise ReportDestinationError('Choose different paths for the report and the log.', auxiliary[0])
    protected = set(_paths(args.inputs))
    # Manifests own sources, companions, metadata and path-bearing options.
    profile = get_resource_profile(options.get('resource_profile', 'standard'), overrides=options.get('resource_overrides'))
    specs = expand(args.inputs, RUNTIME_DEFAULTS | {k: v for k, v in options.items() if k in RUNTIME_DEFAULTS},
                   output_directory=args.outdir or (None if args.outfile else '.'))
    if options.get('input_manifest'):
        specs += manifest_specs(options['input_manifest'], profile.max_xml_bytes)
    for spec in specs:
        protected.update(_paths(vars(spec)))
        protected.update(_local_magetab_inputs(spec, options | dict(spec.input_options), profile.max_xml_bytes,
                         forced=(spec.in_type or getattr(args, 'in_type', None)) == 'magetab'))
    if options.get('asset_specs') or options.get('asset_manifest'):
        from meta_standards_converter.expression.assets import AssetManifest
        manifest = AssetManifest()
        assets = [manifest.parse_spec(value) for value in options.get('asset_specs', ())]
        if options.get('asset_manifest'):
            assets.extend(manifest.load(options['asset_manifest']))
        protected.update(_paths(assets))
    protected.update(_paths({k: v for k, v in options.items() if k != 'reserved_paths'}))
    protected.update(_paths([args.replacement_profile_file, getattr(args, "explicit_assets_file", None)]))
    if args.outfile:
        protected.add(Path(args.outfile).resolve())
    for path in auxiliary:
        output_root = Path(args.outdir or '.').resolve() if not args.outfile else Path(args.outfile).resolve()
        if output_root.is_relative_to(path) or '.artifact-bundles' in path.parts:
            raise ReportDestinationError('Choose a report or log outside the output directory itself and its internal bundles.', path)
        if path in protected or (path.is_file() and any(p.is_file() and path.samefile(p) for p in protected)):
            raise ReportDestinationError('Choose a separate destination for the report or log.', path)
        if path.exists() and (not path.is_file() or not options.get('overwrite', False)):
            raise ReportDestinationError('The destination already exists. Choose another path or use --overwrite.', path)
        parent = path.parent
        while not parent.exists():
            parent = parent.parent
        if not parent.is_dir() or not os.access(parent, os.W_OK):
            raise ReportDestinationError('Choose a writable directory for the report or log.', path)
    options['reserved_paths'] = list(options.get('reserved_paths', ())) + [str(p) for p in auxiliary]


from .logging_output import cli_entrypoint


@cli_entrypoint
def main(argv=None, *, command="msc-convert", output_type=None, default_in_type=None, metadata_only=False):
    metadata_only = metadata_only or metadata_distribution()
    parser = _parser(command, output_type, default_in_type, metadata_only=metadata_only)
    args = parser.parse_args(argv)
    if args.list_input_types:
        for kind in sorted(METADATA_INPUTS if metadata_only else KINDS):
            aliases = ', '.join(k for k, v in ALIASES.items() if v == kind)
            print(kind + (f' (aliases: {aliases})' if aliases else ''))
        if not metadata_only:
            print('In-memory-only objects require the Python API; use files or manifests in the CLI.')
        return 0
    if args.list_output_types:
        print('\n'.join(sorted(METADATA_TARGETS if metadata_only else TARGETS)))
        return 0
    if args.list_platform_handlers:
        print_platform_handlers()
        return 0
    if not args.out_type:
        parser.error('--out-type is required')
    if not args.inputs and not hasattr(args, 'input_manifest'):
        parser.error('At least one INPUT or --input-manifest is required')
    from ..diagnostics import ReportDestinationError
    try:
        options = _options(args, parser)
        _auxiliary_paths(args, options, parser)
    except ReportDestinationError as error:
        error.quiet = args.quiet
        raise
    except (ValueError, TypeError, OSError) as error:
        parser.error(str(error))
    preparation = {key: options.pop(key) for key in ("expand_studies", "linked_metadata", "peer_provider") if key in options}
    if hasattr(args, "enrichment"):
        preparation["enrichment"] = args.enrichment
    runtime = {key: options.pop(key) for key in RUNTIME_DEFAULTS if key in options}
    manifest = options.pop("input_manifest", None)
    inputs = {key: options.pop(key) for key in set().union(*INPUT.values()) if key in options}
    try:
        kwargs = {"out_type": args.out_type, "outdir": args.outdir or (None if args.outfile else "."),
                  "preparation": PreparationPolicy(**preparation), "runtime": RuntimeOptions(**runtime),
                  "input_options": inputs, "output_options": options,
                  "input_manifest": manifest, "outfile": args.outfile}
    except (ValueError, TypeError) as error:
        parser.error(str(error))
    if hasattr(args, "in_type"):
        kwargs["in_type"] = args.in_type
    try:
        configure_logging(args, stream=sys.stderr)
        converter = Converter(metadata_only=True) if metadata_only else Converter()
        result = converter.convert(args.inputs or None, **kwargs)
    except Exception as error:
        from meta_standards_converter.diagnostics import RequestError
        if isinstance(error, RequestError):
            parser.error(str(error))
        record_safe_cli_error(logger, error, location='msc-convert', stage='conversion')
        return 1
    if args.report_json:
        try:
            if args.report_json == '-':
                print(json.dumps(result.to_dict(), ensure_ascii=False))
            else:
                report_path = Path(args.report_json).resolve()
                if any(report_path == Path(path).resolve() for item in result.items for path in item.artifacts.values()):
                    raise ValueError('Report destination is a published conversion artifact')
                atomic_write(args.report_json, lambda stream: json.dump(result.to_dict(), stream, ensure_ascii=False, indent=2), runtime.get('overwrite', False))
        except Exception as error:
            record_safe_cli_error(logger, error, location=args.report_json, stage='report')
            return 1
    return 0 if result.status == 'complete' else 1


if __name__ == '__main__':
    raise SystemExit(main())
