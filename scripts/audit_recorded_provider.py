# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================

"""Audit explicit recorded cohorts. No live fallback or golden regeneration.

Run with the existing environment: python scripts/audit_recorded_provider.py
tests/fixtures/recorded_provider/success.manifest.json. External corpora require
--evidence-root; relative file IDs always resolve against that one root.
"""
import argparse
import csv
from contextlib import contextmanager, ExitStack
from dataclasses import asdict, is_dataclass
from datetime import date
import hashlib
import json
import os
import re
from pathlib import Path
import sys
import tempfile
import time

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path: sys.path.insert(0, str(REPO))
from tests.support.recorded_replay import HarnessError, ReplayTransport, ReplayBudgetExceeded, assert_occurrences, is_field_review
from tests.support.recorded_replay import occurrence_counter


def primitive(value):
    if hasattr(value, "to_mapping"): return primitive(value.to_mapping())
    if is_dataclass(value): return primitive(asdict(value))
    if isinstance(value, dict): return {key: primitive(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)): return [primitive(item) for item in value]
    return value


def pointer(value, path):
    for key in path.lstrip("/").split("/"):
        key = key.replace("~1", "/").replace("~0", "~")
        value = value[int(key)] if isinstance(value, list) else value[key]
    return value


def first_difference(actual, expected, path=""):
    """Bounded mismatch location; never dumps multi-megabyte golden payloads."""
    if type(actual) is not type(expected): return path or "/", actual, expected
    if isinstance(actual, dict):
        if actual.keys() != expected.keys(): return path + "/<keys>", sorted(actual), sorted(expected)
        for key in actual:
            found = first_difference(actual[key], expected[key], path + "/" + str(key).replace("~", "~0").replace("/", "~1"))
            if found: return found
    elif isinstance(actual, list):
        if len(actual) != len(expected): return path + "/<length>", len(actual), len(expected)
        for index, (left, right) in enumerate(zip(actual, expected)):
            found = first_difference(left, right, path + "/" + str(index))
            if found: return found
    elif actual != expected: return path or "/", actual, expected
    return None


def compare_golden(payload, expected):
    kind = expected["kind"]
    if kind == "pointers":
        for path, value in expected["pointers"].items():
            assert pointer(payload, path) == value, f"scientific value mismatch at {path}"
    elif kind == "sdrf-columns":
        rows = []
        for tables in payload:
            table = next(row[1] for row in tables if row[0] == "SDRF File")
            # Repeated columns must be addressed explicitly by ordinal.
            indices = []
            for column in expected["columns"]:
                name, ordinal = (column, 1) if isinstance(column, str) else column
                matches = [i for i, header in enumerate(table[0]) if header == name]
                indices.append(matches[ordinal - 1])
            rows.extend([[row[i] for i in indices] for row in table[1:]])
        assert_occurrences(expected["rows"], rows)
    elif kind == "tsv-columns":
        rows = [{column: row[column] for column in expected["columns"]}
                for table in payload.values() for row in table["rows"]]
        assert_occurrences(expected["rows"], rows)
    elif kind == "exact":
        mismatch = first_difference(payload, expected["value"])
        if mismatch:
            path, actual, wanted = mismatch
            raise AssertionError(f"exact scientific payload mismatch at {path}: actual={str(actual)[:240]!r}; expected={str(wanted)[:240]!r}")
    else:
        raise HarnessError(f"unknown golden comparator: {kind}")


def normalize_runtime_date(payload, expected, declaration):
    """Only declared generated IDF dates; every scientific cell is untouched."""
    if declaration is None: return payload, expected
    if set(declaration) != {"recorded_submission_date"}: raise HarnessError("unsupported golden normalization")
    def normalized(value, required):
        result = []
        for table in value:
            found = 0
            rows = []
            for row in table:
                if row and row[0] == "Comment[ArrayExpressSubmissionDate]":
                    assert row[1:] == [required], "unexpected generated submission date"
                    rows.append([row[0], "<AUDIT_RUN_DATE>"])
                    found += 1
                else: rows.append(row)
            assert found == 1, "missing or repeated generated submission date in table"
            result.append(rows)
        return result
    return normalized(payload, date.today().isoformat()), normalized(expected, declaration["recorded_submission_date"])


def recorded_request(saved):
    """Translate frozen MSC 8 audit settings without rewriting historical evidence.

    This adapter belongs to the versioned audit reader, not the public MSC API.
    New application callers use PreparationPolicy and RuntimeOptions directly.
    """
    from meta_standards_converter.converters import PreparationPolicy, RuntimeOptions
    from meta_standards_converter.converters.unified.options import RUNTIME_DEFAULTS
    request = dict(saved)
    flat = dict(request.pop("options", {}))
    inputs = dict(request.pop("input_options", {}))
    outputs = dict(request.pop("output_options", {}))
    policy = {"enrichment": request.pop("enrichment", "standard")}
    for key, target in (("expand_studies", "expand_studies"), ("include_peer", "peer_provider"),
                        ("enrich_from_geo_ae", "linked_metadata")):
        if key in flat: policy[target] = flat.pop(key)
        if key in inputs: policy[target] = inputs.pop(key)
    runtime = {key: flat.pop(key) for key in RUNTIME_DEFAULTS if key in flat}
    outputs.update(flat)
    return dict(request, preparation=PreparationPolicy(**policy), runtime=RuntimeOptions(**runtime),
                input_options=inputs, output_options=outputs)


def saved_export_request(path=None):
    """Use the public large profile when the replay's own saved metadata exceeds standard."""
    from meta_standards_converter.runtime_contracts import STANDARD_RESOURCE_PROFILE

    options = {"expand_studies": False}
    if path is not None and path.stat().st_size > STANDARD_RESOURCE_PROFILE.max_xml_bytes:
        options["resource_profile"] = "large"
    return recorded_request({"enrichment": "off", "options": options})


def build_services(replay, declarations):
    """Explicit parser/merge adapters; these never claim SRA HTTP discovery."""
    services = {}
    for name, spec in declarations.items():
        name = {"sra2json": "sra_source", "ae2json": "ae_source"}.get(name, name)
        if name == "sra_source" and spec["kind"] == "frozen-source":
            if replay.manifest["evidence_kind"] != "parser-merge-replay":
                raise HarnessError("FrozenSource must be labelled parser-merge-replay")
            from meta_standards_converter.sources.metadata import NativeMetadataSource
            from meta_standards_converter.sources.archive_support import Resolution, StudySeed, StudyRecords
            from meta_standards_converter.xml_safety import parse_xml
            def snapshot(file_id, records=False):
                try:
                    value = json.loads(replay.read(file_id))
                    if value["schema_version"] != "1.0": raise ValueError("unknown snapshot version")
                    if not records:
                        return Resolution([StudySeed(**seed) for seed in value["studies"]], value["issues"])
                    return StudyRecords(seed=StudySeed(**value["seed"]),
                        xml=[parse_xml(xml, max_bytes=64 * 1024 * 1024) for xml in value["xml"]],
                        indexed=value["indexed"], linked=value["linked"], issues=value["issues"])
                except Exception as exc:
                    replay.fail(f"invalid manifested snapshot {file_id}: {exc}")
            class FrozenSource:
                def __init__(self, declaration): self.declaration = declaration
                def resolve(self, accession):
                    if accession not in self.declaration["requested_accessions"]:
                        replay.fail(f"unmanifested frozen resolution accession: {accession}")
                    return snapshot(self.declaration["resolution"])
                def fetch(self, seed, *, publications=True):
                    if seed.study not in self.declaration["records"]: replay.fail(f"unmanifested frozen study: {seed.study}")
                    record = snapshot(self.declaration["records"][seed.study], records=True)
                    resolution = snapshot(self.declaration["resolution"])
                    if record.seed != seed or seed not in resolution.studies:
                        replay.fail("frozen record seed identity differs from requested/resolved seed")
                    return record
            services[name] = NativeMetadataSource("sra", source=FrozenSource(spec))
        elif name == "ae_source" and spec["kind"] == "local-ae":
            from meta_standards_converter.sources.metadata import MAGETabMetadataSource
            from meta_standards_converter.sources.magetab import MAGETabInput, TextResource
            class LocalAE:
                def __init__(self, declaration): self.declaration = declaration
                def load(self, accession, **kwargs):
                    try: entry = self.declaration["files"][accession]
                    except KeyError: replay.fail(f"unexpected local AE accession: {accession}")
                    idf_id = entry["idf"]
                    verify_local_companions(replay, idf_id, entry["sdrfs"])
                    def resource(file_id):
                        path = replay.root / replay.files[file_id]["path"]
                        return TextResource(path.name, replay.read(file_id).decode("utf-8"), str(path))
                    idf = resource(idf_id)
                    resolved = MAGETabInput(idf, tuple(resource(file_id) for file_id in entry["sdrfs"]), idf.origin, "path")
                    class Fetcher:
                        def resolve(self, source, **kwargs): return resolved
                    return MAGETabMetadataSource(fetcher=Fetcher()).load(idf.origin)
            services[name] = LocalAE(spec)
        elif name == "enricher" and spec["kind"] == "no-publication":
            class NoPublication:
                publication_issues = []
                def enrich_selected(self, package, **kwargs): return package
            services[name] = NoPublication()
        else:
            raise HarnessError(f"unsupported explicit service: {name}")
    return services


def verify_local_companions(replay, idf_id, expected_ids=None):
    """Every implicit SDRF must be explicitly manifested and rehashed."""
    path = replay.root / replay.files[idf_id]["path"]
    references = [value for row in csv.reader(replay.read(idf_id).decode("utf-8").splitlines(), delimiter="\t")
                  if row and row[0] == "SDRF File" for value in row[1:] if value]
    known = {(replay.root / value["path"]).resolve(): key for key, value in replay.files.items()}
    actual = []
    for reference in references:
        candidate = (path.parent / reference).resolve()
        if candidate not in known: replay.fail(f"unmanifested SDRF companion: {reference}")
        file_id = known[candidate]
        replay.read(file_id)
        actual.append(file_id)
    if not actual: replay.fail("local IDF has no manifested SDRF companion")
    if expected_ids is not None and actual != expected_ids: replay.fail("explicit SDRF companion list differs from IDF")
    return actual


def validate_route_intent(scenario):
    intent = scenario["route_intent"]
    services = {{"ae_source": "ae2json", "sra_source": "sra2json"}.get(k, k): v for k,v in scenario["services"].items()}
    preset = scenario["options"].get("enrichment", "standard")
    if intent == "linked-only":
        if services.get("enricher", {}).get("kind") != "no-publication" or services.get("ae2json", {}).get("kind") != "local-ae":
            raise HarnessError("linked-only requires explicit no-publication and local-ae services")
        options = scenario["options"].get("input_options", {})
        if options.get("include_peer") is not False or options.get("enrich_from_geo_ae") is not True:
            raise HarnessError("linked-only must explicitly disable peer and enable linked metadata")
    elif intent == "production-standard":
        if preset != "standard" or any(name in services for name in ("enricher", "ae2json", "linked_enricher")):
            raise HarnessError("production-standard requires production enrichment services and standard preset")
    elif intent in {"deposited-off", "parser-native-off", "loaded-export-off"}:
        if preset != "off" or any(name in services for name in ("enricher", "ae2json", "linked_enricher")):
            raise HarnessError("off route requires explicit off preset and no enrichment replacements")
    else:
        raise HarnessError("unknown or missing explicit route intent")
    formats = scenario["formats"]
    if not isinstance(formats, list) or not formats or formats[0] != "json" or len(set(formats)) != len(formats):
        raise HarnessError("formats must be a nonempty unique sequence beginning with json")
    if set(formats) != set(scenario["expected"]): raise HarnessError("format expectation coverage differs from declared calls")
    for options in (scenario["options"].get("input_options", {}), scenario["options"].get("options", {})):
        if "sdrf_sources" in options:
            raise HarnessError("SDRF overrides must be declared by a local-ae IDF/SDRF manifest, not option paths")


def validate_payload_count(payload, fmt, wanted):
    if type(wanted) is not int or wanted < 0: raise HarnessError("invalid required payload count")
    if payload is None: actual = 0
    elif fmt in {"json", "magetab"} and isinstance(payload, (list, tuple)): actual = len(payload)
    elif fmt in {"tsv", "csv"} and isinstance(payload, dict): actual = len(payload)
    else: raise HarnessError(f"unexpected {fmt} payload shape")
    if actual != wanted: raise HarnessError(f"{fmt} artifact/package count {actual} != {wanted}")


def preparation_snapshot(package):
    """Audit-only semantic fingerprint plus interpretable scientific counts."""
    value = primitive(package)
    samples = value.get("sample", [])
    paths = value.get("series", {}).get("assay_paths", [])
    runs = [run for sample in samples for run in sample.get("sra_run", [])]
    conflicts = [record for record in value.get("extensions", {}).get("insdc", {}).get("records", [])
                 if record.get("kind") == "source_conflict"]
    file_identities, run_identities = [], []
    for sample in samples:
        for run in sample.get("sra_run", []):
            scope = {"sample": sample.get("iid"), "run": run.get("run"), "library": run.get("experiment")}
            run_identities.append(scope | {key: run[key] for key in ("library_layout", "library_source", "library_strategy", "library_selection") if key in run})
            for file in run.get("fastq_files", []):
                file_identities.append(scope | {key: file[key] for key in ("uri", "filename", "format", "role", "md5", "bytes", "submitted_file_name") if key in file})
    def counted(records):
        return [{"identity": json.loads(key), "occurrences": count} for key, count in sorted(occurrence_counter(records).items())]
    return {"sha256": hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False).encode()).hexdigest(),
            "sample_ids": [sample.get("iid") for sample in samples],
            "run_occurrences": len(runs), "assay_path_occurrences": len(paths),
            "native_file_occurrences": len(file_identities),
            "retained_archive_file_occurrences": sum(len(run.get("files", [])) for run in runs),
            "run_identities": counted(run_identities), "native_file_identities": counted(file_identities),
            "protocol_count": len(value.get("series", {}).get("protocols", [])),
            "conflicts": conflicts}


@contextmanager
def observe_preparation(replay, observations):
    """Read-only wrappers around real preparation services; restored on exit."""
    from meta_standards_converter.converters.unified.preparation import MetadataPreparation
    from functools import wraps
    from unittest.mock import patch
    with ExitStack() as stack:
        for name in ("_package", "_peer", "_linked", "_standard"):
            original = getattr(MetadataPreparation, name)
            def instrument(method, label):
                @wraps(method)
                def wrapped(self, package, *args, **kwargs):
                    observation = {"route": replay.route, "call": replay.call, "operation": label,
                                   "http_before": len(replay.events), "before": preparation_snapshot(package)}
                    observations.append(observation)
                    start = time.monotonic()
                    try:
                        result = method(self, package, *args, **kwargs)
                        observation["after"] = preparation_snapshot(result[0])
                        observation["status"] = "returned"
                        return result
                    except BaseException as exc:
                        observation.update(status="raised", error_type=type(exc).__name__)
                        raise
                    finally:
                        observation.update(http_after=len(replay.events), seconds=time.monotonic() - start)
                return wrapped
            stack.enter_context(patch.object(MetadataPreparation, name, instrument(original, name.lstrip("_"))))
        yield


def panel_expectations(manifest, scenario_id, schema_version, *, catalog=None):
    """Select expectations only for the exact source manifest and payload schema."""
    if catalog is None:
        catalog = REPO / "tests/fixtures/recorded_provider/expectations-3.1.json"
    if schema_version != "3.1":
        return None
    contract = json.loads(Path(catalog).read_bytes())
    if contract["schema_version"] != schema_version:
        raise HarnessError("panel contract schema mismatch")
    fingerprint = hashlib.sha256(Path(manifest).read_bytes()).hexdigest()
    entry = contract["routes"].get(fingerprint)
    if entry is not None and entry["id"] != scenario_id:
        raise HarnessError("panel contract scenario mismatch")
    return entry


def panel_digest(payload):
    raw = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(raw.encode()).hexdigest()


def resolve_replacement_capture(root, entry):
    """Resolve an independently captured route only when its source manifest is registered."""
    parts = entry["id"].split("/")
    if len(parts) != 2 or not all(re.fullmatch(r"[A-Za-z0-9-]+", part) for part in parts):
        raise HarnessError("invalid replacement route identity")
    root = Path(root).resolve()
    capture = (root / ".".join(parts) / "source.manifest.json").resolve()
    if not capture.is_relative_to(root):
        raise HarnessError("replacement route escapes the evidence directory")
    expected = entry["replacement_capture"]["sha256"]
    if hashlib.sha256(capture.read_bytes()).hexdigest() != expected:
        raise HarnessError("replacement capture digest mismatch")
    return capture


def cause_digest(causes):
    """Compare exact operational diagnostic content and multiplicity without ordering."""
    ordered = sorted(causes, key=lambda value: json.dumps(value, sort_keys=True))
    return panel_digest(ordered)


def audit(manifest, *, evidence_root=None, artifacts_dir=None, replacement_root=None):
    report = {"classification": "harness-error", "scenarios": [], "errors": []}
    replay = None
    try:
        if sys.flags.optimize:
            raise HarnessError("optimized Python disables acceptance assertions; run without -O")
        declaration = json.loads(Path(manifest).read_text())
        if declaration.get("external_evidence") and evidence_root is None:
            raise HarnessError("unmet prerequisite: explicit --evidence-root is required")
        replacement = None
        transport_manifest = manifest
        if declaration.get("unmet_prerequisites"):
            scenario_id = declaration["scenarios"][0]["id"] if declaration.get("scenarios") else None
            entry = panel_expectations(manifest, scenario_id, "3.1") if replacement_root is not None else None
            if not entry or not entry.get("replacement_capture"):
                raise HarnessError(f"unmet prerequisites: {declaration['unmet_prerequisites']}")
            replacement = entry["replacement_capture"]
            transport_manifest = resolve_replacement_capture(replacement_root, entry)
            evidence_root = transport_manifest.parent
            report["historical_unmet_prerequisites"] = declaration["unmet_prerequisites"]
            report["replacement_capture_sha256"] = replacement["sha256"]
        replay = ReplayTransport(transport_manifest, evidence_root=evidence_root)
        doc = replay.manifest
        report.update(cohort=doc["cohort"], evidence_kind=doc["evidence_kind"],
                      source_revision=doc["source_revision"], captured_at=doc["captured_at"])
        scenarios = declaration.get("scenarios", [])
        if not scenarios: raise HarnessError("no declared executable scenarios")
        if artifacts_dir is not None: Path(artifacts_dir).mkdir(parents=True, exist_ok=True)
        with replay.offline():
            # Bootstrap the DNS patch before importing MSC. Pacing is disabled
            # only for recorded replies, never for any live capture operation.
            from meta_standards_converter.converters import Converter
            from meta_standards_converter.miniml import MINiMLCodec
            from meta_standards_converter.helpers.request_helper import HostRequestGate
            from unittest.mock import patch
            observations = []
            report["preparation_observations"] = observations
            with tempfile.TemporaryDirectory(prefix="msc-replay-gates-") as gate_dir, \
                    patch.dict(os.environ, {"SCIENTIFIC_PROVIDER_GATE_DIR": gate_dir}), \
                    patch.object(HostRequestGate, "_default", None), \
                    patch.object(HostRequestGate, "wait", return_value=0.0), observe_preparation(replay, observations):
                for scenario in scenarios:
                    replay.route = scenario["id"]
                    validate_route_intent(scenario)
                    entry = {"id": scenario["id"], "route_intent": scenario["route_intent"], "classification": scenario["classification"], "calls": []}
                    report["scenarios"].append(entry)
                    if scenario["classification"] not in {"complete-captured-coverage", "expected-failure"}:
                        raise HarnessError("scenario is not declared executable")
                    services = {} if replacement else build_services(replay, scenario["services"])
                    spec = scenario["source"]
                    if spec["kind"] == "file":
                        replay.read(spec["file"])
                        source = replay.root / replay.files[spec["file"]]["path"]
                        if source.name.endswith(".idf.txt"): verify_local_companions(replay, spec["file"])
                    elif spec["kind"] == "json": source = json.loads(replay.read(spec["file"]))
                    elif spec["kind"] == "accession": source = spec["value"]
                    else: raise HarnessError("unsupported source kind")
                    golden = json.loads(replay.read(scenario["golden"])) if "golden" in scenario else None
                    packages = None
                    panel = None
                    saved_package = None
                    for call_index, fmt in enumerate(scenario["formats"]):
                        replay.call, replay.stage = call_index + 1, fmt
                        start = time.monotonic()
                        if call_index and packages is None:
                            entry["calls"].append({"format": fmt, "status": "unavailable",
                                                   "reason": "primary conversion returned no payload"})
                            continue
                        input_evidence = primitive(packages) if packages is not None else spec
                        call = {"format": fmt, "http_before": len(replay.events), "preparation_before": input_evidence}
                        call["status"] = "running"
                        entry["calls"].append(call)
                        # Evidence uses bounded hashes/counts for preparation
                        # input rather than duplicating full scientific output.
                        before = json.dumps(call.pop("preparation_before"), sort_keys=True).encode()
                        call["input_sha256"] = hashlib.sha256(before).hexdigest()
                        wanted = scenario["expected"][fmt]
                        try:
                            request = recorded_request(scenario["options"]) if packages is None else saved_export_request(saved_package)
                            if saved_package is not None:
                                call["saved_bytes"] = saved_package.stat().st_size
                                call["resource_profile"] = request["runtime"].resource_profile
                            result = Converter(services=services if packages is None else {}).convert(
                                source if packages is None else (saved_package or packages), out_type=fmt, **request
                            )
                        except ReplayBudgetExceeded:
                            replay.assert_no_errors()
                            if scenario["classification"] != "expected-failure" or wanted.get("exception") != "budget-exhausted":
                                raise HarnessError("undeclared budget exhaustion")
                            call.update(exception="budget-exhausted", seconds=time.monotonic() - start,
                                        http_after=len(replay.events), status="expected-failure")
                            continue
                        call.update(result=result.to_dict(), preparation=[primitive(item.preparation) for item in result.items])
                        replay.assert_no_errors()  # Mandatory even when MSC caught the sentinel.
                        if fmt == "json" and len(result.items) == 1:
                            packages = result.items[0].payload
                            if packages:
                                panel = panel_expectations(manifest, scenario["id"], packages[0].miniml_schema_version)
                                if replacement:
                                    if panel is None:
                                        raise HarnessError("replacement returned an unregistered schema")
                                    panel = replacement
                                if panel and panel.get("save_before_export"):
                                    saved_package = Path(gate_dir) / "package.json"
                                    result.items[0].save_json(saved_package, overwrite=True)
                        if panel is not None:
                            current = panel["formats"][fmt]
                            wanted = {**wanted, **current["axes"]}
                            if "payload_count" in current:
                                wanted["payload_count"] = current["payload_count"]
                        if packages is None and fmt == "json":
                            call["missing_primary"] = True
                        try:
                            expected_count = scenario["expected_item_count"]
                            if expected_count != 1:
                                raise HarnessError("this runner requires one explicitly declared logical outcome per scenario")
                            if len(result.items) != expected_count:
                                raise HarnessError(f"facade outcome count {len(result.items)} != {expected_count}")
                            for item in result.items:
                                for axis in ("execution", "validation", "completeness"):
                                    assert getattr(item, axis) == wanted[axis], f"{fmt}/{axis}: {getattr(item, axis)} != {wanted[axis]}"
                                causes = [{"code": d.code, "stage": d.stage, "severity": d.severity, "message": d.message}
                                          for d in item.diagnostics if d.severity in {"warning", "error"} and d.curation is None
                                          and not is_field_review(d)]
                                # Frozen cause goldens predate the advisory checklist.
                                # Field review advisories and full curation diagnostics remain in call['result'];
                                # scientific payload and operational causes stay exact.
                                if panel is not None and "cause_sha256" in current:
                                    if cause_digest(causes) != current["cause_sha256"]:
                                        raise HarnessError(f"{fmt} operational diagnostics differ from its 3.1 contract")
                                else:
                                    assert_occurrences(wanted["causes"], causes)
                                if wanted["execution"] == "succeeded":
                                    assert item.payload is not None, f"{fmt}: required in-memory artifact missing"
                            payload = primitive(result.items[0].payload)
                            if artifacts_dir is not None:
                                label = hashlib.sha256(scenario["id"].encode()).hexdigest()[:16] + "." + fmt + ".json"
                                artifact = Path(artifacts_dir) / label
                                with artifact.open("x") as handle: json.dump(payload, handle, ensure_ascii=False)
                                call["audit_artifact"] = str(artifact.resolve())
                            validate_payload_count(payload, fmt, wanted["payload_count"])
                            if panel is None:
                                expected_payload = golden[fmt] if golden is not None else {"kind": "exact", "value": json.loads(replay.read(scenario["goldens"][fmt]))}
                                normalization = scenario.get("runtime_date") if fmt == "magetab" else None
                                if normalization is not None:
                                    if expected_payload["kind"] != "exact": raise HarnessError("date normalization requires exact MAGE-TAB golden")
                                    compared, expected_payload["value"] = normalize_runtime_date(payload, expected_payload["value"], normalization)
                                else: compared = payload
                                compare_golden(compared, expected_payload)
                            else:
                                if panel_digest(payload) != current["payload_sha256"]:
                                    raise HarnessError(f"{fmt} differs from its versioned 3.1 payload")
                                call["scientific_disposition"] = current["scientific_disposition"]
                            call.update(seconds=time.monotonic() - start, http_after=len(replay.events),
                                        preparation=[primitive(item.preparation) for item in result.items],
                                        result=result.to_dict(), status="passed", output_sha256=hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest())
                            if fmt == "json" and packages is not None:
                                for package in packages:
                                    MINiMLCodec().decode(package, strict=True)
                        except (AssertionError, HarnessError, ValueError) as error:
                            message = f"{type(error).__name__}: {error}"
                            call.update(status="harness-error", error=message,
                                        http_after=len(replay.events), seconds=time.monotonic() - start)
                            report["errors"].append(message)
                    replay.assert_no_errors()
                replay.assert_complete()
        if not report["errors"]:
            report["classification"] = "expected-failure" if any(s["classification"] == "expected-failure" for s in scenarios) else "complete-captured-coverage"
    except Exception as exc:
        report["errors"].append(f"{type(exc).__name__}: {exc}")
        if report["scenarios"] and report["scenarios"][-1]["calls"]:
            failed = report["scenarios"][-1]["calls"][-1]
            if failed["status"] == "running":
                failed.update(status="harness-error", seconds=time.monotonic() - start,
                              http_after=len(replay.events), error=report["errors"][-1])
    if replay is not None:
        report["transport"] = {"events": replay.events, "errors": replay.errors,
                               "unexpected_misses": len(replay.errors)}
    return report



# This reviewed roster is independent of caller-supplied index counts.
_PANEL_NATIVE = (
    "E-GEOD-48034", "E-GEOD-48035", "E-GEOD-52564", "E-GEOD-60450",
    "E-MTAB-13131", "E-MTAB-13662", "E-MTAB-14416", "E-MTAB-14560",
    "E-MTAB-14566", "E-MTAB-14960", "E-MTAB-16192", "E-MTAB-16253",
    "E-MTAB-16856", "E-MTAB-308", "E-MTAB-5481", "E-MTAB-5485",
)
_PANEL_ENA = ("E-GEOD-48034", "E-GEOD-60450", "E-MTAB-14560", "E-MTAB-14566", "E-MTAB-16253", "E-MTAB-308")
_PANEL_ROUTES = tuple((study, route) for study in _PANEL_NATIVE for route in ("reference", "native", "linked", "standard"))
_PANEL_ROUTES += tuple((study, "ena") for study in _PANEL_ENA)
_PANEL_ROUTES += tuple((study, route) for study in ("E-MTAB-16847", "GSE100") for route in ("reference", "direct"))
_PANEL_FORMATS = ["json", "magetab", "tsv"]
_PANEL_ACCESSIONS = dict(zip(_PANEL_NATIVE, (
    "SRP026125", "SRP026126", "SRP033200", "SRP045534", "ERP148790", "ERP156296",
    "ERP163837", "ERP165490", "ERP165595", "ERP170611", "ERP185409", "ERP185509",
    "ERP191728", "ERP000263", "ERP022096", "ERP022298",
)))


def validate_panel_route(study, route, manifest, scenario):
    """A named matrix entry must exercise its intended scientific route."""
    intended = {"reference": "deposited-off", "direct": "deposited-off",
                "native": "parser-native-off", "ena": "parser-native-off",
                "standard": "production-standard", "linked": "linked-only"}[route]
    if scenario.get("route_intent") != intended: raise HarnessError("panel route intent does not match approved route")
    validate_route_intent(scenario)
    options = scenario["options"]
    if options.get("options", {}).get("expand_studies") is not False:
        raise HarnessError("panel routes require explicit expand_studies=False")
    source = scenario["source"]
    if route in {"standard", "native", "ena", "linked"}:
        if source != {"kind": "accession", "value": _PANEL_ACCESSIONS[study]}:
            raise HarnessError("source accession differs from approved study mapping")
        if options.get("in_type") != ("ena" if route == "ena" else "sra"):
            raise HarnessError("source provider differs from approved route")
        if route == "standard":
            for scope in (options, options.get("options", {}), options.get("input_options", {})):
                if any(key in scope and scope[key] is not True for key in ("include_peer", "enrich_from_geo_ae")):
                    raise HarnessError("standard panel route cannot disable peer or linked preparation")
    else:
        if scenario["services"]: raise HarnessError("archive controls require production file import services")
        if "in_type" in options: raise HarnessError("archive controls require approved file-type detection without provider override")
        files = manifest["files"]
        if study == "GSE100" and route == "direct":
            if source != {"kind": "file", "file": "geo"} or files["geo"]["path"] != "tests/fixtures/studies/GSE100/inputs/geo.xml":
                raise HarnessError("GSE100 direct route requires its approved GEO XML reference")
        else:
            accession = "E-GEOD-100" if study == "GSE100" else study
            if source != {"kind": "file", "file": "idf"}:
                raise HarnessError("archive control requires its explicit IDF source")
            for kind in ("idf", "sdrf"):
                if Path(files[kind]["path"]).name != accession + "." + kind + ".txt":
                    raise HarnessError("archive IDF/SDRF reference differs from approved accession")



def audit_panel(index, *, evidence_root=None, artifacts_dir=None, replacement_root=None):
    """Execute the approved 18-study roster; missing routes never disappear.

    Manifests are relative to the index, external evidence to the explicitly
    supplied root. Supplemental cohorts do not replace any required route.
    """
    from collections import Counter
    report = {"classification": "harness-error", "panel": "workflow-provenance-18-studies",
              "routes": [], "errors": [], "passed_facade_calls": 0, "attempted_facade_calls": 0,
              "required_studies": 18, "required_routes": 74, "required_facade_calls": 222}
    try:
        if sys.flags.optimize: raise HarnessError("optimized Python disables acceptance assertions; run without -O")
        if evidence_root is None: raise HarnessError("unmet prerequisite: explicit --evidence-root is required")
        index = Path(index).resolve()
        original_index = index.read_bytes()
        doc = json.loads(original_index)
        if doc.get("schema_version") != "1.0" or doc.get("panel") != report["panel"]:
            raise HarnessError("unsupported panel identity or schema")
        if (doc.get("expected_studies"), doc.get("expected_routes"), doc.get("expected_facade_calls")) != (18, 74, 222):
            report["errors"].append("declared counts differ from the approved 18/74/222 roster")
        report["index_sha256"] = hashlib.sha256(original_index).hexdigest()
        report["runner_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        report["final_freeze"] = doc.get("final_freeze")
        if doc.get("unmet_prerequisites") and replacement_root is not None:
            report["historical_unmet_prerequisites"] = doc["unmet_prerequisites"]
            if any(not isinstance(item, dict) or (item.get("study"), item.get("route")) not in _PANEL_ROUTES
                   for item in doc["unmet_prerequisites"]):
                report["errors"].append("unregistered panel prerequisite")
        elif doc.get("unmet_prerequisites"):
            report["errors"].append(f"panel unmet prerequisites: {doc['unmet_prerequisites']}")
        rows = doc.get("routes")
        if not isinstance(rows, list): raise HarnessError("panel routes must be an explicit list")
        by_route, ids, paths = {}, Counter(), Counter()
        for row in rows:
            if not isinstance(row, dict) or not all(isinstance(row.get(k), str) and row[k] for k in ("study", "route", "manifest_id", "manifest")):
                report["errors"].append("malformed route declaration")
                continue
            key = (row["study"], row["route"])
            by_route.setdefault(key, []).append(row)
            ids[row["manifest_id"]] += 1
            paths[row["manifest"]] += 1
        if set(by_route) != set(_PANEL_ROUTES) or any(len(v) != 1 for v in by_route.values()):
            report["errors"].append("route roster differs from the approved named study/route roster")
        if any(n != 1 for n in ids.values()) or any(n != 1 for n in paths.values()):
            report["errors"].append("duplicate manifest identity or path")
        artifact_root = None
        if artifacts_dir is not None:
            artifact_root = Path(artifacts_dir).resolve()
            artifact_root.mkdir(parents=True, exist_ok=False)
        for key in _PANEL_ROUTES:
            study, route = key
            entry = {"study": study, "route": route, "classification": "harness-error", "errors": []}
            report["routes"].append(entry)
            try:
                declarations = by_route.get(key, [])
                if len(declarations) != 1: raise HarnessError("missing or duplicated approved route")
                row = declarations[0]
                if ids[row["manifest_id"]] != 1 or paths[row["manifest"]] != 1:
                    raise HarnessError("duplicate manifest identity or path")
                relative = Path(row["manifest"])
                manifest = (index.parent / relative).resolve()
                if relative.is_absolute() or ".." in relative.parts or not manifest.is_relative_to(index.parent):
                    raise HarnessError("manifest path escapes explicit index root")
                raw = manifest.read_bytes()
                digest = hashlib.sha256(raw).hexdigest()
                if digest != row["manifest_sha256"]: raise HarnessError("manifest SHA256 mismatch")
                declared = json.loads(raw)
                if declared["cohort"] != row["manifest_id"]: raise HarnessError("manifest cohort identity mismatch")
                scenarios = declared.get("scenarios")
                if not isinstance(scenarios, list) or len(scenarios) != 1:
                    raise HarnessError("each approved route requires exactly one scenario")
                scenario = scenarios[0]
                if scenario.get("id") != study + "/" + route: raise HarnessError("manifest scenario identity differs from approved route")
                if scenario.get("formats") != _PANEL_FORMATS or set(scenario.get("expected", {})) != set(_PANEL_FORMATS):
                    raise HarnessError("each approved route requires JSON, MAGE-TAB and TSV coverage")
                if scenario.get("classification") != "complete-captured-coverage":
                    raise HarnessError("expected-failure supplements cannot replace required successful route coverage")
                validate_panel_route(study, route, declared, scenario)
                entry["manifest_sha256"] = digest
                result = audit(manifest, evidence_root=Path(evidence_root).resolve(),
                               artifacts_dir=artifact_root / study / route if artifact_root else None,
                               **({"replacement_root": replacement_root} if replacement_root is not None else {}))
                entry["audit"] = result
                calls = [call for scenario in result.get("scenarios", []) for call in scenario.get("calls", [])]
                report["attempted_facade_calls"] += len(calls)
                report["passed_facade_calls"] += sum(call.get("status") == "passed" for call in calls)
                if result.get("classification") != "complete-captured-coverage":
                    raise HarnessError(f"route audit failed: {result.get('errors', [])}")
                if [call.get("format") for call in calls] != _PANEL_FORMATS or any(call.get("status") != "passed" for call in calls):
                    raise HarnessError("returned facade call coverage differs from required JSON/MAGE-TAB/TSV")
                if hashlib.sha256(manifest.read_bytes()).hexdigest() != digest:
                    raise HarnessError("manifest changed during route audit")
                entry["classification"] = "complete-captured-coverage"
            except Exception as exc:
                entry["errors"].append(f"{type(exc).__name__}: {exc}")
        if index.read_bytes() != original_index: report["errors"].append("panel index changed during audit")
        if any(row["classification"] != "complete-captured-coverage" for row in report["routes"]):
            report["errors"].append("one or more required routes failed or have unmet prerequisites")
        if report["passed_facade_calls"] != 222:
            report["errors"].append(f"required 222 passing facade calls; observed {report['passed_facade_calls']}")
        if not report["errors"]: report["classification"] = "complete-captured-coverage"
    except Exception as exc:
        report["errors"].append(f"{type(exc).__name__}: {exc}")
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="Route manifest, or approved panel index with --panel")
    parser.add_argument("--panel", action="store_true", help="Require the approved 18-study, 74-route, 222-call roster")
    parser.add_argument("--evidence-root", type=Path)
    parser.add_argument("--replacement-root", type=Path, help="Directory containing hash-registered replacement captures for unavailable 3.0 routes")
    parser.add_argument("--report", type=Path)
    parser.add_argument("--artifacts-dir", type=Path, help="Optional fresh audit payload files; existing files are never overwritten")
    args = parser.parse_args(argv)
    report = (audit_panel if args.panel else audit)(args.manifest, evidence_root=args.evidence_root, artifacts_dir=args.artifacts_dir, replacement_root=args.replacement_root)
    rendered = json.dumps(report, indent=2)
    if args.report: args.report.write_text(rendered + "\n")
    print(rendered)
    return 2 if report["classification"] == "harness-error" else 0


if __name__ == "__main__": raise SystemExit(main())
