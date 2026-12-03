# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""One isolated converter process. A terminal result is committed last."""
import json
import logging
import os
import sys
import zipfile
from pathlib import Path

from ..conversion_logging import operation
from ..converters import Converter, PreparationPolicy, RuntimeOptions
from ..converters.unified.discovery import expand
from ..converters.unified.options import RUNTIME_DEFAULTS
from ..diagnostics import diagnose
from ..retrieval import RetrievalPolicy, RetrievalService
from ..runtime_contracts import get_resource_profile
from ..sources.magetab import uploaded_magetab_files
from .contracts import Limits, Submission, bind_submission, upload_path


def write_json(path, value):
    pending = path.with_suffix(".pending")
    with pending.open("w", encoding="utf-8") as stream:
        json.dump(value, stream, ensure_ascii=False, allow_nan=False)
    os.replace(pending, path)


class JobProgress:
    def __init__(self, directory):
        self.path = directory / "progress.json"
        self.state = {"stage": "discovery", "total": 0, "finished": 0}

    def emit(self, event_type, *, attributes, stage=None, level="INFO", status=None, **_):
        if event_type not in {"stage_started", "batch_planned", "item_started", "item_finished"} or level == "DEBUG":
            return
        next_state = dict(self.state)
        if stage:
            next_state["stage"] = stage
        for name, key in (("inputs", "total"), ("finished", "finished"), ("item_id", "item_id")):
            if name in attributes:
                next_state[key] = attributes[name]
        if event_type == "item_finished":
            summary = {key: attributes.get(key) for key in
                       ("execution", "completeness", "validation", "publication", "provider", "dataset_ids")}
            summary.update(id=attributes["item_id"], status=status, artifacts={})
            next_state["items"] = [*self.state.get("items", []), summary]
        if next_state != self.state:
            write_json(self.path, next_state)
            self.state = next_state


def portable(value, directory):
    """Only show job-relative file locations in public report fields and messages."""
    if isinstance(value, str):
        return value.replace(str(directory) + "/", "")
    if isinstance(value, list):
        return [portable(v, directory) for v in value]
    if isinstance(value, (dict, tuple)):
        if isinstance(value, tuple):
            return [portable(v, directory) for v in value]
        return {k: portable(v, directory) for k, v in value.items()}
    return value


def publish(directory, result):
    report = portable(result.to_dict(), directory)
    artifacts = []
    output = directory / "output"
    def add(path, item, name):
        path = Path(path).resolve(strict=True)
        if not path.is_relative_to(directory) or not path.is_file():
            raise ValueError("Invalid published file")
        artifacts.append({"id": str(len(artifacts) + 1), "item_id": item,
                          "name": name, "size": path.stat().st_size, "file": str(path.relative_to(directory))})
        return artifacts[-1]["id"]

    for item, public in zip(result.items, report["items"]):
        public["artifacts"] = {}
        for name, value in item.artifacts.items():
            path = Path(value)
            if name.endswith(".bundle_pointer") or path.parent != output:
                continue
            public["artifacts"][name] = add(path, item.id, name)
            receipt = item.companions.get("receipts", {}).get(name)
            if receipt and Path(receipt) == Path(str(path) + ".msc-receipt"):
                public["artifacts"][Path(receipt).name] = add(receipt, item.id, Path(receipt).name)
    for path in sorted((directory / "evidence").glob("*/*")):
        add(path, path.parent.name, str(path.relative_to(directory)))
    write_json(directory / "report.json", report)
    with zipfile.ZipFile(directory / "downloads.zip", "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1) as archive:
        archive.write(directory / "report.json", "report.json")
        for artifact in artifacts:
            archive.write(directory / artifact["file"], "files/" + artifact["name"])
    items = [{k: item[k] for k in ("id", "status", "execution", "completeness", "validation", "publication",
                                    "provider", "dataset_ids", "artifacts")} for item in report["items"]]
    write_json(directory / "result.json", {"status": result.status, "artifacts": artifacts, "items": items})


def run(directory, *, converter=None):
    directory = Path(directory).resolve()
    limits = Limits.from_env()
    request = Submission.model_validate_json((directory / "request.json").read_bytes())
    specs = bind_submission(request, directory, limits)
    output = directory / "output"
    overrides = {"max_cache_bytes": limits.max_body_bytes * 4, "max_aggregate_download_bytes": limits.max_body_bytes * 4}
    profile = get_resource_profile("standard", overrides=overrides)
    retrieval = RetrievalService(directory / "fetch", policy=RetrievalPolicy(resource_profile=profile, allowed_schemes=frozenset({"https"})))
    if converter is None:
        converter = Converter(metadata_only=True, services={"retrieval": retrieval})
    with uploaded_magetab_files(directory / "uploads"), operation("Converter.convert", emitter=JobProgress(directory), heartbeat=False):
        config_files = [upload_path(directory / "uploads", name)
                        for name in (request.input_manifest, request.replacement_profile_file) if name]
        inputs = expand(specs, RUNTIME_DEFAULTS | {"recursive": request.recursive},
                        excluded=config_files, output_directory=output)
        if len(inputs) > limits.max_inputs:
            raise ValueError("The expanded folder exceeds the input limit.")
        result = converter.convert(inputs, outdir=output, out_type=request.out_type,
            preparation=PreparationPolicy(**request.preparation.model_dump()),
            runtime=RuntimeOptions(fail_fast=request.fail_fast, recursive=request.recursive,
                insdc_default=request.insdc_default, resource_overrides=overrides,
                metadata_timeout_seconds=limits.metadata_timeout_seconds, metadata_max_requests=limits.metadata_max_requests))
    publish(directory, result)


if __name__ == "__main__":
    logging.basicConfig(level=logging.CRITICAL)
    workspace = Path(sys.argv[1]).resolve()
    try:
        run(workspace)
    except Exception as error:
        diagnostic = diagnose(error, stage="conversion")
        write_json(workspace / "failure.json", portable(diagnostic.to_dict(), workspace))
        sys.exit(1)
