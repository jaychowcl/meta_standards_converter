# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""The HTTP submission contract. Only the service resolves file and directory names."""
import json
import os
import re
from dataclasses import asdict, dataclass, fields
from pathlib import Path, PurePosixPath
from typing import Any, Literal
from urllib.parse import urlsplit

from pydantic import BaseModel, ConfigDict, Field, model_validator

from ..converters import InputSpec, PreparationPolicy
from ..converters.unified.discovery import ALIASES
from ..converters.unified.options import INPUT, METADATA_INPUTS, METADATA_TARGETS, OUTPUT, settings
from ..magetab.constructor import PLATFORM_HANDLER_KEYS
from ..metadata.harmonization_overrides import validate_harmonization_overrides
from ..retrieval import DEFAULT_PROVIDER_HOST_SUFFIXES
from ..sources.archive_support import accession_kind


@dataclass(frozen=True)
class Limits:
    max_body_bytes: int = 128 * 1024 * 1024
    max_files: int = 128
    max_inputs: int = 32
    max_jobs: int = 64
    retention_seconds: int = 86400
    metadata_timeout_seconds: int = 300
    metadata_max_requests: int = 200
    job_timeout_seconds: int = 1800

    @classmethod
    def from_env(cls):
        values = {f.name: int(os.environ.get("MSC_" + f.name.upper(), f.default)) for f in fields(cls)}
        if min(values.values()) <= 0:
            raise ValueError("MSC service limits must be positive integers")
        return cls(**values)


def capabilities(limits):
    build = Path(__file__).resolve().parents[3] / "build.json"
    return {
        "build": json.loads(build.read_text()) if build.is_file() else {"version": "source", "revision": None},
        "api_version": "1", "input_types": sorted(METADATA_INPUTS),
        "input_aliases": {k: v for k, v in ALIASES.items() if v in METADATA_INPUTS},
        "output_types": sorted(METADATA_TARGETS),
        "input_options": {k: sorted("include_evidence" if opt == "evidence_dir" else opt for opt in INPUT[k])
                          for k in sorted(METADATA_INPUTS) if k != "ae_accession"} | {"ae_accession": []},
        "companion_roles": {"magetab": ["idf", "sdrf"]},
        "insdc_choices": ["ena", "sra"], "manifest_version": "2.0",
        "output_options": {k: sorted(OUTPUT[k]) for k in sorted(METADATA_TARGETS)},
        "platform_handlers": list(PLATFORM_HANDLER_KEYS),
        "magetab_views": ["detailed", "curator"], "enrichment": ["standard", "curators", "off"],
        "provider_host_suffixes": sorted(DEFAULT_PROVIDER_HOST_SUFFIXES),
        "defaults": {"in_type": "auto", "preparation": asdict(PreparationPolicy()), "magetab_view": "detailed",
                     "aggregate": False, "allow_invalid": False, "remove_empty": True, "platform_handler": None,
                     "include_evidence": False, "fail_fast": False, "recursive": False, "insdc_default": "ena"},
        "limits": asdict(limits),
    }


class Contract(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)


class Preparation(Contract):
    enrichment: Literal["standard", "curators", "off"] = "standard"
    expand_studies: bool = True
    linked_metadata: bool = True
    peer_provider: bool = True


class ReaderOptions(Contract):
    remove_empty: bool | None = None
    sdrf_sources: list[str] | None = None


class Input(Contract):
    id: str = Field(min_length=1, max_length=100, pattern=r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
    sources: list[str] = Field(min_length=1)
    in_type: str | None = None
    companions: dict[str, str | list[str]] = Field(default_factory=dict)
    preparation: Preparation | None = None
    input_options: ReaderOptions = Field(default_factory=ReaderOptions)
    output_options: dict[str, Any] = Field(default_factory=dict)
    include_evidence: bool = False


class Manifest(Contract):
    schema_version: Literal["2.0"]
    inputs: list[Input] = Field(min_length=1)


class Submission(Contract):
    out_type: str
    inputs: list[Input] = Field(default_factory=list)
    input_manifest: str | None = None
    in_type: str = "auto"
    preparation: Preparation = Field(default_factory=Preparation)
    output_options: dict[str, Any] = Field(default_factory=dict)
    replacement_profile_file: str | None = None
    insdc_default: Literal["ena", "sra"] = "ena"
    fail_fast: bool = False
    recursive: bool = False

    @model_validator(mode="after")
    def check(self):
        if self.out_type not in METADATA_TARGETS:
            raise ValueError("Choose a metadata output type: csv, json, magetab, tsv.")
        if not self.inputs and not self.input_manifest:
            raise ValueError("Supply inputs or an uploaded version 2.0 manifest.")
        return self


def relative_name(value):
    if not isinstance(value, str) or not value or len(value) > 512 or "\\" in value:
        raise ValueError("Use a relative upload name.")
    parts = value.split("/")
    if any(p in {"", ".", ".."} or len(p.encode()) > 240 or p.startswith(".") or
           any(ord(c) < 32 or c in ':<>"|?*' for c in p) for p in parts):
        raise ValueError("Use a relative upload name with ordinary filename components.")
    return PurePosixPath(*parts)


def upload_path(root, value):
    return root.joinpath(*relative_name(value).parts)


def read_small_json(path):
    if not path.is_file() or path.stat().st_size > 1024 * 1024:
        raise ValueError("Provide an uploaded JSON configuration file of at most 1 MiB.")
    return json.loads(path.read_bytes())


def reader(value):
    if value is None or value == "auto":
        return None
    value = ALIASES.get(value, value)
    if value not in METADATA_INPUTS:
        raise ValueError("Choose a supported metadata input reader.")
    return value


def source(value, root):
    if "://" in value:
        url = urlsplit(value)
        host = (url.hostname or "").lower()
        if (url.scheme != "https" or url.username is not None or url.password is not None or
            url.port not in {None, 443} or not any(host == h or host.endswith("." + h) for h in DEFAULT_PROVIDER_HOST_SUFFIXES)):
            raise ValueError("Use an approved provider HTTPS URL.")
        return value
    if value == ".":
        return root
    path = upload_path(root, value)
    if path.exists():
        return path
    token = value.upper()
    if re.fullmatch(r"GSE\d+|E-[A-Z]+-\d+|S-[A-Z]+\d+", token):
        return token
    try:
        return accession_kind(token)[0]
    except ValueError:
        raise ValueError(f"Upload the referenced file or select a valid accession: {value}") from None


def companion(value, root):
    bound = source(value, root)
    if (isinstance(bound, Path) and bound.is_file()) or (isinstance(bound, str) and bound.startswith("https://")):
        return str(bound)
    raise ValueError("Bind a companion to an uploaded file or an approved HTTPS URL.")


def output_options(target, options):
    result = settings(options, OUTPUT[target], "output options")
    if "platform_handler" in result and result["platform_handler"] not in PLATFORM_HANDLER_KEYS:
        raise ValueError("Choose a supported platform handler.")
    if "replacement_profile" in result:
        result["replacement_profile"] = validate_harmonization_overrides(result["replacement_profile"])
    return result


def bind_submission(request, workspace, limits):
    """Bind only registered uploads and approved sources before accepting a job."""
    uploads = workspace / "uploads"
    entries = [(item, uploads) for item in request.inputs]
    if request.input_manifest:
        path = upload_path(uploads, request.input_manifest)
        manifest = Manifest.model_validate(read_small_json(path))
        entries = [(item, path.parent) for item in manifest.inputs] + entries
    if len(entries) > limits.max_inputs or len({item.id for item, _ in entries}) != len(entries):
        raise ValueError("Use unique input IDs within the advertised batch limit.")
    references = sum(len(item.sources) + sum(1 if isinstance(v, str) else len(v) for v in item.companions.values())
                     + len(item.input_options.sdrf_sources or ()) for item, _ in entries)
    if references > limits.max_files + limits.max_inputs:
        raise ValueError("Too many source and companion references.")
    forced = reader(request.in_type)
    common = output_options(request.out_type, request.output_options)
    if request.replacement_profile_file:
        if "replacement_profile" in common:
            raise ValueError("Supply a replacement profile once.")
        common.update(output_options(request.out_type, {"replacement_profile": read_small_json(
            upload_path(uploads, request.replacement_profile_file))}))
    specs = []
    for item, base in entries:
        sources = [source(v, base) for v in item.sources]
        kind = reader(item.in_type) or forced
        companions = {}
        for role, values in item.companions.items():
            if role not in {"idf", "sdrf"}:
                raise ValueError("Use idf and sdrf companion roles for MAGE-TAB.")
            values = [values] if isinstance(values, str) else values
            if not values or (role == "idf" and len(values) != 1):
                raise ValueError("Bind one IDF and at least one SDRF.")
            values = [companion(v, base) for v in values]
            companions[role] = values[0] if role == "idf" else values
        opts = item.input_options.model_dump(exclude_none=True)
        if "sdrf_sources" in opts:
            opts["sdrf_sources"] = [companion(v, base) for v in opts["sdrf_sources"]]
        if kind == "ae_accession" and opts.get("sdrf_sources"):
            raise ValueError("Bind SDRF overrides to an uploaded or URL IDF.")
        if item.include_evidence:
            opts["evidence_dir"] = str(workspace / "evidence" / item.id)
        if kind:
            settings(opts, INPUT[kind], f"{kind} input options")
            if companions and kind != "magetab":
                raise ValueError("MAGE-TAB companion roles require a MAGE-TAB input.")
        options = output_options(request.out_type, common | item.output_options)
        specs.append(InputSpec(sources=sources[0] if len(sources) == 1 else sources, id=item.id, in_type=kind,
                               companions=companions, input_options=opts, output_options=options,
                               preparation=PreparationPolicy(**item.preparation.model_dump()) if item.preparation else None))
    return specs
