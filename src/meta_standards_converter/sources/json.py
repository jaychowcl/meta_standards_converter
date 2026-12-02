# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Load parsed MINiML or canonical Atlas v1 JSON as study-scoped packages."""

from __future__ import annotations
from meta_standards_converter.conversion_logging import measured

import json
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Mapping

from meta_standards_converter.atlas_v1 import AtlasV1Reader
from meta_standards_converter.miniml import MINiMLCodec, MINiMLPackage, MINiMLValidationIssue


@dataclass(frozen=True)
class DatasetPackageGroup:
    """One study-sized group of parsed MINiML packages."""

    dataset_id: str
    packages: tuple[MINiMLPackage, ...]
    source_accession: str | None = None
    source_packages: tuple[MINiMLPackage, ...] | None = None
    harmonization_resolution: Any | None = None
    source_history: tuple[Mapping[str, Any], ...] = ()

    def resolved(self, *, replacement_profile: Mapping[str, Any] | None = None) -> "DatasetPackageGroup":
        from meta_standards_converter.metadata.harmonization_overrides import resolve_harmonization_overrides

        codec = MINiMLCodec()
        if replacement_profile is None:
            # Immutable packages can be validated without a mapping round trip.
            # Keep this behavior in the group interface so injected groups own
            # their resolution behavior too.
            return replace(self, packages=codec.decode_many(self.packages).packages,
                           source_packages=self.packages)
        resolution = resolve_harmonization_overrides(
            tuple(codec.encode(package) for package in self.packages),
            replacement_profile,
            enabled=replacement_profile is not None,
        )
        if resolution.warnings:
            from ..magetab.findings import report
            for warning in resolution.warnings:
                report('replacement_unapplied', warning, field='annotation replacements', location=self.dataset_id,
                       study=self.dataset_id, stage='preparation',
                       action='Check the replacement profile and the original annotations for the affected fields.')
        return replace(
            self, packages=codec.decode_many(resolution.packages).packages,
            source_packages=self.packages,
            harmonization_resolution=resolution,
        )


@dataclass(frozen=True)
class SourceLoadResult:
    """Groups and non-fatal source diagnostics."""

    groups: tuple[DatasetPackageGroup, ...]
    warnings: tuple[str, ...] = ()
    diagnostics: tuple[MINiMLValidationIssue, ...] = ()


def _invalid_document(message):
    from ..converters.unified.contracts import InputError
    return InputError("invalid_metadata", message)


class JSONPackageSource:
    """Recognize native MINiML payloads and canonical Atlas v1 documents."""

    def __init__(self, atlas_reader: AtlasV1Reader | None = None) -> None:
        self._atlas_reader = atlas_reader or AtlasV1Reader()
        self._codec = MINiMLCodec()

    @measured("load")
    def load(self, path: str | Path) -> SourceLoadResult:
        source = Path(path)
        return self.decode_file(source, source.read_bytes())

    def decode_file(self, source, raw):
        from .receipts import read_records
        payload = json.loads(raw)
        records = read_records(source, raw, payload)
        if records is None:
            return self.decode(payload, fallback=Path(source).stem)
        groups = []
        offset = 0
        for record in records:
            end = offset + record["package_count"]
            groups.append(DatasetPackageGroup(record["dataset_id"], self._codec.decode_many(payload[offset:end]).packages,
                                              source_history=tuple(record["history"])))
            offset = end
        return self._validate_result(self._source_result(tuple(groups)))

    def decode(self, payload: Any, *, fallback: str = "input", newly_parsed: bool = False) -> SourceLoadResult:
        """Decode metadata, distinguishing fresh provider parses from unreceipted packages."""
        if isinstance(payload, MINiMLPackage):
            payload = payload.to_mapping()
        elif isinstance(payload, (list, tuple)):
            payload = [p.to_mapping() if isinstance(p, MINiMLPackage) else p for p in payload]
        if isinstance(payload, Mapping) and "harmonization_overrides" in payload:
            raise _invalid_document("Embedded harmonization_overrides are no longer supported; pass replacement_profile or --replacement-profile-file to the converter.")
        if isinstance(payload, Mapping) and "miniml_json" in payload:
            return self._validate_result(self._agentic_envelope(payload, fallback))
        if isinstance(payload, Mapping) and (
            "schema_version" in payload or "accessions" in payload
        ):
            return self._validate_result(self._atlas_v1(payload))
        packages = payload if isinstance(payload, list) else [payload]
        if not packages:
            raise _invalid_document("JSON source contains no convertible package groups.")
        for index, package in enumerate(packages, start=1):
            if not isinstance(package, Mapping):
                raise _invalid_document(
                    f"Parsed MINiML package {index} must be a JSON object."
                )
        return self._validate_result(
            self._source_result(self._group_packages(packages, fallback, newly_parsed=newly_parsed))
        )

    def _agentic_envelope(
        self, payload: Mapping[str, Any], fallback: str
    ) -> SourceLoadResult:
        document = payload.get("miniml_json")
        packages = document if isinstance(document, list) else [document]
        if not packages or any(not isinstance(package, Mapping) for package in packages):
            raise _invalid_document("Agentic Curator miniml_json must be an object or non-empty object list.")
        return self._source_result(self._group_packages(packages, fallback))

    def _validate_result(self, result: SourceLoadResult) -> SourceLoadResult:
        if not result.groups:
            raise _invalid_document("JSON source contains no convertible package groups.")
        if not any(
            package.samples
            for group in result.groups
            for package in group.packages
        ):
            raise _invalid_document("JSON source contains no convertible samples.")
        return result

    @staticmethod
    def _as_list(value: Any) -> list[Any]:
        if value is None:
            return []
        return value if isinstance(value, list) else [value]

    def _atlas_v1(self, payload: Mapping[str, Any]) -> SourceLoadResult:
        result = self._atlas_reader.from_mapping(payload)
        groups = tuple(
            DatasetPackageGroup(
                dataset.dataset_id,
                self._dedupe_samples(
                    self._atlas_packages(dataset.dataset_id, dataset.metadata)
                ),
                source_accession=dataset.dataset_id,
                source_history=dataset.source_history,
            )
            for dataset in result.datasets
        )
        return self._source_result(groups, result.warnings)

    @staticmethod
    def _atlas_packages(
        dataset_id: str, metadata: Mapping[str, Any]
    ) -> list[Mapping[str, Any]]:
        if set(metadata) != {"packages"}:
            return [metadata]
        packages = metadata["packages"]
        if not isinstance(packages, list):
            raise ValueError(
                f"Atlas v1 dataset {dataset_id} metadata.packages must be a list."
            )
        if any(not isinstance(package, Mapping) for package in packages):
            raise ValueError(
                f"Atlas v1 dataset {dataset_id} metadata.packages must contain objects."
            )
        return packages

    def _group_packages(
        self, packages: list[Mapping[str, Any]], fallback: str, *, newly_parsed: bool = False
    ) -> tuple[DatasetPackageGroup, ...]:
        grouped: dict[str, list[Mapping[str, Any]]] = {}
        for package in packages:
            dataset_id = self._dataset_id(package) or fallback
            grouped.setdefault(dataset_id, []).append(package)
        return tuple(
            DatasetPackageGroup(dataset_id, self._dedupe_samples(values),
                                source_history=() if newly_parsed else ({"stage": "msc.prior_status_unknown"},))
            for dataset_id, values in grouped.items()
        )

    def _dedupe_samples(
        self, packages: list[Mapping[str, Any]]
    ) -> tuple[MINiMLPackage, ...]:
        seen: dict[str, Mapping[str, Any]] = {}
        retained: list[dict[str, Any]] = []
        for package_index, package in enumerate(packages, start=1):
            copied = deepcopy(dict(package))
            raw_samples = copied.get("sample", [])
            samples = (
                []
                if raw_samples is None
                else raw_samples if isinstance(raw_samples, list) else [raw_samples]
            )
            unique = []
            for sample_index, sample in enumerate(samples):
                if not isinstance(sample, Mapping):
                    raise ValueError(
                        f"Parsed MINiML package {package_index} "
                        f"sample[{sample_index}] must be an object."
                    )
                accession = self._sample_accession(sample)
                if not accession:
                    unique.append(dict(sample))
                    continue
                existing = seen.get(accession)
                if existing is not None:
                    if existing != sample:
                        raise ValueError(
                            f"Sample {accession} has conflicting metadata"
                        )
                    continue
                seen[accession] = sample
                unique.append(dict(sample))
            copied["sample"] = unique
            if unique or not samples:
                retained.append(copied)
        return self._codec.decode_many(retained).packages

    def _source_result(
        self,
        groups: tuple[DatasetPackageGroup, ...],
        warnings: tuple[str, ...] = (),
    ) -> SourceLoadResult:
        diagnostics = tuple(
            issue
            for group in groups
            for package in group.packages
            for issue in package.validate()
        )
        return SourceLoadResult(groups, tuple(warnings), diagnostics)

    def _dataset_id(self, package: Mapping[str, Any]) -> str | None:
        series = package.get("series")
        if not isinstance(series, Mapping):
            return None
        iid = series.get("iid")
        if iid:
            return str(iid)
        accessions = series.get("accession", [])
        values = accessions if isinstance(accessions, list) else [accessions]
        for accession in values:
            value = (
                accession.get("value")
                if isinstance(accession, Mapping)
                else accession
            )
            if value:
                return str(value)
        return None

    def _sample_accession(self, sample: Mapping[str, Any]) -> str | None:
        accessions = sample.get("accession", [])
        values = accessions if isinstance(accessions, list) else [accessions]
        for accession in values:
            value = (
                accession.get("value")
                if isinstance(accession, Mapping)
                else accession
            )
            if value:
                return str(value)
        return str(sample.get("iid")) if sample.get("iid") else None
