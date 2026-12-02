# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Public requests and outcomes for the unified conversion boundary."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any, Mapping
from meta_standards_converter.runtime_contracts import SafeErrorEnvelope
from meta_standards_converter.provider_issues import ProviderIssue
from .requests import PreparationPolicy
from meta_standards_converter.sources.contracts import RequestMetrics


@dataclass(frozen=True)
class InputSpec:
    """One logical input. Sources may include explicitly bound companions."""

    sources: Any
    id: str | None = None
    in_type: str | None = None
    companions: Mapping[str, Any] = field(default_factory=dict)
    metadata: Any = None
    preparation: PreparationPolicy | None = None
    input_options: Mapping[str, Any] = field(default_factory=dict)
    output_options: Mapping[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class CurationContext:
    """Structured advisory identity; locations stay in Diagnostic.location."""

    dataset_id: str
    entity_type: str
    entity_id: str
    field: str
    reason: str
    package_index: int = 0
    lookup_status: str | None = None
    lookup_provider: str | None = None
    lookup_identifier: str | None = None
    lookup_identifier_kind: str | None = None
    review: dict[str, Any] | None = None


@dataclass(frozen=True)
class Diagnostic:
    code: str
    message: str
    stage: str = "input"
    severity: str = "error"
    provider_issue: ProviderIssue | None = None
    action: str | None = None
    provider: str | None = None
    operation: str | None = None
    location: str | None = None
    correlation_id: str | None = None
    curation: CurationContext | None = None
    dataset_id: str | None = None
    http_status: int | None = None
    resource_guard: dict | None = None
    field: str | None = None
    validation_detail: dict[str, Any] | None = None
    package_index: int | None = None
    archive_files: dict[str, str] | None = None
    archive_verification: dict[str, Any] | None = None
    source_identity: dict | None = None

    def to_dict(self):
        from meta_standards_converter.diagnostics import enrich
        value = {key: value for key, value in vars(enrich(self)).items()
                 if key not in {'provider_issue', 'curation'} and value is not None}
        if self.provider_issue is not None:
            value['provider_issue'] = self.provider_issue.to_dict()
        if self.curation is not None:
            value['curation'] = asdict(self.curation)
            if self.curation.review is None:
                value['curation'].pop('review')
        return value


class InputError(ValueError):
    """A safe, actionable input or capability error."""

    def __init__(self, code, message, *, location=None):
        self.location = location
        self.code = code
        super().__init__(message)


@dataclass
class LoadedInput:
    metadata: Any = None
    expression: Any = None
    assets: tuple = ()
    direct_magetab: Any = None
    source_path: str | None = None
    content_id: str | None = None
    provider: str | None = None
    enrichment_applied: bool = False
    preparation: list[dict] = field(default_factory=list)
    origins: tuple[str, ...] = ()
    companions: Mapping[str, Any] = field(default_factory=dict)
    diagnostics: list[Diagnostic] = field(default_factory=list)


@dataclass
class ConversionItemResult:
    id: str
    source: str
    in_type: str | None = None
    forced: bool = False
    provider: str | None = None
    content_id: str | None = None
    origins: tuple[str, ...] = ()
    companions: dict[str, Any] = field(default_factory=dict)
    route: tuple[str, ...] = ()
    dataset_ids: tuple[str, ...] = ()
    status: str = "failed"
    execution: str = "failed"
    completeness: str = "unknown"
    validation: str = "unknown"
    publication: str = "unknown"
    dataset_outcomes: dict = field(default_factory=dict)
    payload: Any = None
    artifacts: dict[str, str] = field(default_factory=dict)
    diagnostics: list[Diagnostic] = field(default_factory=list)
    preparation: list[dict] = field(default_factory=list)
    error: SafeErrorEnvelope | None = None
    retry_at: float | None = None
    metrics: RequestMetrics = field(default_factory=RequestMetrics)

    def save_json(self, path, *, overwrite=False):
        """Save this converted MINiML payload with its per-dataset scientific receipt."""
        from meta_standards_converter.miniml import MINiMLCodec, MINiMLPackage
        from meta_standards_converter.sources.receipts import publish_with_receipt
        if not self.dataset_outcomes or not isinstance(self.payload, (list, tuple)) or not all(
                isinstance(p, MINiMLPackage) for p in self.payload):
            raise ValueError("save_json requires a completed MINiML conversion payload")
        publish_with_receipt(path, MINiMLCodec().encode_many(self.payload),
                             list(self.dataset_outcomes.values()), overwrite=overwrite)

    def to_dict(self):
        """Serialize a summary without embedding large or scientific payloads."""
        return {
            name: getattr(self, name)
            for name in (
                "id",
                "source",
                "in_type",
                "forced",
                "provider",
                "content_id",
                "origins",
                "companions",
                "route",
                "dataset_ids",
                "status",
                "execution",
                "completeness",
                "validation",
                "publication",
                "dataset_outcomes",
                "artifacts",
                "preparation",
            )
        } | {
            "diagnostics": [d.to_dict() for d in self.diagnostics],
            "error": self.error.to_dict() if self.error else None,
            "retry_at": self.retry_at,
            "metrics": vars(self.metrics).copy(),
        }


@dataclass
class ConversionBatchResult:
    items: list[ConversionItemResult] = field(default_factory=list)

    @property
    def status(self):
        if not self.items or all(i.status in {"failed", "skipped"} for i in self.items):
            return "failed"
        return (
            "complete" if all(i.status == "complete" for i in self.items) else "partial"
        )

    @property
    def partial(self):
        return self.status == "partial"

    def to_dict(self):
        return {
            "operation": "convert",
            "status": self.status,
            "items": [i.to_dict() for i in self.items],
        }
