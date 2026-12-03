# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Structured recovery facts at remote I/O boundaries, scoped to a conversion.

No warning-text parsing or global exception tracing. Local parsing and semantic
disagreements are outside these boundaries. Existing exceptions still propagate.
"""
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from functools import wraps
from json import JSONDecodeError
import xml.etree.ElementTree as ET
from urllib.parse import parse_qs, urlencode, urlsplit

from .runtime_contracts import RetryCategory, SafeErrorEnvelope


@dataclass(frozen=True)
class ProviderIssue:
    reason: str
    operation: str
    error: SafeErrorEnvelope
    retry_at: float | None = None
    request: dict | None = None

    def to_dict(self):
        value = {'reason': self.reason, 'operation': self.operation, 'error': self.error.to_dict()}
        if self.retry_at is not None:
            value['retry_at'] = self.retry_at
        if self.request is not None:
            value['request'] = self.request
        return value


_issues = ContextVar('msc_provider_issues', default=None)
_operation = ContextVar('msc_provider_operation', default='metadata_retrieval')
_provider = ContextVar('msc_issue_provider', default=None)
_file_intents = ContextVar('msc_file_intents', default=None)
_file_owner = ContextVar('msc_file_owner', default=None)


@contextmanager
def file_report_recording(sink):
    token = _file_intents.set(sink)
    try:
        yield
    finally:
        _file_intents.reset(token)


@contextmanager
def file_report_sample(study, sample):
    token = _file_owner.set((study, sample))
    try:
        yield
    finally:
        _file_owner.reset(token)


def record_file_intent(descriptor, runs):
    sink, owner = _file_intents.get(), _file_owner.get()
    if sink is not None and owner and all(owner) and descriptor:
        sink(descriptor, *owner, sorted(set(filter(None, runs))))


@contextmanager
def speculative_lookup():
    """The ordinary, owner-scoped fallback records the outcome of an unsuccessful batch probe."""
    token = _issues.set(None)
    try:
        yield
    finally:
        _issues.reset(token)


def snapshot():
    return dict(_issues.get() or {})


def recovery_for_operation(issue):
    """A partial operation can replay only a recorded, independently bound request."""
    if not issue:
        return {"eligible": False, "reason": "no_retryable_source_evidence"}
    if isinstance(issue, ProviderIssue):
        issue = issue.to_dict()
    error = issue["error"]
    evidence = {"eligible": False, "reason": issue["reason"], "correlation_id": error["correlation_id"]}
    if error["retry_category"] != "retryable":
        return evidence
    from .sources.insdc import file_report_request
    request = issue.get("request") or {}
    expected = file_report_request(request.get("accession"))
    if error.get("provider") == "ena" and expected and expected == request:
        evidence.update(eligible=True, replay="ena_file_report", request=expected)
    if issue.get("retry_at") is not None:
        evidence["retry_at"] = issue["retry_at"]
    return evidence


def restore(issues):
    current = _issues.get()
    if current is not None:
        current.update(issues)


def recover(error):
    """Call only when an alternative actually recovered the requested evidence."""
    issue = getattr(error, '_msc_provider_issue', None)
    if issue is not None:
        restore({issue.error.correlation_id: (issue, True)})


def record(error, provider=None):
    from dataclasses import replace
    import requests
    from .converters.unified.outcomes import failure
    from .sources.errors import MetadataSourceError
    issue = getattr(error, '_msc_provider_issue', None)
    cause = error.__cause__
    seen = set()
    while issue is None and cause is not None and id(cause) not in seen:
        seen.add(id(cause))
        issue = getattr(cause, '_msc_provider_issue', None)
        cause = cause.__cause__
    if issue is None:
        envelope, retry_at = failure(error, stage='retrieval', provider=provider, item_id=None)
        if isinstance(error, MetadataSourceError):
            reason = error.code
        elif isinstance(error, (JSONDecodeError, ET.ParseError, UnicodeDecodeError)):
            reason = 'provider_response_invalid'
            envelope = replace(envelope, retry_category=RetryCategory.RETRYABLE)
        elif envelope.http_status is not None:
            reason = 'provider_http_failure'
        elif envelope.retry_category is RetryCategory.RETRYABLE or isinstance(error, requests.RequestException):
            reason = 'provider_transport_failure'
        else:
            return None
        issue = ProviderIssue(reason, _operation.get(), envelope, retry_at)
        error._msc_provider_issue = issue
    current = _issues.get()
    if current is not None and issue.error.correlation_id not in current:
        current[issue.error.correlation_id] = (issue, False)
        from .conversion_logging import emit
        emit('provider_issue', level='WARNING', provider=issue.error.provider, **issue.to_dict())
    return issue


def _remote_provider(args, kwargs):
    url = kwargs.get('url') or (args[1] if len(args) > 1 and isinstance(args[1], str) else '')
    host = urlsplit(url).hostname or ''
    if '/ena/' in url:
        return 'ena'
    if 'biostudies' in url:
        return 'biostudies'
    if '/biosamples/' in url:
        return 'biosamples'
    if host == 'pmc.ncbi.nlm.nih.gov':
        return 'pubmed'
    if 'eutils.ncbi' in host:
        params = kwargs.get('params', args[2] if len(args) > 2 else None)
        # requests accepts mappings, ordered pairs and already encoded queries.
        # Provider attribution must not narrow that existing transport contract.
        try:
            query = (params.decode('ascii') if isinstance(params, bytes) else
                     params if isinstance(params, str) else urlencode(params or {}, doseq=True))
            databases = parse_qs(query).get('db') or parse_qs(urlsplit(url).query).get('db')
            return databases[0] if databases else 'ncbi'
        except (TypeError, ValueError, UnicodeError):
            return 'ncbi'
    if 'geo' in url:
        return 'geo'
    return {'ena_portal': 'ena', 'ncbi_eutils': 'ncbi'}.get(
        getattr(args[0], 'service', None) if args else None, 'provider')


def provider_boundary(*, provider=None, operation=None, request=None):
    """Record exhausted transport/parse failures, never intermediate attempts."""
    def decorate(call):
        @wraps(call)
        def wrapped(*args, **kwargs):
            provider_token = _provider.set(provider(*args, **kwargs) if callable(provider) else provider or _provider.get() or _remote_provider(args, kwargs))
            operation_token = _operation.set(operation(*args, **kwargs) if callable(operation) else operation or _operation.get())
            try:
                return call(*args, **kwargs)
            except Exception as error:
                issue = record(error, _provider.get())
                if issue is not None and request is not None:
                    from dataclasses import replace
                    descriptor = request(*args, **kwargs)
                    if descriptor:
                        issue = replace(issue, request=descriptor)
                        error._msc_provider_issue = issue
                        restore({issue.error.correlation_id: (issue, False)})
                raise
            finally:
                _operation.reset(operation_token)
                _provider.reset(provider_token)
        return wrapped
    return decorate


@contextmanager
def collect_provider_issues(item):
    token = _issues.set({})
    try:
        yield
    finally:
        from .converters.unified.contracts import Diagnostic
        from .diagnostics import CATALOGUE, retry_advice
        found = snapshot()
        _issues.reset(token)
        unresolved = []
        for issue, recovered in found.values():
            item.diagnostics.append(Diagnostic(
                'provider_recovered' if recovered else 'source_partial',
                f"{issue.error.provider}: {issue.operation}: {issue.reason}",
                'retrieval', 'info' if recovered else 'warning', provider_issue=issue,
                action=None if recovered else retry_advice(issue.error, issue.retry_at) or CATALOGUE.get(issue.reason, (None, None))[1],
                provider=issue.error.provider, operation=issue.operation, correlation_id=issue.error.correlation_id))
            if not recovered:
                unresolved.append(issue)
        if unresolved:
            if any(issue.request for issue in unresolved):
                item.preparation.append({'operation':'provider_issue_summary', 'completeness':item.completeness,
                    'status':item.status, 'unresolved':[issue.error.correlation_id for issue in unresolved]})
            if item.execution == 'succeeded':
                item.completeness = item.status = 'partial'
            if item.error is not None and item.error.error_type == 'InputError' and any(
                d.code == 'source_failed' for d in item.diagnostics
            ):
                cause = next((i for i in unresolved if i.error.retry_category is RetryCategory.RETRYABLE), unresolved[0])
                item.error, item.retry_at = cause.error, cause.retry_at
