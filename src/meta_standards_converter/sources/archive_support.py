# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Transport and result containers; no shared archive discovery workflow."""
from meta_standards_converter.provider_issues import provider_boundary, _remote_provider
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any
import hashlib
import json
import re
import threading
from types import SimpleNamespace
import xml.etree.ElementTree as ET

from meta_standards_converter.helpers.request_helper import RateLimitedRequester, RequestSettings, NCBIApplicationIdentity
from meta_standards_converter.runtime_contracts import get_resource_profile, require_disk_headroom
from meta_standards_converter.xml_safety import parse_xml, read_limited_response, XMLSizeLimitError


@dataclass(frozen=True)
class StudySeed:
    study: str
    primary: str


@dataclass
class Resolution:
    studies: list[StudySeed] = field(default_factory=list)
    issues: list[str] = field(default_factory=list)
    failures: list[Exception] = field(default_factory=list, repr=False, compare=False)


@dataclass
class StudyRecords:
    seed: StudySeed
    xml: list[ET.Element] = field(default_factory=list)
    indexed: dict[str, list[dict]] = field(default_factory=dict)
    linked: list[dict] = field(default_factory=list)
    issues: list[str] = field(default_factory=list)
    failures: list[Exception] = field(default_factory=list, repr=False, compare=False)

    empty_search_provider: str | None = None


def scope_records(records, selected_ids):
    """Filter verified archive identities before any per-member supplementation."""
    wanted = set(selected_ids)
    run_key = 'run_accession'
    sample_keys = ('sample_accession', 'secondary_sample_accession')
    owner_keys = (*sample_keys, 'experiment_accession')
    def selected(row):
        return any(row.get(k) in wanted for k in (run_key, *owner_keys))
    if 'read_run' in records.indexed:
        runs = [r for r in records.indexed['read_run'] if selected(r)]
        records.indexed['read_run'] = runs
        allowed = wanted | {r[k] for r in runs for k in owner_keys if r.get(k)}
        for kind, keys in [('read_experiment', owner_keys), ('sample', sample_keys)]:
            if kind in records.indexed:
                records.indexed[kind] = [r for r in records.indexed[kind] if any(r.get(k) in allowed for k in keys)]
    def node_ids(node):
        if node is None:
            return set()
        return {node.get('accession'), node.get('alias')} | {c.text for c in node.findall('IDENTIFIERS/*')}
    for root in records.xml:
        for pack in root.findall('EXPERIMENT_PACKAGE'):
            scoped_owner = bool(wanted & (node_ids(pack.find('EXPERIMENT')) | node_ids(pack.find('SAMPLE'))))
            if scoped_owner:
                continue
            run_set = pack.find('RUN_SET')
            if run_set is not None:
                for run in list(run_set.findall('RUN')):
                    if not wanted & node_ids(run):
                        run_set.remove(run)
            if run_set is None or run_set.find('RUN') is None:
                root.remove(pack)


def accession_kind(value):
    value = str(value).strip().upper()
    for kind, pattern in [('study', r'[SED]RP\d+'), ('experiment', r'[SED]RX\d+'),
                          ('run', r'[SED]RR\d+'), ('sample', r'[SED]RS\d+'),
                          ('project', r'PRJ(?:NA|EB|DB|DA)\d+'),
                          ('biosample', r'SAM(?:N|EA|D)\d+')]:
        if re.fullmatch(pattern, value):
            return value, kind
    from ..converters.unified.contracts import InputError
    raise InputError('invalid_accession', 'Enter an SRA, ENA or DDBJ study, project, sample, experiment or run accession.')


def identifier(node):
    if node is None:
        return None
    return node.get('accession') or node.findtext('IDENTIFIERS/PRIMARY_ID')


def chunks(values, size=100):
    for start in range(0, len(values), size):
        yield values[start:start + size]


def publication_ids(records):
    """All explicitly linked PMIDs, including entity-scoped retrieval targets."""
    from .archive_publications import references
    return {r['pubmed_id'] for r in references(records) if r.get('pubmed_id')}


def bounded_body(requester, url, params, limit):
    """Keep the shared in-flight slot until the streamed response has been read and closed."""
    def consume(response):
        try:
            response.raise_for_status()
            return read_limited_response(response,max_bytes=limit)
        finally:
            response.close()
    if isinstance(requester, RateLimitedRequester):
        return requester.consume(url, consume, params=params, stream=True)
    return consume(requester.get(url, params=params, stream=True))


class ArchiveHTTP:
    def __init__(self, service, requester=None, resource_profile='standard', evidence_dir=None):
        self.profile = get_resource_profile(resource_profile)
        self.requester = requester or RateLimitedRequester(service=service,
            settings=RequestSettings.from_resource_profile(self.profile))
        self.identity = NCBIApplicationIdentity()
        self.downloaded_bytes = 0
        self._download_lock = threading.RLock()
        self.evidence_dir = Path(evidence_dir) if evidence_dir else None

    @provider_boundary(provider=lambda *args, **kwargs: _remote_provider(args, kwargs))
    def get(self, url, params=None, fmt='xml'):
        from ..metadata.retrieval_budget import _check_cancelled
        _check_cancelled()
        params = dict(params or {})
        if url.startswith(('https://eutils.ncbi.nlm.nih.gov/', 'https://pmc.ncbi.nlm.nih.gov/tools/idconv/')):
            params.update(self.identity.params())
        with self._download_lock:
            remaining = self.profile.max_aggregate_download_bytes - self.downloaded_bytes
        if remaining <= 0:
            raise ValueError("Archive aggregate download budget exhausted")
        if isinstance(self.requester, RateLimitedRequester):
            return self.requester.consume(url, lambda response: self._consume(response, fmt),
                                          params=params, stream=True)
        response = self.requester.get(url, params=params, stream=True)
        return self._consume(response, fmt)

    def metrics(self):
        from .contracts import request_metrics
        return request_metrics(self.requester)

    def _consume(self, response, fmt):
        from ..helpers.metadata_stream import response_deadline, split_payload, BatchPayloadFailure
        from ..metadata.retrieval_budget import _check_cancelled
        from ..conversion_logging import stage
        import requests
        try:
            response.raise_for_status()
            def counted_chunks(**kwargs):
                for chunk in response.iter_content(**kwargs):
                    check()
                    with self._download_lock:
                        if self.downloaded_bytes + len(chunk) > self.profile.max_aggregate_download_bytes:
                            # Consume the remaining allowance even when this
                            # chunk cannot be retained. Later calls must not
                            # reuse the credit after an oversized failed body.
                            self.downloaded_bytes = self.profile.max_aggregate_download_bytes
                            raise XMLSizeLimitError('Archive aggregate download budget exhausted')
                        self.downloaded_bytes += len(chunk)
                    yield chunk
            bounded = SimpleNamespace(headers=response.headers, iter_content=counted_chunks)
            with response_deadline(response, self.profile.metadata_response_timeout_seconds) as check, stage('body_transfer'):
                raw = read_limited_response(bounded, max_bytes=self.profile.max_xml_bytes, chunk_size=65536)
        except (requests.ConnectionError, requests.Timeout, requests.exceptions.ChunkedEncodingError,
                requests.exceptions.ContentDecodingError) as exc:
            if split_payload.get():
                raise BatchPayloadFailure(type(exc).__name__) from exc
            raise
        finally:
            response.close()
        if self.evidence_dir:
            require_disk_headroom(self.evidence_dir, required_bytes=max(1, len(raw)),
                                  headroom_fraction=self.profile.disk_headroom_fraction)
            self.evidence_dir.mkdir(parents=True, exist_ok=True)
            # No credentials, request URLs or field-level provenance in the evidence names.
            digest = hashlib.sha256(raw).hexdigest()
            path = self.evidence_dir / (digest + ('.xml' if fmt == 'xml' else '.json' if fmt == 'json' else '.txt'))
            with self._download_lock:
                if not path.exists():
                    path.write_bytes(raw)
        if fmt == 'xml':
            root = parse_xml(raw, max_bytes=self.profile.max_xml_bytes)
            if root.tag == 'ERROR' or root.find('.//ERROR') is not None:
                raise ValueError('Provider returned an XML error')
            return root
        if fmt == 'json':
            result = json.loads(raw)
            if isinstance(result, dict) and result.get('error'):
                raise ValueError('Provider returned a JSON error')
            return result
        return raw.decode('utf-8-sig')


def attempt(records, label, call):
    """Independent retrieval failure, with no request secrets in diagnostics."""
    try:
        return call()
    except Exception as error:
        from ..metadata.retrieval_budget import _BudgetExhausted
        if isinstance(error, _BudgetExhausted): raise
        records.issues.append(f'{label}: {type(error).__name__}')
        if hasattr(records, 'failures'):
            records.failures.append(error)
        return None
