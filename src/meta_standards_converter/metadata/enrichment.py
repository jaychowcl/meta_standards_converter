# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""
Adds remote metadata lookups to parsed MINiML JSON packages.
"""
from meta_standards_converter.provider_issues import provider_boundary, record
from meta_standards_converter.conversion_logging import measured, progress

import xml.etree.ElementTree as ET
import logging
from meta_standards_converter.conversion_logging import _retained_warning
import time
from copy import deepcopy

import requests

from .session import retrieve_once

from meta_standards_converter.sources.insdc import INSDCWebfetcher
from meta_standards_converter.miniml import MINiMLCodec, MINiMLPackage
from meta_standards_converter.sources.pubmed import PubmedWebFetcher
from meta_standards_converter.runtime_contracts import (
    ResourceProfile,
    get_resource_profile,
)


logger = logging.getLogger(__name__)


from typing import Protocol


class MetadataEnrichment(Protocol):
    """Prepare a candidate using explicit retrieval permissions and session."""
    def enrich_selected(self, data: MINiMLPackage, *, publications: bool,
                        run_metadata: bool, session) -> MINiMLPackage: ...


class MINiMLEnricher:

    def metrics(self):
        from meta_standards_converter.sources.contracts import request_metrics
        return request_metrics(self.pubmed_fetcher, self.insdc_fetcher)

    def __init__(
        self,
        pubmed_fetcher=None,
        insdc_fetcher=None,
        resource_profile: str | ResourceProfile = "standard",
        resource_overrides=None,
        *, publication_identifier_resolver=None,
    ):
        profile = get_resource_profile(
            resource_profile,
            overrides=resource_overrides,
        )
        self.pubmed_fetcher = pubmed_fetcher or PubmedWebFetcher(
            resource_profile=profile
        )
        self.insdc_fetcher = insdc_fetcher or INSDCWebfetcher(
            resource_profile=profile
        )
        self.publication_issues = []
        self._publication_outcomes = {}
        self._run_outcomes = {}
        self.profile = profile
        self.publication_identifier_resolver = publication_identifier_resolver

    @property
    def publication_outcomes(self):
        """Detached lookup evidence for the current enrichment call, not payload data."""
        return tuple(dict(v) for _, v in sorted(self._publication_outcomes.items()))

    @property
    def run_outcomes(self):
        return tuple(dict(v) for _, v in sorted(self._run_outcomes.items()))

    def _publication_outcome(self, kind, identifier, status, error=None, message=None):
        issue = getattr(error, '_msc_provider_issue', None)
        self._publication_outcomes[(kind, str(identifier))] = {
            'identifier_kind': kind, 'identifier': str(identifier), 'status': status,
            'message': message, 'correlation_id': issue.error.correlation_id if issue else None,
        }

    def enrich(self, data: MINiMLPackage, *, session=None) -> MINiMLPackage:
        return self.enrich_selected(data, session=session)

    @measured("enrichment")
    def enrich_selected(self, data: MINiMLPackage, *, publications=True, run_metadata=True, session=None) -> MINiMLPackage:
        """Use the legacy normalization and merge rules with explicit retrieval selection."""
        from .session import PreparationSession
        session = session if session is not None else PreparationSession()
        started = time.monotonic()
        codec = MINiMLCodec()
        package = codec.decode(data).package
        mutable = codec.encode(package)
        self._pubmed_failures = 0
        self._sra_failures = 0
        self.publication_issues = []
        self._publication_outcomes = {}
        self._run_outcomes = {}
        self._identifier_cache = {}
        self._identifier_http = None
        from ..miniml.publication_identifiers import clean_publication_identifiers
        invalid_records = clean_publication_identifiers(mutable)
        native = mutable.get("source", {}).get("format") in {"SRA", "ENA"}
        if publications:
            self._publication_cache = {}
            self.enrich_pubmed(data=mutable, fill_missing=native, session=session)
            children = [entity for sample in mutable.get('sample', [])
                        for entity in (sample, *sample.get('sra_run', []))]
            if native:
                for child in children:
                    if child.get('pubmed_publication') or child.get('pubmed_id'):
                        self.enrich_pubmed({'series': child}, fill_missing=True, session=session)
            for owner in [mutable.get('series', {}), *children]:
                for relation in owner.get('relation', []):
                    if paper := relation.get('publication'):
                        self.enrich_pubmed({'series': {'pubmed_publication': [paper]}}, fill_missing=True, session=session)
            del self._publication_cache
        if native:
            from meta_standards_converter.miniml.archive_entities import declare_ontologies
            from meta_standards_converter.miniml.archive_residuals import finalize, source_records
            declare_ontologies(mutable)
            return finalize(mutable, source_records(package) + invalid_records)
        if run_metadata:
            self.enrich_sra(data=mutable, session=session)
        series = mutable.get("series") if isinstance(mutable.get("series"), dict) else {}
        pubmed_ids = self._dedupe(self._as_list(series.get("pubmed_id")))
        samples = [item for item in self._as_list(mutable.get("sample")) if isinstance(item, dict)]
        sra_accessions = sum(len(self._as_list(item.get("sra_accession"))) for item in samples)
        sra_runs = sum(len(self._as_list(item.get("sra_run"))) for item in samples)
        logger.info(
            "MINiML enrichment stats samples=%s pubmed_ids=%s pubmed_failures=%s sra_accessions=%s sra_runs=%s sra_failures=%s elapsed_seconds=%.3f",
            len(samples),
            len(pubmed_ids),
            self._pubmed_failures,
            sra_accessions,
            sra_runs,
            self._sra_failures,
            time.monotonic() - started,
        )
        return codec.decode(mutable).package

    def enrich_pubmed(self, data: dict, *, fill_missing: bool = False, session=None) -> dict:
        series = data.get("series")
        if not isinstance(series, dict):
            return data

        from ..miniml.publication_identifiers import valid_pubmed_ids, _reviewed_doi
        from ..sources.archive_publications import citation_identifier
        for publication in series.get('pubmed_publication', []):
            if valid_pubmed_ids([publication.get('pubmed_id')]):
                continue
            supplied = [(kind, identifier) for kind in ('pmcid','doi')
                        if (identifier := citation_identifier(kind, publication.get(kind)).get(kind))]
            resolved = {pmid for kind, value in supplied
                        if (pmid := self._resolve_publication_identifier(kind, value, session=session))}
            if len(resolved) > 1:
                message = f"Conflicting publication identifiers for {series.get('iid')}: {supplied} resolve to different PMIDs; retaining the source citation without hydration."
                if message not in self.publication_issues:
                    self.publication_issues.append(message)
                    _retained_warning(logger, message)
            elif resolved:
                publication['pubmed_id'] = resolved.pop()
        pubmed_ids = valid_pubmed_ids(self._as_list(series.get("pubmed_id")))
        if not fill_missing and series.get('pubmed_publication'):
            # Refresh a saved citation through the same conservative hydration
            # contract used by native imports, preserving legacy ID occurrences.
            declared = deepcopy(series.get('pubmed_id'))
            self.enrich_pubmed(data, fill_missing=True, session=session)
            if declared is not None:
                series['pubmed_id'] = declared
            return data
        if fill_missing:
            publications = series.setdefault('pubmed_publication', [])
            from ..miniml.publication_identifiers import relation_owner
            pubmed_ids = valid_pubmed_ids([*pubmed_ids, *[p.get('pubmed_id') for p in publications],
                *[r.get('target') for r in series.get('relation', [])
                  if str(r.get('type', '')).lower() == 'pubmed' and relation_owner(r) is None]])
            if not pubmed_ids:
                return data
            series['pubmed_id'] = pubmed_ids
            fields = ('doi', 'author_list', 'title')
            status_fields = ('status', 'status_term_source_ref', 'status_term_accession_number')
            for pmid in pubmed_ids:
                existing = [p for p in publications if str(p.get('pubmed_id')) == str(pmid)]
                if not existing:
                    existing = [{'pubmed_id': pmid}]
                    publications.extend(existing)
                if all(all(p.get(k) for k in (*fields, *status_fields))
                       and (citation_identifier('doi', p['doi']).get('doi') or _reviewed_doi(p)) for p in existing):
                    continue
                fetched = self._pubmed_publication(pubmed_id=pmid, session=session)
                for publication in existing:
                    deposited = publication.get('doi')
                    if deposited and not citation_identifier('doi', deposited).get('doi'):
                        candidate = citation_identifier('doi', fetched.get('doi')).get('doi')
                        if candidate:
                            publication['msc_doi_review'] = {'deposited_doi': deposited, 'pubmed_id': str(pmid),
                                                             'suggested_doi': candidate, 'provider': 'PubMed'}
                    for field in fields:
                        if not publication.get(field) and fetched.get(field):
                            publication[field] = fetched[field]
                    compatible = all(not publication.get(k) or publication[k] == fetched.get(k) for k in status_fields)
                    if compatible:
                        for field in status_fields:
                            if not publication.get(field) and fetched.get(field):
                                publication[field] = fetched[field]
            return data
        if not pubmed_ids:
            return data

        series["pubmed_publication"] = [
            self._pubmed_publication(pubmed_id=pubmed_id, session=session)
            for pubmed_id in pubmed_ids
        ]
        return data

    @provider_boundary(provider='pubmed', operation='publication_retrieval')
    def _resolve_publication_identifier(self, kind, value, *, session=None):
        from ..sources.archive_publications import resolve_identifier, citation_identifier
        from ..sources.archive_support import ArchiveHTTP
        cache = getattr(self, '_identifier_cache', None)
        if cache is None:
            self._identifier_cache = cache = {}
        key = (kind, value.casefold() if kind == 'doi' else value)
        if key not in cache:
            try:
                if self.publication_identifier_resolver is not None:
                    resolved = retrieve_once(("citation", id(self.publication_identifier_resolver), kind, value),
                        lambda: self.publication_identifier_resolver(kind, value), session=session)
                else:
                    if getattr(self, '_identifier_http', None) is None:
                        self._identifier_http = ArchiveHTTP('ncbi_eutils', resource_profile=self.profile)
                    resolved = retrieve_once(("citation", id(self), kind, value),
                        lambda: resolve_identifier(kind, value, self._identifier_http), session=session)
                cache[key] = citation_identifier('pubmed', resolved).get('pubmed_id')
                if resolved and not cache[key]:
                    raise ValueError('invalid resolved PMID')
                self._publication_outcome(kind, value, 'complete' if cache[key] else 'not_found')
            except (requests.RequestException, ET.ParseError, ValueError, KeyError) as error:
                record(error, provider="pubmed")
                cache[key] = None
                issue = f'{kind} {value}: {type(error).__name__}'
                self.publication_issues.append(issue)
                self._publication_outcome(kind, value, 'failed', error, issue)
                _retained_warning(logger, '%s', issue)
        return cache[key]

    @provider_boundary(provider='sra', operation='run_inventory')
    def enrich_sra(self, data: dict, *, session=None) -> dict:
        from ..magetab.technology import series_identity
        study = series_identity(data)
        samples = self._as_list(data.get("sample"))
        from contextlib import nullcontext
        from ..sources.enrichment_batch import ExperimentBatch, enabled
        prepared = nullcontext(None)
        if enabled() and type(self.insdc_fetcher) is INSDCWebfetcher and self.insdc_fetcher.client is None:
            ids = [key for sample in samples if isinstance(sample,dict) for key in self._sample_accessions(sample)]
            if len(set(ids)) > 1:
                prepared = ExperimentBatch(self.insdc_fetcher, ids)
        with prepared as batch:
            self._enrich_samples(study, samples, batch, session)
        return data

    def _sample_accessions(self, sample):
        ids = []
        for relation in self._as_list(sample.get('relation')):
            if isinstance(relation,dict) and str(relation.get('type') or '').lower() == 'sra':
                ids.extend(self.insdc_fetcher.extract_sra_accessions(relation.get('target') or ''))
        return self._dedupe(ids)

    def _enrich_samples(self, study, samples, batch, session):
        from ..provider_issues import file_report_sample
        for index, sample in enumerate(samples):
            progress(index, len(samples), "samples")
            if not isinstance(sample, dict):
                continue

            accessions = self._sample_accessions(sample)
            if not accessions:
                continue

            sample["sra_accession"] = self._dedupe([*self._as_list(sample.get('sra_accession')), *accessions])
            runs = deepcopy(self._as_list(sample.get('sra_run')))
            fetched = []
            for accession in accessions:
                outcome = {'identifier_kind': 'accession', 'identifier': accession,
                           'entity_id': sample.get('iid') or str(index),
                           'location': f'/sample/{index}/sra_accession',
                           'message': None, 'correlation_id': None}
                try:
                    with file_report_sample(study, sample.get('iid')):
                        returned = retrieve_once(("runs", id(self.insdc_fetcher), accession),
                            lambda: batch.runs(accession,sample.get('iid')) if batch else
                                self.insdc_fetcher.fetch_sra_runs(accession=accession), session=session)
                    fetched.extend(returned)
                    outcome['returned_runs'] = sorted({row['run'] for row in returned if row.get('run')})
                    complete = all(all(run.get(k) for k in ('run', 'library_strategy', 'library_source',
                        'library_selection', 'library_layout', 'instrument_model', 'fastq_files')) for run in returned)
                    outcome['status'] = 'not_found' if not returned else 'complete' if complete else 'incomplete'
                except (requests.RequestException, ET.ParseError) as error:
                    record(error, provider="sra")
                    self._sra_failures = getattr(self, "_sra_failures", 0) + 1
                    cause = getattr(error, '_msc_provider_issue', None)
                    outcome.update(status='failed',
                        message=f'SRA refresh {accession} failed ({type(error).__name__}); retaining saved metadata',
                        correlation_id=cause.error.correlation_id if cause else None)
                    _retained_warning(logger, 'SRA refresh %s failed (%s); retaining saved metadata', accession, type(error).__name__)
                    continue
                finally:
                    if 'status' in outcome:
                        self._run_outcomes[index, accession] = outcome
            self._merge_saved_runs(runs, fetched)
            sample["sra_run"] = runs
            ena_accessions = self._dedupe(
                run.get("study")
                for run in runs
                if isinstance(run, dict)
            )
            if ena_accessions:
                sample["ena_accession"] = self._dedupe([*self._as_list(sample.get('ena_accession')), *ena_accessions])

        progress(len(samples), len(samples), "samples")

    @staticmethod
    def _merge_saved_runs(saved, fetched):
        """Complete sample-local records without selecting conflicting versions."""
        empty = (None, '', [], {})
        groups = {}
        for position, record in enumerate(fetched):
            groups.setdefault(record.get('run') or ('unidentified', position), []).append(record)
        for identity, incoming in groups.items():
            matches = [r for r in saved if r.get('run') and r['run'] == identity]
            owners = [*matches, *incoming]
            if len(matches) > 1 or any(len({r[k] for r in owners if r.get(k)}) > 1
                                      for k in ('experiment', 'sample', 'biosample', 'study')):
                logger.warning('SRA refresh has ambiguous or conflicting identity for %s; retaining saved record', identity)
                continue
            target = matches[0] if matches else deepcopy(incoming[0])
            for key in dict.fromkeys(k for record in incoming for k in record):
                values = [r[key] for r in incoming if r.get(key) not in empty]
                if key == 'fastq_files':
                    if not values:
                        target.setdefault(key, [])
                        continue
                    if target.get(key) in empty:
                        target[key] = []
                    files = target[key]
                    MINiMLEnricher._merge_saved_files(files, [f for group in values for f in group])
                elif target.get(key) in empty and values:
                    if all(v == values[0] for v in values):
                        target[key] = deepcopy(values[0])
                    else:
                        logger.warning('SRA refresh has conflicting %s values for %s; retaining saved field', key, identity)
            if not matches and target not in saved:
                saved.append(target)

    @staticmethod
    def _merge_saved_files(saved, fetched):
        """Use whole-response compatibility before completing a saved URI."""
        empty = (None, '', [], {})
        original = deepcopy(saved)

        def compatible(a, b):
            return all(a.get(k) in empty or v in empty or a[k] == v for k, v in b.items())

        for file in fetched:
            if file in saved:
                continue
            candidates = [i for i, old in enumerate(original) if file.get('uri') and old.get('uri') == file['uri'] and compatible(old, file)]
            if len(candidates) == 1:
                index = candidates[0]
                neighbors = [f for f in fetched if f.get('uri') == file['uri'] and compatible(original[index], f)]
                if all(compatible(a, b) for a in neighbors for b in neighbors):
                    for field, fact in file.items():
                        if saved[index].get(field) in empty:
                            saved[index][field] = deepcopy(fact)
                    continue
            # Ambiguous/conflicting versions keep complete independent facts;
            # filename similarity and response order never select an identity.
            saved.append(deepcopy(file))

    @provider_boundary(provider='pubmed', operation='publication_retrieval')
    def _pubmed_publication(self, pubmed_id: str, *, session=None) -> dict:
        from ..miniml.publication_identifiers import valid_pubmed_ids
        if not valid_pubmed_ids([pubmed_id]):
            return {'pubmed_id': ''}
        cache = getattr(self, '_publication_cache', None)
        if cache is not None and pubmed_id in cache: return dict(cache[pubmed_id])
        empty = False
        try:
            doi, authors, title, status, source_ref, accession = retrieve_once(("publication", id(self.pubmed_fetcher), pubmed_id),
                lambda: self.pubmed_fetcher.pubmed_summary(pubmed_id=pubmed_id), session=session)
            if not any((doi, authors, title, status)):
                empty = True
                raise ValueError('PubMed response contains no citation metadata')
            present = lambda value: value is not None and (not isinstance(value, str) or bool(value.strip()))
            references = (source_ref, accession)
            complete = all(present(v) for v in (doi, authors, title, status)) and (
                not any(v is not None for v in references) or all(present(v) for v in references))
            self._publication_outcome('pubmed_id', pubmed_id,
                'complete' if complete else 'incomplete')
        except (requests.RequestException, ET.ParseError, ValueError) as error:
            record(error, provider="pubmed")
            self._pubmed_failures = getattr(self, "_pubmed_failures", 0) + 1
            issue = f'PubMed {pubmed_id}: {type(error).__name__}'
            self.publication_issues.append(issue)
            self._publication_outcome('pubmed_id', pubmed_id, 'empty' if empty else 'failed', error, issue)
            _retained_warning(logger, '%s', issue)
            doi, authors, title, status, source_ref, accession = (None, None, None, None, None, None)

        result = {
            "pubmed_id": pubmed_id,
            "doi": doi,
            "author_list": authors,
            "title": title,
            "status": status,
            "status_term_source_ref": source_ref,
            "status_term_accession_number": accession,
        }
        if cache is not None: cache[pubmed_id] = result
        return result

    def _as_list(self, value):
        if value is None:
            return []
        if isinstance(value, list):
            return value
        return [value]

    def _dedupe(self, values) -> list:
        deduped = []
        for value in values:
            if value and value not in deduped:
                deduped.append(value)
        return deduped
