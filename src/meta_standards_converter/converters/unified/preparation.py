# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Prepare loaded groups once using existing enrichment and merge services."""
from meta_standards_converter.conversion_logging import measured
from copy import deepcopy
from dataclasses import replace
import hashlib
import json
import re
from meta_standards_converter.conversion_logging import emit, count, stage, labels

from meta_standards_converter.miniml import MINiMLCodec
from meta_standards_converter.miniml.codec import MINiMLCompatibilityError
from .contracts import Diagnostic, InputError


def provider_of(package, fallback=None):
    source = package.to_mapping().get("source", {})
    name = str(source.get("format", "")).lower()
    provider = {"geo miniml": "geo", "geo": "geo", "sra": "sra", "ena": "ena", "arrayexpress": "biostudies",
                "ae": "biostudies", "mage-tab": "biostudies", "magetab": "biostudies",
                "biostudies": "biostudies"}.get(name)
    # Secondary accessions alone do not identify the source repository.
    return provider or fallback


def study_ids(package):
    from meta_standards_converter.metadata.archive_enrichment import entity_ids
    return sorted(entity_ids(package.to_mapping().get("series", {})))


class MetadataPreparation:
    def __init__(self, context):
        self.context = context
        self.cache = {}
        from .families import StudyFamilies
        self.families = StudyFamilies(context)

    @measured("preparation")
    def prepare(self, loaded):
        if loaded.metadata is None:
            return loaded
        providers = {provider_of(p, loaded.provider) for g in loaded.metadata.groups for p in g.packages}
        if len(providers) == 1:
            loaded.provider = providers.pop()
        from meta_standards_converter.metadata.retrieval_budget import _active, _budget_stage, _coverage, _coverage_issues
        from ...miniml.native_selection import SCOPE, select_input
        from ...miniml.selection import SAMPLE_SELECTION_EXTENSION_KEY
        requested = self.context.input_options.get('selected_ids')
        scoped = bool(requested) or any(SCOPE in p.extensions or SAMPLE_SELECTION_EXTENSION_KEY in p.extensions
                                        for g in loaded.metadata.groups for p in g.packages)
        if not scoped:
            with _budget_stage('study_expansion'):
                loaded = self.families.expand(loaded)
        from meta_standards_converter.metadata.geo_publications import _series_accessions
        self.available = {}
        for group in loaded.metadata.groups:
            for package in group.packages:
                if provider_of(package, loaded.provider) == "geo":
                    data = package.to_mapping()
                    self.available.update({key: data for key in _series_accessions(data.get("series", {}))})
        available_key = hashlib.sha256(json.dumps({k: v["series"] for k, v in self.available.items()}, sort_keys=True).encode()).hexdigest()
        original_requests = {d.location: d for d in loaded.diagnostics if d.provider == 'biostudies'}
        groups = []
        for group in loaded.metadata.groups:
            packages = []
            for package_index, package in enumerate(group.packages):
                if scoped:
                    try:
                        package = select_input(package, requested)
                    except ValueError as exc:
                        raise InputError('invalid_selection', str(exc)) from exc
                provider = provider_of(package, loaded.provider)
                key = (hashlib.sha256(json.dumps(package.to_mapping(), sort_keys=True).encode()).hexdigest(),
                       provider, self.context.preparation_policy, available_key)
                if key not in self.cache:
                    prepared_result = self._package(package, provider)
                    if not (_active.get() and _active.get().exhausted): self.cache[key] = prepared_result
                else:
                    count("preparation_cache_hits")
                    emit("preparation_cache_hit", level="DEBUG", provider=provider)
                    prepared_result = self.cache[key]
                prepared, records, diagnostics = prepared_result
                fallback_records, fallback_diagnostics = self._fallback_history(package, original_requests)
                if scoped and SCOPE in package.extensions and prepared is not package:
                    from ...miniml.native_selection import enforce_scope
                    prepared = enforce_scope(prepared, package.to_mapping()['extensions'][SCOPE])
                prepared = _coverage(prepared, _active.get())
                packages.append(prepared)
                loaded.preparation.extend(dict(record, package_index=package_index, dataset_id=group.dataset_id)
                                          for record in deepcopy([*fallback_records, *records]))
                loaded.diagnostics.extend(replace(d, dataset_id=group.dataset_id) for d in [*fallback_diagnostics, *diagnostics])
                loaded.diagnostics.extend(Diagnostic('source_partial', issue, 'preparation', 'warning', dataset_id=group.dataset_id) for issue in _coverage_issues(prepared))
            groups.append(replace(group, packages=tuple(packages)))
        loaded.metadata = replace(loaded.metadata, groups=tuple(groups))
        loaded.enrichment_applied = True
        return loaded

    @staticmethod
    def _fallback_history(package, original_requests):
        """Describe this item's actual load separately from portable archive history."""
        records, diagnostics = [], []
        from meta_standards_converter.metadata.source_fallback import recorded
        from meta_standards_converter.sources.errors import MetadataSourceError
        for evidence in recorded(package):
            recovery = dict(evidence, operation='source_fallback', status='partial', provider='ena')
            # Older packages stored the status of the original request on the fallback record.
            legacy_status = recovery.pop('http_status', None)
            original_status = recovery.get('original_http_status', legacy_status)
            if type(original_status) is int and 100 <= original_status < 600:
                recovery.update(original_provider='biostudies', original_http_status=original_status)
            else:
                original_status = None
            records.append(recovery)
            requested, study = evidence.get('requested_accession'), evidence.get('study')
            if not isinstance(requested, str):
                requested = None
            original = original_requests.get(requested)
            reason = str(evidence.get('reason') or 'source_unavailable')
            if original_status is not None and original is None and requested:
                diagnostics.append(Diagnostic(reason if reason in MetadataSourceError.FALLBACK_CODES else 'source_partial',
                    f'The saved record reports that BioStudies could not supply the originals for {requested} (HTTP {original_status}).',
                    'load', 'warning', provider='biostudies', operation='recorded_source_fallback',
                    location=requested, http_status=original_status))
            files = None
            message = 'The saved study records a partial ENA recovery. Check the original ArrayExpress IDF and SDRF.'
            if isinstance(requested, str) and isinstance(study, str) and requested and study:
                files = {'arrayexpress_accession': requested, 'ena_study': study, 'outcome': 'recovered',
                         'reason': reason}
                message = f'{requested}: loaded verified ENA study {study}. The original ArrayExpress IDF and SDRF were unavailable.'
                if original is None:
                    files['evidence_origin'] = 'saved'
                    message = f'The saved package for {requested} records recovery from ENA study {study}.'
            diagnostics.append(Diagnostic('source_fallback', message,
                'load', 'warning', provider='ena', operation='source_fallback', location=requested,
                archive_files=files, correlation_id=original.correlation_id if original else None))
            emit("preparation_outcome", level="DEBUG", **recovery)
            count("preparation_partial")
        return records, diagnostics

    def _package(self, package, provider):
        context = self.context
        policy = context.preparation_policy
        records, diagnostics = [], []
        from meta_standards_converter.provider_issues import snapshot
        ids = study_ids(package)
        identity = package.to_mapping().get("series", {}).get("iid") or (ids[0] if ids else "input")

        def run(name, applicable, fn):
            nonlocal package
            record = {"operation": name, "dataset": identity, "provider": provider,
                      "status": "skipped", "reason": "not_applicable"}
            records.append(record)
            if not policy.allows(name):
                record["reason"] = "disabled"
                diagnostics.append(Diagnostic("enrichment_skipped", f"{identity}: {name} disabled", "preparation", "info"))
                return
            try:
                if not (applicable() if callable(applicable) else applicable):
                    diagnostics.append(Diagnostic("enrichment_skipped", f"{identity}: {name} not applicable", "preparation", "info"))
                    return
                record.update(status="attempted", reason=None)
                from meta_standards_converter.metadata.retrieval_budget import _active, _budget_stage
                budget = _active.get()
                if budget and budget.exhausted:
                    record.update(status='skipped', reason='metadata_budget_exhausted')
                    diagnostics.append(Diagnostic('source_partial', f'{identity}: {name} unfinished: metadata budget exhausted', 'preparation', 'warning'))
                    return
                # A collaborator gets an isolated, valid candidate. Commit only
                # after it passes the same policy used by strict consumers.
                with _budget_stage(name):
                    candidate, issues = fn(MINiMLCodec().decode(package, strict=True).package)
                package = MINiMLCodec().decode(candidate, strict=True).package
                incomplete = any(not isinstance(issue, Diagnostic) or issue.severity in {'warning', 'error'} for issue in issues)
                record["status"] = "partial" if incomplete else "completed"
                causes = [issue for issue, recovered in snapshot().values() if not recovered and issue.operation == name]
                cause = causes[0] if len(causes) == 1 else None
                if cause and issues:
                    record["correlation_id"] = cause.error.correlation_id
                diagnostics.extend(issue if isinstance(issue, Diagnostic) else Diagnostic("source_partial", f"{identity}: {name}: {issue}", "preparation", "warning",
                    provider=cause.error.provider if cause else None, operation=name,
                    correlation_id=cause.error.correlation_id if cause else None) for issue in issues)
                diagnostics.append(Diagnostic("enrichment_completed", f"{identity}: {name} {record['status']}", "preparation", "info"))
            except MINiMLCompatibilityError as exc:
                record.update(status="failed", reason="invalid_candidate")
                diagnostics.extend(Diagnostic(
                    "source_partial", f"{identity}: {name}: {d.code} at {d.path}: {d.message}; candidate rejected",
                    "preparation", "warning") for d in exc.diagnostics)
            except Exception as exc:
                record["status"] = "failed"
                from meta_standards_converter.metadata.retrieval_budget import _BudgetExhausted
                if isinstance(exc, _BudgetExhausted):
                    record.update(status='partial', reason='metadata_budget_exhausted')
                    message = f'{identity}: {name}: {exc}; valid candidate retained'
                from meta_standards_converter.diagnostics import diagnose
                from dataclasses import replace
                cause = diagnose(exc, stage='preparation', location=identity, severity='warning')
                record['correlation_id'] = cause.correlation_id
                if not isinstance(exc, _BudgetExhausted):
                    message = f"{identity}: {name.replace('_', ' ')} could not finish. {cause.message} The available metadata was retained."
                diagnostics.append(replace(cause, code='source_partial', message=message, operation=name))

        from meta_standards_converter.metadata.reconciliation import inspect_recorded_conflicts
        def has_recorded_evidence():
            kinds = {'MINiML', 'source_conflict'} if policy.enrichment == 'curators' else {'source_conflict'}
            return any(r.get('kind') in kinds for r in package.to_mapping().get('extensions', {}).get('insdc', {}).get('records', []))
        if policy.enrichment == "off" and has_recorded_evidence():
            # Reporting supplied disagreements is not supplementary reconciliation.
            _, issues = inspect_recorded_conflicts(package, "off")
            records.append({"operation": "recorded_evidence", "dataset": identity,
                            "provider": provider, "status": "partial", "reason": None})
            diagnostics.extend(Diagnostic("source_partial", issue, "preparation", "warning") for issue in issues)
        elif has_recorded_evidence():
            run("recorded_evidence", True,
                lambda p: inspect_recorded_conflicts(p, policy.enrichment))
        read_id = next((v for v in ids if re.fullmatch(r"[SED]RP\d+", v)), None)
        archive_id = read_id or next((v for v in ids if re.fullmatch(r"PRJ(?:NA|EB|DB|DA)\d+", v)), None)
        run("peer_provider", provider in {"sra", "ena"} and read_id is not None,
            lambda p: self._peer(p, provider, read_id))
        from meta_standards_converter.metadata.archive_enrichment import linked_accessions
        from .families import recorded_neighbors
        links = set()
        def linked_applicable():
            nonlocal links
            if not (provider in {"geo", "biostudies"} or (provider in {"sra", "ena"} and archive_id is not None)):
                return False
            links = set(linked_accessions(package)) - set(recorded_neighbors(package, provider))
            # Same-provider experiments are distinct studies, not peer evidence.
            if provider == "geo":
                links = {a for a in links if a.startswith("E-")}
            elif provider == "biostudies":
                links = {a for a in links if a.startswith("GSE")}
            return bool(links)
        run("linked_metadata", linked_applicable, lambda p: self._linked(p, provider, links))
        run("parent_publications", provider == "geo", self._parent_publications)
        run("standard", True, lambda p: self._standard(p, provider, records, identity))
        if provider == 'geo' and policy.allows('geo_array_files'):
            from meta_standards_converter.metadata.geo_array_files import candidates, verify_files
            files = list(candidates(package))
            if files:
                from meta_standards_converter.helpers.request_helper import RateLimitedRequester, RequestSettings
                requester = context.service('geo_file_requester', lambda: RateLimitedRequester(
                    service='geo_ftp', settings=RequestSettings.from_resource_profile(context.profile, max_retries=0)))
                run('geo_array_files', True, lambda p: verify_files(
                    p, files, requester, context.session, context.profile.read_timeout_seconds))
        from meta_standards_converter.metadata.workflows import prepare_workflows
        from meta_standards_converter.metadata.integrity import assess_integrity, qualifier_ownership
        prepared = prepare_workflows(package, platform_handler=context.output_options.get("platform_handler"))
        if package.series.assay_paths:
            diagnostics.extend(qualifier_ownership(package, prepared))
        package = prepared
        diagnostics.extend(assess_integrity(package))
        from meta_standards_converter.metadata.source_text import _text_issues
        diagnostics.extend(Diagnostic("source_partial", issue, "preparation", "warning") for issue in _text_issues(package))
        current_issues = snapshot()
        from meta_standards_converter.provider_issues import recovery_for_operation
        for record in records:
            if record["status"] in {"partial", "incomplete", "failed", "empty", "not_found"}:
                entry = current_issues.get(record.get("correlation_id"))
                record["recovery"] = recovery_for_operation(entry[0] if entry and not entry[1] else None)
            count("preparation_" + record["status"])
            emit("preparation_outcome", level="DEBUG", **record)
        return package, records, diagnostics

    def _parent_publications(self, package):
        from meta_standards_converter.metadata.geo_publications import GEOParentPublications
        service = GEOParentPublications(self.context.geo_source(), self.context.session, self.available)
        result, issues = service.inherit(packages=[package], remove_empty=self.context.input_options.get("remove_empty", True))
        return result[0], issues

    def _peer(self, package, provider, accession):
        from meta_standards_converter.sources.metadata import NativeMetadataSource
        from meta_standards_converter.metadata.archive_enrichment import merge_archive_metadata
        peer = "ena" if provider == "sra" else "sra"
        source = self.context.service(peer + "_source", lambda: NativeMetadataSource(peer, resource_profile=self.context.profile))
        scope = package.extensions.get('msc_native_scope')
        options = {'selected_ids': tuple(scope['requested_ids'])} if scope else {}
        result = self.context.session.load(source, accession, **options,
            publications=self.context.preparation_policy.allows("publications"),
            evidence_dir=self.context.input_options.get("evidence_dir"))
        issues = [issue for outcome in result.studies for issue in outcome.issues]
        if not result.packages:
            issues.append("No peer metadata returned")
        for extra in result.packages:
            if extra == package:
                continue
            package, found = merge_archive_metadata(package, extra, prefer=False,
                mode=self.context.preparation_policy.enrichment)
            issues.extend(found)
        return package, issues

    def _linked(self, package, provider, links):
        from meta_standards_converter.metadata.archive_enrichment import LinkedArchiveEnricher
        service = self.context.service("linked_enricher", lambda: LinkedArchiveEnricher(
            resource_profile=self.context.profile, geo_source=self.context.geo_source(),
            ae_source=self.context.ae_source()))
        package, issues = service.enrich_selected(package, accessions=links, session=self.context.session,
            mode=self.context.preparation_policy.enrichment)
        # Record the partial disposition even for injected or cached source failures
        # that have no separate HTTP retrieval event.
        partial = [replace(issue, code='source_partial', message=f'Linked metadata unavailable for {issue.location}.')
                   for issue in issues if isinstance(issue, Diagnostic) and issue.operation == 'linked_metadata'
                   and issue.severity in {'warning', 'error'} and issue.code != 'source_partial']
        return package, [*issues, *partial]

    def _standard(self, package, provider, records, identity):
        from meta_standards_converter.metadata.enrichment import MINiMLEnricher
        service = self.context.service("enricher", lambda: MINiMLEnricher(resource_profile=self.context.profile))
        runs = self.context.preparation_policy.enrichment == "standard" and provider not in {"sra", "ena"}
        if not runs:
            records.append(dict(operation='run_metadata', dataset=identity, provider='sra', status='skipped',
                                reason='disabled' if self.context.preparation_policy.enrichment != 'standard' else 'not_applicable'))
        result = service.enrich_selected(package, publications=True, run_metadata=runs, session=self.context.session)
        issues = list(getattr(service, "publication_issues", ()))
        outcomes = getattr(service, 'publication_outcomes', ())
        if isinstance(outcomes, (list, tuple)) and outcomes:
            from meta_standards_converter.metadata.collection_evidence import citation_missing
            citations = ([pub.to_mapping() for pub in result.series.pubmed_publications]
                         if hasattr(result, 'series') else result.get('series', {}).get('pubmed_publication') or [])
            for outcome in outcomes:
                facts = dict(outcome, operation='publication_lookup', dataset=identity, provider='pubmed')
                if outcome['identifier_kind'] == 'pubmed_id':
                    owners = [(i, c) for i, c in enumerate(citations)
                              if str(c.get('pubmed_id')) == str(outcome['identifier'])]
                    facts['owner_paths'] = [f'/series/pubmed_publication/{i}' for i, _ in owners]
                    facts['missing_fields'] = sorted({k for _, c in owners or [(None, {})] for k in citation_missing(c)})
                records.append(facts)
                if outcome['status'] in {'failed', 'empty'}:
                    message = outcome['message']
                    issues = [issue for issue in issues if issue != message]
                    issues.append(Diagnostic('source_partial', message, 'preparation', 'warning',
                        provider='pubmed', operation='publication_retrieval',
                        location=f"{outcome['identifier_kind']}:{outcome['identifier']}",
                        correlation_id=outcome['correlation_id']))
        run_outcomes = getattr(service, 'run_outcomes', ())
        if isinstance(run_outcomes, (list, tuple)):
            for outcome in run_outcomes:
                records.append(dict(outcome, operation='run_lookup', dataset=identity, provider='sra'))
                if outcome['status'] == 'failed':
                    issues.append(Diagnostic('source_partial', outcome['message'], 'preparation', 'warning',
                        provider='sra', operation='run_inventory', location=outcome['identifier'],
                        correlation_id=outcome['correlation_id']))
        if getattr(service, "_sra_failures", 0) and not (isinstance(run_outcomes, (list, tuple)) and run_outcomes):
            issues.append("Run evidence retrieval was incomplete")
        return result, issues
