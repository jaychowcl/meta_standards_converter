# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Study-family traversal follows typed provider relationships, never citations."""
from meta_standards_converter.conversion_logging import measured
from collections import deque
from collections.abc import Mapping
from dataclasses import replace
import re
from meta_standards_converter.conversion_logging import count, emit, progress
from urllib.parse import parse_qs, urlsplit

from .contracts import Diagnostic, InputSpec

PROJECT = re.compile(r'PRJ(?:NA|EB|DB|DA)\d+')


def nodes(tree):
    if isinstance(tree, dict):
        yield tree
        for child in tree.get('children', []):
            yield from nodes(child)


def project_records(package, provider):
    from .preparation import study_ids
    own = set(study_ids(package))
    for record in package.to_mapping().get('extensions', {}).get('insdc', {}).get('records', []):
        if not isinstance(record, Mapping) or str(record.get('kind', '')).casefold() not in {'', 'project'}:
            continue
        if record.get('provider', '').lower() != provider:
            continue
        root = record.get('metadata', {})
        if not isinstance(root, Mapping):
            continue
        if root.get('tag') == 'PROJECT' and root.get('attributes', {}).get('accession') in own:
            yield root
        elif root.get('tag') == 'Project':
            ids = [n.get('attributes', {}) for n in nodes(root) if n.get('tag') == 'ArchiveID']
            if any(i.get('accession') in own for i in ids):
                yield root


def recorded_neighbors(package, provider):
    found = set()
    if provider == 'geo':
        for relation in package.to_mapping().get('series', {}).get('relation', []):
            if str(relation.get('type', '')).casefold() not in {'superseries', 'subseries', 'superseries of', 'subseries of'}:
                continue
            target = relation.get('target', '')
            candidates = [target]
            if isinstance(target, str) and target.startswith(('http://', 'https://')):
                url = urlsplit(target)
                if url.hostname in {'www.ncbi.nlm.nih.gov', 'ncbi.nlm.nih.gov'}:
                    candidates = parse_qs(url.query).get('acc', [])
            found.update(a.upper() for a in candidates if isinstance(a, str) and re.fullmatch(r'GSE\d+', a, re.I))
    if provider == 'ena':
        for root in project_records(package, provider):
            for node in nodes(root):
                if node.get('tag') in {'CHILD_PROJECT', 'PARENT_PROJECT'}:
                    accession = node.get('attributes', {}).get('accession', '')
                    if PROJECT.fullmatch(accession):
                        found.add(accession)
    return sorted(found)


class StudyFamilies:
    def __init__(self, context):
        self.context = context
        self.cache = {}
        self.projects = {}

    def _neighbors(self, package, provider):
        """ENA retains explicit XML edges; NCBI exposes typed, verified ELink edges."""
        found = set(recorded_neighbors(package, provider))
        if provider != 'sra':
            return sorted(found), []
        from meta_standards_converter.sources.metadata import NativeMetadataSource
        from meta_standards_converter.sources.archive_support import Resolution
        issues = []
        for root in project_records(package, provider):
            for node in nodes(root):
                if node.get('tag') != 'ArchiveID':
                    continue
                attrs = node.get('attributes', {})
                uid, accession = attrs.get('id'), attrs.get('accession', '')
                if not uid or not uid.isdigit() or not PROJECT.fullmatch(accession):
                    continue
                if accession not in self.projects:
                    result, linked = Resolution(), set()
                    try:
                        source = self.context.service('sra_source', lambda: NativeMetadataSource('sra', resource_profile=self.context.profile)).source
                        for direction in ('u2d', 'd2u'):
                            name = 'bioproject_bioproject_' + direction
                            ids = source.publication_links('bioproject', 'bioproject', [uid], name)[uid]
                            for target in ids:
                                doc = source.project_xml(target, result)
                                if doc is not None:
                                    linked.update(n.get('accession') for n in doc.findall('.//ProjectID/ArchiveID') if PROJECT.fullmatch(n.get('accession', '')))
                    except Exception as exc:
                        result.issues.append(f'{accession}: project hierarchy unavailable ({type(exc).__name__})')
                    self.projects[accession] = sorted(linked), result.issues
                children, warnings = self.projects[accession]
                found.update(children)
                issues.extend(warnings)
        return sorted(found), issues

    @measured("expansion")
    def expand(self, loaded):
        from .preparation import provider_of, study_ids
        context = self.context
        if not context.preparation_policy.expand_studies:
            loaded.preparation.append({'operation': 'study_expansion', 'status': 'skipped', 'reason': 'disabled'})
            emit("expansion_skipped", level="DEBUG", status="skipped", reason="disabled")
            return loaded
        from meta_standards_converter.metadata.retrieval_budget import _active
        if _active.get() and _active.get().exhausted:
            loaded.preparation.append({'operation': 'study_expansion', 'status': 'partial', 'reason': 'metadata_budget_exhausted'})
            loaded.diagnostics.append(Diagnostic('source_partial', 'study_expansion unfinished: metadata budget exhausted', 'expansion', 'warning'))
            return loaded
        queue = deque(loaded.metadata.groups)
        groups = list(loaded.metadata.groups)
        seen = {(provider_of(p, loaded.provider), a) for g in groups for p in g.packages for a in study_ids(p)}
        known_groups = {g.dataset_id for g in groups}
        processed = 0
        progress(0, unit="studies", discovered=len(groups))
        while queue:
            group = queue.popleft()
            for package in group.packages:
                provider = provider_of(package, loaded.provider)
                neighbors, issues = self._neighbors(package, provider)
                loaded.diagnostics.extend(Diagnostic('source_partial', issue, 'expansion', 'warning') for issue in issues)
                for accession in neighbors:
                    identity = (provider, accession)
                    if identity in seen:
                        count("expansion_already_seen")
                        continue
                    count("expansion_discovered")
                    emit("study_discovered", provider=provider, dataset_id=accession)
                    seen.add(identity)
                    record = {'operation': 'study_expansion', 'dataset': group.dataset_id,
                              'provider': provider, 'target': accession, 'status': 'attempted'}
                    loaded.preparation.append(record)
                    key = (*identity, context.preparation_policy, repr(context.input_options))
                    try:
                        if key not in self.cache:
                            # Same provider throughout a family, including curators/off.
                            handler = context.converter.handlers[provider + '_accession']
                            candidate = handler.load(InputSpec(accession), context)
                            if provider == "geo" and not any(accession in study_ids(p) for g in candidate.metadata.groups for p in g.packages):
                                raise ValueError('Retrieved family member does not match the requested identity')
                            from .validation import validate_metadata
                            validate_metadata(candidate.metadata)
                            self.cache[key] = candidate
                        else:
                            count("expansion_cache_hits")
                        candidate = self.cache[key]
                        if isinstance(candidate, Exception):
                            raise candidate
                        for new in candidate.metadata.groups:
                            if new.dataset_id not in known_groups:
                                count("studies_added")
                                groups.append(new)
                                queue.append(new)
                                known_groups.add(new.dataset_id)
                            seen.update((provider, a) for p in new.packages for a in study_ids(p))
                        loaded.diagnostics.extend(candidate.diagnostics)
                        record['status'] = 'partial' if any(d.code in {'source_partial', 'source_failed'} for d in candidate.diagnostics) else 'completed'
                    except Exception as exc:
                        self.cache.setdefault(key, exc)
                        count('expansion_failed')
                        from meta_standards_converter.provider_issues import recovery_for_operation
                        record['status'] = 'failed'
                        record['recovery'] = recovery_for_operation(getattr(exc, '_msc_provider_issue', None))
                        from ...diagnostics import diagnose
                        cause = diagnose(exc, stage='expansion', provider=provider, location=accession, severity='warning')
                        loaded.diagnostics.append(replace(cause, code='source_partial', dataset_id=group.dataset_id,
                            message=f'{accession}: MSC could not include this related study. {cause.message}'))
            processed += 1
            progress(processed, unit="studies", discovered=len(groups))
        progress(processed, processed, "studies")
        loaded.metadata = replace(loaded.metadata, groups=tuple(groups))
        return loaded
