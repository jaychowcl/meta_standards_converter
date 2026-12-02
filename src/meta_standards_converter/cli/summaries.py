# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Bounded human presentation; structured evidence is never reduced here."""
from collections import OrderedDict
import hashlib
import json
import re


def _priority(diagnostic):
    severity = {'error': 0, 'warning': 1, 'info': 2, 'debug': 3}.get(diagnostic.get('severity'), 1)
    code = diagnostic.get('code')
    detail = 2 if code == 'source_partial' else 1 if code == 'source_fallback' else 0
    return severity, detail


class _Groups:
    def __init__(self, verbose=False, detailed=False):
        self.verbose = verbose
        self.detailed = detailed
        self.seen = set()
        self.groups = OrderedDict()
        self.counts = {}
        self.curation = OrderedDict()
        self.fields = OrderedDict()
        self.archive = {}
        self.verifications = {}
        self.explained_causes = set()

    def add(self, diagnostic):
        d = dict(diagnostic)
        if d.get('archive_verification'):
            self.verifications[d['location']] = d['archive_verification']
            if d['code'] == 'ena_mapping_verified' and not self.verbose:
                return
        if d.get('operation') == 'recorded_source_fallback' and not self.verbose:
            return
        files = d.get('archive_files')
        if files:
            if d.get('correlation_id'):
                self.explained_causes.add(d['correlation_id'])
            accession = files['arrayexpress_accession']
            previous = self.archive.get(accession, {})
            if previous.get('outcome') != 'recovered' or files['outcome'] == 'deposited':
                self.archive[accession] = files
            if not self.verbose:
                return
        if d.get('provider_issue') and d['code'] == 'source_partial':
            from ..diagnostics import CATALOGUE
            issue = d['provider_issue']
            explanation = CATALOGUE.get(issue['reason'], ('The requested metadata was unavailable.',))[0]
            operation = issue['operation'].replace('_', ' ')
            d['message'] = f"{d['provider']} could not finish {operation}. {explanation}"
            status = issue['error'].get('http_status')
            if status is not None:
                d['message'] += f' HTTP {status}.'
        if d.get('curation'):
            c = d['curation']
            key = (c['dataset_id'], c['field'], c['reason'])
            locations = self.curation.setdefault(key, OrderedDict())
            occurrence = (c.get('package_index', 0), c['entity_id'], d.get('location'))
            locations.setdefault(occurrence, d)
            return
        if d.get('field') and d.get('severity') == 'warning':
            key = (d.get('dataset_id'), d['code'], d['field'])
            occurrence = (d.get('package_index'), d.get('location'), d['message'])
            self.fields.setdefault(key, OrderedDict()).setdefault(occurrence, d)
            return
        # A shared cause may have several consequences. Uncorrelated diagnostics
        # are grouped only when all their affected context and text agree.
        key = d.get('correlation_id') or tuple(d.get(k) for k in (
            'code', 'provider', 'operation', 'stage', 'location', 'message'))
        if not d.get('correlation_id'):
            key = hashlib.sha256(json.dumps(key, ensure_ascii=True).encode()).digest()
        self.seen.add(key)
        if key not in self.groups:
            if not self.verbose and len(self.groups) >= 5:
                worst = max(self.groups, key=lambda k: min(_priority(v) for v in self.groups[k]))
                if _priority(d) >= min(_priority(v) for v in self.groups[worst]):
                    return
                del self.groups[worst]
                self.counts.pop(worst, None)
            self.groups[key] = []
        self.counts[key] = self.counts.get(key, 0) + 1
        group = self.groups[key]
        if not any((v.get('code'), v.get('message')) == (d.get('code'), d.get('message')) for v in group):
            group.append(d)
            group.sort(key=_priority)
            if not self.verbose:
                # Keep the actionable cause and the fallback consequence.
                fallback = next((v for v in group if v.get('code') == 'source_fallback'), None)
                group[:] = [group[0]] + ([fallback] if fallback is not None and fallback is not group[0] else [])

    def archive_lines(self):
        reasons = {'source_inaccessible': 'BioStudies denied access to the original files',
                   'source_not_found': 'BioStudies could not find the study',
                   'missing_idf': 'The study listing has no IDF',
                   'missing_sdrf': 'The study listing has no SDRF',
                   'ambiguous_idf': 'The study listing has several possible IDFs',
                   'ambiguous_sdrf': 'The study listing has several possible SDRFs',
                   'provider_response_invalid': 'BioStudies returned an unreadable response',
                   'study_identity_unresolved': 'MSC could not match the linked study to the deposited files'}
        for ae, files in self.archive.items():
            ena = files.get('ena_study')
            if files['outcome'] == 'deposited':
                yield f'  MSC used the deposited IDF and SDRF for {ae}.'
                continue
            reason = reasons.get(files.get('reason'), 'MSC could not retrieve the original files')
            if files.get('evidence_origin') == 'saved':
                yield f'  The saved package records why the originals were unavailable. {reason} for {ae}.'
            else:
                yield f'  {reason} for {ae}.'
            if files['outcome'] == 'unavailable':
                yield '  MSC could not recover the study from ENA.'
            elif files['outcome'] in {'linked_unavailable', 'recovered'}:
                if ena:
                    yield f'  MSC used metadata from ENA study {ena}.'
                yield '  The sample annotations and protocol descriptions from ArrayExpress may be incomplete.'
            elif files.get('reason') == 'provider_response_invalid':
                yield '  Try the archive again later, or use a local copy of the deposited files.'
            if verification := self.verifications.get(ae):
                rows = ' then '.join(f"{n} {'row' if n == 1 else 'rows'}" for n in verification['search_rows'])
                candidates, verified = verification['exact_candidates'], verification['verified_studies']
                yield (f"  ENA's alias search for {ae} returned {rows}. "
                       f"Of {candidates} exact {'candidate' if candidates == 1 else 'candidates'}, "
                       f"{verified} {'was' if verified == 1 else 'were'} publicly linked back to {ae}.")
                reasons = {'no_search_results': 'The archive returned no search results',
                           'alias_mismatch': 'The study alias differed', 'not_public': 'The record did not confirm public access',
                           'missing_backlink': 'The record had no link back to the ArrayExpress study',
                           'identity_mismatch': 'The record did not establish a unique matching study identity'}
                for reason in verification['reasons']:
                    yield '  ' + reasons[reason] + '.'
            stem = ae if re.fullmatch(r'E-[A-Z]+-[0-9]+', ae) else 'study'
            yield '  With the original files in the current folder, run'
            yield f'    msc-convert {stem}.idf.txt --in-type magetab --sdrf-source {stem}.sdrf.txt --out-type magetab --out recovered'

    def lines(self):
        for key, group in sorted(self.groups.items(), key=lambda item: _priority(item[1][0])):
            if not self.verbose and key in self.explained_causes:
                group = [d for d in group if d.get('provider') != 'biostudies' or d.get('severity') == 'error']
                if not group:
                    continue
            for d in group:
                context = ' '.join(str(d[k]) for k in ('provider', 'location') if d.get(k))
                if d.get('archive_files') and d.get('http_status'):
                    context += f" HTTP {d['http_status']}"
                yield f"  {d.get('stage') or 'conversion'} [{d.get('code')}]{' '+context if context else ''}: {d.get('message')}"
            action = next((d.get('action') for d in reversed(group) if d.get('action')), None)
            if action and not any(action in d.get('message', '') for d in group):
                yield f'    Action: {action}'
            if group[0].get('severity') == 'error' and group[0].get('correlation_id'):
                yield f"    Correlation: {group[0]['correlation_id']}"
            if self.counts[key] > 1 and self.verbose:
                yield f'    {self.counts[key]} occurrences (full evidence in log/report)'
        extra = len(self.seen) - len(self.groups)
        if extra:
            yield f'  {extra} additional diagnostic groups; use -v or a DEBUG log for details.'
        for (dataset, code, field), entries in self.fields.items():
            values = list(entries.values())
            shown = values if self.detailed else values[:3]
            examples = []
            multiple_packages = len({d.get('package_index') for d in values}) > 1
            for finding in shown:
                message = finding['message']
                location = finding.get('location')
                if location and location not in message:
                    message += f" ({location})"
                if multiple_packages:
                    message += f" (package {finding['package_index']})"
                examples.append(message)
            action = shown[0].get('action')
            line = f"  [{code}] {dataset or 'Study'} — {field} ({len(values)}): " + ' '.join(examples)
            yield line if not action else f"{line} {action}"
        for (dataset, field, reason), locations in self.curation.items():
            values = list(locations.values())
            first = values[0]
            types = {d['curation']['entity_type'] for d in values}
            kind = next(iter(types)) if len(types) == 1 else 'record'
            entities = {(d['curation'].get('package_index', 0), d['curation']['entity_id']) for d in values}
            count = len(entities)
            noun = {'study': 'studies'}.get(kind, kind + 's') if count != 1 else kind
            label = field.split('.', 1)[-1].replace('_', ' ')
            condition = {'missing': 'missing', 'reported_unknown': 'reported as unknown',
                         'lookup_no_match': 'not resolved by lookup',
                         'lookup_incomplete': 'incomplete in the lookup response',
                         'invalid_doi': 'needs review', 'ambiguous_experiment_type': 'needs review',
                         'conflicting_declarations': 'has conflicting declarations'}.get(reason, reason.replace('_', ' '))
            if reason == 'probable_duplicate':
                description = f"{len(values)} possible duplicate contact pair{'s' if len(values) != 1 else ''}"
            else:
                description = f'{label} {condition} in {count} {noun}'
            if not self.verbose:
                examples = list(dict.fromkeys(d['curation']['entity_id'] for d in values))[:3]
                evidence = []
                if reason in {'publication_conflict', 'publication_unrepresented', 'invalid_doi', 'probable_duplicate', 'supplied_evidence_requires_review'}:
                    evidence = list(dict.fromkeys(d['message'] for d in values))[:3]
                statuses = sorted({d['curation']['lookup_status'] for d in values if d['curation'].get('lookup_status')})
                if statuses:
                    evidence.append('Lookup: ' + ', '.join(s.replace('_', ' ') for s in statuses) + '.')
                action = {'probable_duplicate': 'Confirm that both records describe the same person before combining their contact details.'}.get(reason, first['action'])
                yield f"  [{first['code']}] {dataset}: {description} ({', '.join(examples)}). " + ' '.join([*evidence, action])
                continue
            yield f"  WARNING [{first['code']}] {dataset}: {description}."
            lookup_states = sorted({(d['curation'].get('lookup_provider') or '', d['curation']['lookup_status'])
                                    for d in values if d['curation'].get('lookup_status')})
            if lookup_states:
                yield '    Lookup: ' + '; '.join(f'{provider} {status}'.strip().replace('_', ' ')
                                                for provider, status in lookup_states) + '.'
            chosen = values if self.detailed else values[:3]
            if reason in {'publication_conflict', 'publication_unrepresented', 'invalid_doi', 'probable_duplicate', 'supplied_evidence_requires_review'}:
                for finding in chosen:
                    yield f"    {finding['message']}"
                    for group in finding['curation'].get('review', {}).get('contributor_groups', ()):
                        shown = group if self.detailed else group[:3]
                        more = f' (+{len(group) - len(shown)} in report)' if len(group) > len(shown) else ''
                        yield '      Contributor IDs: ' + ', '.join(shown) + more
            heading = 'Locations' if self.detailed else 'Examples'
            examples = [f"{d['curation']['entity_id']} (package {d['curation'].get('package_index', 0)} {d['location']})" for d in chosen]
            yield f'    {heading}: ' + '; '.join(examples)
            yield f"    Action: {first['action']}"
            if len(chosen) < len(values):
                yield '    Use -vv or --report-json for all affected locations.'
        if not self.verbose and any(len(group) > 3 for group in (*self.fields.values(), *self.curation.values())):
            yield '  Use --report-json to save all affected locations.'


def _item_lines(source, identity, status, artifacts):
    visible = {k: v for k, v in artifacts.items() if 'bundle_pointer' not in k}
    effect = ('partial output written' if status == 'partial' else
              'failure with retained artifacts' if status in {'failed', 'interrupted'} else 'output written') if visible else 'no output produced'
    label = f'{identity}: {source}' if identity and source and identity != source else source or identity or 'input'
    yield f'{label}: {status}; {effect}'
    for name, path in visible.items():
        yield f'  {name}: {path}'
