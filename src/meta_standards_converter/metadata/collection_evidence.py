# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Assess collected source evidence independently of conversion and schema success.

The dataset identity owns preparation rows. A package index is local to a producer
group and cannot identify an owner in a merged GEO family.
"""
from collections import defaultdict
import re

VERSION = 1
CITATION_FIELDS = ('doi', 'author_list', 'title', 'status')
STATUS_TERMS = ('status_term_source_ref', 'status_term_accession_number')
RUN_FIELDS = ('run', 'library_strategy', 'library_source', 'library_selection',
              'library_layout', 'instrument_model', 'fastq_files')
IDENTITIES = ('run', 'experiment', 'sample', 'study', 'submission')
OPEN = {'failed', 'empty', 'not_found', 'incomplete', 'partial', 'attempted', 'pending'}


def present(value):
    return bool(value.strip()) if isinstance(value, str) else bool(value)


def citation_missing(citation):
    fields = CITATION_FIELDS
    if any(citation.get(k) is not None for k in STATUS_TERMS):
        fields += STATUS_TERMS
    return [k for k in fields if not present(citation.get(k))]


def permitted_absence(row, field):
    """Only an exact, source-addressed statement of inapplicability settles a field."""
    proof = (row.get('inapplicable_fields') or {}).get(field, {})
    return (proof.get('disposition') == 'not_applicable' and proof.get('identifier') == row.get('identifier')
            and proof.get('dataset') == row.get('dataset') and proof.get('sample') == row.get('entity_id')
            and proof.get('provider') == ('pubmed' if row.get('operation') == 'publication_lookup' else 'ena')
            and bool(proof.get('source_path')) and bool(proof.get('statement'))
            and bool(re.fullmatch(r'[a-f0-9]{64}', str(proof.get('source_sha256', '')))))


def assess(packages, outcome, *, provider_pending=False):
    rows = outcome.get('preparation') or []
    by_study = defaultdict(list)
    gaps = []
    seen_studies = set()
    covered = set()

    def gap(op, dataset='', identifier='', sample='', missing=(), reason='missing', recoverable=False, **extra):
        gaps.append(dict(operation=op, dataset=dataset, sample=sample, identifier=identifier,
                         missing=sorted(missing), reason=reason, repairable=recoverable, **extra))

    for i, row in enumerate(rows):
        by_study[row.get('dataset')].append((i, row))
    if outcome.get('execution') != 'succeeded' or outcome.get('validation') != 'valid':
        gap('conversion', reason='execution_or_validation')
    if 'preparation' not in outcome:
        gap('preparation', reason='missing_operation_receipts')
    for package in packages:
        series = package.get('series') or {}
        dataset = str(series.get('iid') or '')
        if not dataset or dataset in seen_studies:
            gap('ownership', dataset, reason='missing_or_ambiguous_series')
        seen_studies.add(dataset)
        operations = by_study[dataset]
        citations = defaultdict(list)
        for citation in series.get('pubmed_publication') or ():
            if isinstance(citation, dict):
                citations[str(citation.get('pubmed_id') or '')].append(citation)
        expected = {str(p) for p in series.get('pubmed_id') or () if p} | (citations.keys() - {''})
        pmids = defaultdict(list)
        sample_rows = defaultdict(list)
        for i, row in operations:
            if row.get('operation') == 'publication_lookup' and row.get('identifier_kind') == 'pubmed_id':
                pmids[str(row['identifier'])].append((i, row))
            elif row.get('operation') == 'run_lookup':
                sample_rows[str(row.get('entity_id') or '')].append((i, row))
        for pmid in sorted(expected | pmids.keys()):
            records = pmids.get(pmid, [])
            covered.update(i for i, _ in records)
            saved = citations.get(pmid) or [{}]
            missing = {k for c in saved for k in citation_missing(c)}
            if records:
                missing = {k for k in missing if not all(permitted_absence(row, k) for _, row in records)}
            if missing or (not records and not citations.get(pmid)):
                gap('publication_lookup', dataset, pmid, missing=missing, reason='citation_fields',
                    recoverable=bool(re.fullmatch(r'[1-9]\d*', pmid) and pmid in expected), kind='pubmed_id')
            elif any(row.get('status') in {'failed','empty'} for _, row in records):
                gap('publication_lookup', dataset, pmid, reason='unsettled_receipt',
                    recoverable=True, kind='pubmed_id')
        for citation in citations.get('', ()):
            kind = next((k for k in ('pmcid','doi') if citation.get(k)), None)
            if kind:
                gap('publication_lookup', dataset, str(citation[kind]), reason='unresolved_identifier', kind=kind)
        for sample in package.get('sample') or ():
            owner = str(sample.get('iid') or '')
            refs = {str(ref) for ref in sample.get('sra_accession') or () if re.fullmatch(r'[SED]R[RXSP]\d+', str(ref))}
            for relation in sample.get('relation') or ():
                if str(relation.get('type','')).lower() == 'sra':
                    refs.update(re.findall(r'\b[SED]R[RXSP]\d+', str(relation.get('target') or '').upper()))
            recorded = defaultdict(list)
            for i, row in sample_rows.get(owner, ()):
                recorded[str(row['identifier'])].append((i, row))
            attributed = refs | recorded.keys()
            declared_runs = {run for rows in recorded.values() for _, row in rows for run in row.get('returned_runs') or ()}
            direct = {r['run'] for r in sample.get('sra_run') or () if isinstance(r,dict) and r.get('run')
                      and r['run'] not in declared_runs and not attributed.intersection(r.get(k) for k in IDENTITIES)}
            for identifier in sorted(attributed | direct):
                receipts = recorded.get(identifier, [])
                covered.update(i for i, _ in receipts)
                declared = {run for _, row in receipts for run in row.get('returned_runs') or ()}
                runs = [r for r in sample.get('sra_run') or () if isinstance(r, dict)
                        and (r.get('run') in declared or identifier in (r.get(k) for k in IDENTITIES))]
                actual = {r.get('run') for r in runs if r.get('run')}
                missing = {k for r in runs for k in RUN_FIELDS if not present(r.get(k))}
                if any(not any(isinstance(f,dict) and present(f.get('uri') or f.get('filename'))
                               for f in r.get('fastq_files') or ()) for r in runs):
                    missing.add('fastq_files')
                owner_field = {'R':'run','X':'experiment','S':'sample','P':'study'}.get(identifier[2:3])
                if owner_field and any(r.get(owner_field) and r[owner_field] != identifier for r in runs):
                    gap('ownership',dataset,identifier,owner,reason='conflicting_run_owner')
                if not runs or declared - actual:
                    missing.add('run')
                if receipts:
                    missing = {k for k in missing if not all(permitted_absence(row,k) for _,row in receipts)}
                if missing:
                    gap('run_lookup', dataset, identifier, owner, missing, 'run_inventory',
                        bool(owner and re.fullmatch(r'[SED]R[AXPSR]\d+', identifier)
                             and (identifier in refs or identifier in direct or identifier in (sample.get('sra_accession') or ()))),
                        kind='accession', runs=sorted(declared | actual))
    if not seen_studies:
        gap('conversion', reason='no_study_package')
    for i, row in enumerate(rows):
        if i in covered:
            continue
        op = row.get('operation', 'preparation')
        if row.get('status') in OPEN or row.get('reason') == 'metadata_budget_exhausted':
            # A lookup belonging to a child entity cannot be attributed to a
            # different series or sample just because the provider ID is equal.
            gap(op, str(row.get('dataset') or ''), str(row.get('identifier') or row.get('target') or ''),
                str(row.get('entity_id') or ''), reason=str(row.get('reason') or row.get('status')))
    if outcome.get('completeness') != 'complete' and not gaps:
        gap('conversion', reason='partial_source')
    if provider_pending:
        gap('provider_recovery', reason='pending_provider_work', recoverable=True)
    if any(not g['repairable'] for g in gaps):
        state = 'unresolved'
    else:
        state = 'repairable' if gaps else 'complete'
    return {'version': VERSION, 'state': state, 'gaps': gaps}
