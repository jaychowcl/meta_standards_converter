# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Replay individually attributable preparation failures against the saved study package."""
from copy import deepcopy
import re

from meta_standards_converter.metadata.enrichment import MINiMLEnricher
from meta_standards_converter.miniml import MINiMLCodec
from .families import recorded_neighbors
from .requests import PreparationPolicy, RuntimeOptions

RUN_FIELDS = ('run', 'library_strategy', 'library_source', 'library_selection', 'library_layout',
              'instrument_model', 'fastq_files')


def _study(packages, accession):
    matches = [p for p in packages if (p.get('series') or {}).get('iid') == accession]
    return matches[0] if len(matches) == 1 else None


def _sample(package, owner, identifier):
    matches = [s for s in package.get('sample', ()) if s.get('iid') == owner and
               (identifier in (s.get('sra_accession') or ()) or any(r.get('run') == identifier for r in s.get('sra_run') or ()) or any(
                r.get('type','').lower() == 'sra' and identifier in re.findall(r'[SED]R[AXPSR]\d+', str(r.get('target','')))
                for r in s.get('relation') or ()))]
    return matches[0] if len(matches) == 1 else None


def _owns_publication(series, kind, identifier):
    if kind == 'pubmed_id' and identifier in {str(i) for i in series.get('pubmed_id', ())}:
        return True
    return any(str(row.get(kind) or '') == identifier for row in series.get('pubmed_publication', ()))


def requests_for(packages, outcome):
    """Require a retryable provider receipt, a specific operation and its still-current owner."""
    issues = {}
    for diagnostic in outcome.get('diagnostics', ()):
        cause = diagnostic.get('provider_issue') or {}
        error = cause.get('error') or {}
        if diagnostic.get('code') == 'source_partial' and error.get('retry_category') == 'retryable':
            issues[error.get('correlation_id')] = error.get('provider')
    requests = []
    for index, row in enumerate(outcome.get('preparation', ())):
        if row.get('status') not in ('failed','empty','incomplete'):
            continue
        correlation = row.get('correlation_id') or (row.get('recovery') or {}).get('correlation_id')
        if not correlation or correlation not in issues:
            continue
        accession, op = row.get('dataset'), row.get('operation')
        package = _study(packages, accession)
        if package is None:
            continue
        identifier = str(row.get('identifier') or row.get('target') or '')
        kind, sample = row.get('identifier_kind'), row.get('entity_id')
        if op == 'run_lookup':
            if (issues[correlation] not in ('sra','ncbi') or not re.fullmatch(r'[SED]R[AXPSR]\d+',identifier)
                    or not _sample(package,sample,identifier)):
                continue
        elif op == 'publication_lookup':
            if issues[correlation] not in ('ncbi','pubmed') or kind not in ('doi','pmcid','pubmed_id') or not _owns_publication(package['series'],kind,identifier):
                continue
        elif op == 'study_expansion':
            if row.get('provider') != 'geo' or issues[correlation] not in ('geo','ncbi_geo') or not re.fullmatch(r'GSE\d+',identifier):
                continue
            if identifier not in recorded_neighbors(MINiMLCodec().decode(package,strict=True).package,'geo'):
                continue
        else:
            continue
        requests.append(dict(index=index,operation=op,identifier=identifier,kind=kind,dataset=accession,
                             sample=sample,correlation=correlation))
    return requests


def fetch_operation(converter, request, profile):
    operation, identifier = request['operation'], request['identifier']
    if operation == 'study_expansion':
        item = converter.convert(identifier,in_type='geo_accession',out_type='json',
            preparation=PreparationPolicy(enrichment='standard',expand_studies=False),
            runtime=RuntimeOptions(resource_profile=profile)).items[0]
        if item.execution != 'succeeded' or item.validation != 'valid' or item.completeness != 'complete':
            raise ValueError('Related study has incomplete conversion evidence')
        return {'packages':[p.to_mapping() if hasattr(p,'to_mapping') else p for p in item.payload or ()],
                'preparation':item.preparation, 'outcome':item.to_dict().get('dataset_outcomes',{})}
    service = MINiMLEnricher(resource_profile=profile)
    if operation == 'run_lookup':
        return {'runs':service.insdc_fetcher.fetch_sra_runs(accession=identifier)}
    if operation != 'publication_lookup':
        raise ValueError('Unknown preparation operation')
    kind = request['kind']
    pmid = identifier if kind == 'pubmed_id' else service._resolve_publication_identifier(kind, identifier)
    if not pmid:
        raise ValueError('Provider did not resolve the original publication identifier')
    citation = service._pubmed_publication(pmid)
    if not any(row['status'] == 'complete' and row['identifier'] == str(pmid) for row in service.publication_outcomes):
        raise ValueError('Publication lookup did not return complete citation metadata')
    return {'publication':citation}


def apply_operation(packages, request, response):
    """Update one proven owner, retaining previously collected facts and order."""
    study = _study(packages,request['dataset'])
    if study is None:
        raise ValueError('Study identity changed')
    op, identifier = request['operation'], request['identifier']
    if op == 'run_lookup':
        sample = _sample(study,request['sample'],identifier)
        rows = response['runs']
        if sample is None or not rows or any(identifier not in {r.get(k) for k in ('experiment','sample','study','run','submission')}
                or not all(r.get(k) for k in RUN_FIELDS) for r in rows):
            raise ValueError('Run response has incomplete or conflicting identity')
        runs = deepcopy(sample.get('sra_run') or [])
        MINiMLEnricher._merge_saved_runs(runs,rows)
        if any(not any(all(saved.get(k) == r.get(k) for k in ('run','experiment','study') if r.get(k))
                       and all(saved.get(k) for k in RUN_FIELDS) for saved in runs) for r in rows):
            raise ValueError('Run response conflicts with the retained inventory')
        sample['sra_run'] = runs
        sample['ena_accession'] = list(dict.fromkeys([*(sample.get('ena_accession') or []),
                                                    *(r['study'] for r in rows if r.get('study'))]))
        return
    if op == 'publication_lookup':
        series, kind, citation = study['series'],request['kind'],response['publication']
        if not _owns_publication(series,kind,identifier) or not citation.get('pubmed_id'):
            raise ValueError('Publication ownership changed')
        publications = series.setdefault('pubmed_publication',[])
        matched = [p for p in publications if str(p.get(kind) or '')==identifier]
        if not matched and kind == 'pubmed_id' and str(citation['pubmed_id']) == identifier:
            matched = [{'pubmed_id':identifier}]
            publications.extend(matched)
        if not matched or any(str(p.get('pubmed_id') or citation['pubmed_id']) != str(citation['pubmed_id']) for p in matched):
            raise ValueError('Citation conflicts with its declared identifier')
        for p in matched:
            for key,value in citation.items():
                if p.get(key) and value and p[key]!=value:
                    raise ValueError('Provider citation conflicts with retained facts')
            p.update({k:v for k,v in citation.items() if v and not p.get(k)})
        return
    if op != 'study_expansion':
        raise ValueError('Unknown preparation operation')
    supplied = response['packages']
    if len(supplied)!=1 or _study(supplied,identifier) is None or _study(packages,identifier):
        raise ValueError('Related study identity conflicts with the family')
    child=MINiMLCodec().decode(supplied[0],strict=True).package
    known = {p['series']['iid'] for p in packages} | {identifier}
    if set(recorded_neighbors(child,'geo')) - known:
        raise ValueError('New family links require targeted family collection')
    packages.append(supplied[0])
