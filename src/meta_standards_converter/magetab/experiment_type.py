# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""ArrayExpress experiment types from the library that supplied each assertion."""
from collections import defaultdict
import re

from .technology import resolve_technology
from ..miniml.archive_residuals import accession, child_text

_STRATEGIES = {'wgs': 'DNA-seq', 'dna-seq': 'DNA-seq', 'chip-seq': 'ChIP-seq', 'rip-seq': 'RIP-seq',
               'bisulfite-seq': 'Bisulfite-seq', 'atac-seq': 'ATAC-seq', 'scatac-seq': 'scATAC-seq'}
_RNA = {'coding': 'RNA-seq of coding RNA', 'noncoding': 'RNA-seq of non coding RNA',
        'total': 'RNA-seq of total RNA'}
_NONCODING = re.compile(r'(?<![a-z0-9])(?:nc[ -]?rnas?|non[ _-]*coding[ _-]*rnas?)(?![a-z0-9])', re.I)
_CODING = re.compile(r'(?<![a-z0-9])(?:mrnas?|messenger[ _-]+rnas?|coding[ _-]+rnas?)(?![a-z0-9])', re.I)
_TOTAL = re.compile(r'(?<![a-z0-9])total[ _-]*rnas?(?![a-z0-9])', re.I)


def _retained_libraries(data):
    """Read experiment-owned evidence from the descriptor retained by older packages."""
    descriptors = defaultdict(lambda: defaultdict(set))
    for record in data.get('extensions', {}).get('insdc', {}).get('records', []):
        if (record.get('kind') != 'EXPERIMENT' or
                str(record.get('provider', '')).casefold() not in {'sra', 'ena', 'ddbj', 'dra'}):
            continue
        node, owner = record.get('metadata') or {}, record.get('accession')
        if owner and node.get('tag') == 'EXPERIMENT' and accession(node) in ('', None, owner):
            for field in ('library_name', 'library_strategy', 'library_source'):
                value = child_text(node, 'DESIGN/LIBRARY_DESCRIPTOR/' + field.upper())
                if value:
                    descriptors[owner][field].add(value)
    return descriptors


def _experiment_types(data, technology=None):
    series = data.get('series') or {}
    if not isinstance(series, dict):
        return [], []
    deposited = [c['value'] for c in series.get('comments', []) if c.get('name', '').casefold() == 'aeexperimenttype'
                 and str(c.get('value') or '').strip()]
    if deposited:
        return list(dict.fromkeys(deposited)), []
    retained = _retained_libraries(data)
    libraries = {}
    for i, sample in enumerate(data.get('sample') or []):
        if not isinstance(sample, dict):
            continue
        for j, run in enumerate(sample.get('sra_run') or [sample]):
            path = f'/sample/{i}' if run is sample else f'/sample/{i}/sra_run/{j}'
            experiment = run.get('experiment')
            owner = experiment or run.get('run') or path
            strategies, labels, preparations, _ = libraries.setdefault(owner, (set(), set(), set(), path))
            descriptor = retained.get(experiment, {})
            run_strategies = {s.casefold() for s in descriptor.get('library_strategy', ())}
            strategy = run.get('library_strategy')
            if not strategy and len(sample.get('sra_run') or ()) <= 1:
                strategy = sample.get('library_strategy')
            if strategy:
                run_strategies.add(strategy.strip().casefold())
            strategies.update(run_strategies)
            if run.get('library_name'):
                labels.add(run['library_name'])
            labels.update(descriptor.get('library_name', ()))
            if run_strategies & {'rna-seq', 'ncrna-seq', 'atac-seq'}:
                scoped_run = dict(run)
                for field, values in descriptor.items():
                    if not scoped_run.get(field) and len(values) == 1:
                        scoped_run[field] = next(iter(values))
                decision = resolve_technology(sample, run=scoped_run, data=data)
                if 'single_cell' in decision.handler:
                    preparations.add('single')
                elif decision.handler == 'spatial_sequencing':
                    preparations.add('spatial')
                elif decision.handler == 'bulk_sequencing' and decision.evidence:
                    preparations.add('bulk')
                elif any(d.code == 'ambiguous_technology' for d in decision.diagnostics):
                    preparations.add('ambiguous')

    types, ambiguous = set(), []
    for owner, (strategies, labels, preparations, path) in libraries.items():
        if not strategies:
            continue
        if len(preparations) > 1 or 'ambiguous' in preparations:
            ambiguous.append((owner, path))
            continue
        classes = set()
        for label in labels:
            if _NONCODING.search(label):
                classes.add('noncoding')
            if _CODING.search(_NONCODING.sub(' ', label)):
                classes.add('coding')
            if _TOTAL.search(label):
                classes.add('total')
        if 'ncrna-seq' in strategies:
            classes.add('noncoding')
        single = 'single' in preparations or (not preparations and 'single_cell' in (technology or ''))
        if len(strategies) == 1 and strategies <= {'rna-seq', 'ncrna-seq'}:
            if single and not classes:
                classes.add('coding')
            if len(classes) == 1:
                kind = next(iter(classes))
                if not single or kind == 'coding':
                    types.add(_RNA[kind] + (' from single cells' if single else ''))
                    continue
        elif len(strategies) == 1:
            strategy = next(iter(strategies))
            if strategy in _STRATEGIES:
                if classes:
                    ambiguous.append((owner, path))
                else:
                    types.add('scATAC-seq' if single and strategy == 'atac-seq' else _STRATEGIES[strategy])
                continue
            if not classes:
                continue
        ambiguous.append((owner, path))

    designs = {str(v.get('value', '') if isinstance(v, dict) else v).strip().casefold()
               for v in series.get('type', [])}
    if designs & {'expression profiling by array', 'transcription profiling by array'}:
        types.add('transcription profiling by array')
    return sorted(types), ambiguous
