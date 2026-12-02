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

from ..miniml.archive_residuals import accession, child_text

_STRATEGIES = {'wgs': 'DNA-seq', 'dna-seq': 'DNA-seq', 'chip-seq': 'ChIP-seq', 'rip-seq': 'RIP-seq',
               'bisulfite-seq': 'Bisulfite-seq', 'atac-seq': 'ATAC-seq', 'scatac-seq': 'scATAC-seq'}
_RNA = {'coding': 'RNA-seq of coding RNA', 'noncoding': 'RNA-seq of non coding RNA',
        'total': 'RNA-seq of total RNA'}
_NONCODING = re.compile(r'(?<![a-z0-9])(?:nc[ -]?rnas?|non[ _-]*coding[ _-]*rnas?)(?![a-z0-9])', re.I)
_CODING = re.compile(r'(?<![a-z0-9])(?:mrnas?|messenger[ _-]+rnas?|coding[ _-]+rnas?)(?![a-z0-9])', re.I)
_TOTAL = re.compile(r'(?<![a-z0-9])total[ _-]*rnas?(?![a-z0-9])', re.I)


def _experiment_types(data, technology=None):
    series = data.get('series') or {}
    if not isinstance(series, dict):
        return [], []
    deposited = [c['value'] for c in series.get('comments', []) if c.get('name', '').casefold() == 'aeexperimenttype'
                 and str(c.get('value') or '').strip()]
    if deposited:
        return list(dict.fromkeys(deposited)), []
    # Older packages retained the original descriptor in residual XML.
    names = defaultdict(set)
    for record in data.get('extensions', {}).get('insdc', {}).get('records', []):
        if (record.get('kind') != 'EXPERIMENT' or
                str(record.get('provider', '')).casefold() not in {'sra', 'ena', 'ddbj', 'dra'}):
            continue
        node, owner = record.get('metadata') or {}, record.get('accession')
        if owner and node.get('tag') == 'EXPERIMENT' and accession(node) in ('', None, owner):
            name = child_text(node, 'DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_NAME')
            if name:
                names[owner].add(name)

    libraries = {}
    for i, sample in enumerate(data.get('sample') or []):
        if not isinstance(sample, dict):
            continue
        for j, run in enumerate(sample.get('sra_run') or [sample]):
            path = f'/sample/{i}' if run is sample else f'/sample/{i}/sra_run/{j}'
            experiment = run.get('experiment')
            owner = experiment or path
            strategies, labels, sources, _ = libraries.setdefault(owner, (set(), set(), set(), path))
            strategy = run.get('library_strategy')
            if not strategy and len(sample.get('sra_run') or ()) <= 1:
                strategy = sample.get('library_strategy')
            if strategy:
                strategies.add(strategy.strip().casefold())
            if run.get('library_name'):
                labels.add(run['library_name'])
            if experiment:
                labels.update(names.get(experiment, ()))
            sources.add(str(run.get('library_source') or sample.get('library_source') or '').casefold())

    types, ambiguous = set(), []
    for owner, (strategies, labels, sources, path) in libraries.items():
        if not strategies:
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
        # Curation has no forced export handler. Use the same automatic decision
        # as the IDF when the RNA class depends on the single-cell classification.
        if technology is None and 'rna-seq' in strategies and not classes:
            from .technology import detect_ae_technology
            technology = detect_ae_technology(data)
        single = 'single_cell' in (technology or '') or 'transcriptomic single cell' in sources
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
