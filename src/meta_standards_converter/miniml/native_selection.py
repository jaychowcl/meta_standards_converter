# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Explicit sample and run membership through archive preparation and replay."""
import re

from .codec import MINiMLCodec
from .selection import SAMPLE_SELECTION_EXTENSION_KEY, select_miniml_samples

SCOPE = 'msc_native_scope'


def is_run(value):
    return bool(re.fullmatch(r'[SED]RR\d+', str(value)))


def sample_aliases(sample):
    from ..metadata.archive_enrichment import entity_ids
    identifiers = entity_ids(sample, sample=True)
    return {sample['iid']} | {v for v in identifiers if not re.fullmatch(r'[SED]R[RX]\d+', v)}


def permitted_path(path, refs, limits):
    from ..metadata.archive_workflows import path_ids
    constrained = refs & limits.keys()
    if not constrained:
        return bool(refs)
    runs = {v for v in path_ids(path) if is_run(v)}
    return bool(runs) and all(runs <= limits[owner] for owner in constrained)


def supplied_scope(package, requested=None):
    """Keep the membership of the actual archive input across later enrichment."""
    package = MINiMLCodec().decode(package, strict=True).package
    if not requested:
        requested = [run.get('run') or sample['iid'] for sample in package.to_mapping().get('sample', [])
                     for run in (sample.get('sra_run') or [{}])]
    if not requested:
        return package
    try:
        return select_input(package, requested)
    except ValueError as error:
        from ..converters.unified.contracts import InputError
        raise InputError('invalid_selection', str(error)) from error


def select_input(package, requested):
    """Resolve each requested ID on this source, never by title or description."""
    data = package.to_mapping()
    extensions = data.get('extensions', {})
    prior = extensions.get(SCOPE)
    saved = extensions.get(SAMPLE_SELECTION_EXTENSION_KEY)
    if prior is not None:
        if not isinstance(prior, dict):
            raise ValueError('Invalid saved native selection')
        for key in ('requested_ids', 'sample_aliases', 'runs'):
            if not isinstance(prior.get(key), list) or not all(isinstance(v, str) and v for v in prior[key]):
                raise ValueError('Invalid saved native selection')
        if requested and set(requested) != set(prior['requested_ids']):
            raise ValueError('Reselect native identities from the original source')
        return enforce_scope(package, prior)
    if not requested and not saved:
        return package
    ids = set(requested or saved['analysis_ids'])
    full, limits, resolved = set(), {}, {}
    samples = data.get('sample', [])
    for sample in samples:
        owner = sample['iid']
        runs = {r['run'] for r in sample.get('sra_run', []) if r.get('run')}
        by_sample = {v for v in ids & sample_aliases(sample) if not is_run(v)}
        by_run = ids & runs
        for value in by_sample | by_run:
            if value in resolved and resolved[value] != owner:
                raise ValueError(f'Ambiguous native identity {value}')
            resolved[value] = owner
        if by_sample:
            full.add(owner)
        elif by_run:
            limits[owner] = by_run
    if ids - resolved.keys():
        raise ValueError(f'Unknown native identities: {sorted(ids - resolved.keys())}')
    selected = select_miniml_samples(package, full | limits.keys(), run_limits=limits)
    data = selected.package.to_mapping()
    aliases = set()
    for sample in data.get('sample', []):
        if sample['iid'] not in limits:
            aliases.update(sample_aliases(sample))
    data.setdefault('extensions', {})[SCOPE] = {
        'requested_ids': sorted(ids), 'sample_aliases': sorted(aliases),
        'runs': sorted({run for values in limits.values() for run in values}),
    }
    return MINiMLCodec().decode(data, strict=True).package


def constrain_mapping(data, scope):
    """Restrict incoming entities before a peer merge can add paths or sample-owned facts."""
    full, wanted = set(scope['sample_aliases']), set(scope['runs'])
    kept, limits = set(), {}
    excluded = set()
    from collections import defaultdict
    from ..metadata.archive_workflows import path_ids
    path_runs = defaultdict(set)
    for path in data['series'].get('assay_paths', []):
        owners = {s['sample_ref'] for s in path['steps'] if s.get('sample_ref')}
        if len(owners) == 1:
            path_runs[next(iter(owners))].update(v for v in path_ids(path) if is_run(v))
    for sample in data.get('sample', []):
        owner = sample['iid']
        runs = {r.get('run') for r in sample.get('sra_run', []) if r.get('run')}
        runs.update(path_runs[owner])
        if sample_aliases(sample) & full:
            kept.add(owner)
        elif runs & wanted:
            kept.add(owner)
            limits[owner] = runs & wanted
            sample['sra_run'] = [r for r in sample.get('sra_run', []) if r.get('run') in wanted]
            if 'sra_accession' in sample:
                sample['sra_accession'] = [a for a in sample['sra_accession'] if not is_run(a) or a in wanted]
            excluded.update(runs - wanted)
        else:
            excluded.add(owner)
            excluded.update(runs)
    data['sample'] = [s for s in data.get('sample', []) if s['iid'] in kept]
    series = data['series']
    if 'sample_ref' in series:
        series['sample_ref'] = [r for r in series['sample_ref'] if r['ref'] in kept]
    if 'assay_paths' in series:
        paths = []
        for path in series['assay_paths']:
            refs = {s['sample_ref'] for s in path['steps'] if s.get('sample_ref')}
            if refs and refs <= kept and permitted_path(path, refs, limits):
                paths.append(path)
        series['assay_paths'] = paths
    for field in ('variable', 'repeats'):
        groups = []
        for group in series.get(field, []):
            refs = group.get('sample_ref', [])
            if refs:
                group['sample_ref'] = [r for r in refs if r['ref'] in kept]
                if not group['sample_ref']:
                    continue
            groups.append(group)
        if field in series:
            series[field] = groups
    return sorted(excluded)


def enforce_scope(package, scope):
    data = package.to_mapping()
    marker = data.setdefault('extensions', {}).setdefault(SCOPE, dict(scope))
    excluded = constrain_mapping(data, marker)
    if excluded:
        marker['excluded_peer_ids'] = sorted(set(marker.get('excluded_peer_ids', [])) | set(excluded))
    return MINiMLCodec().decode(data, strict=True).package
