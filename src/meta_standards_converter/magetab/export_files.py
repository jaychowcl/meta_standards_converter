# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Project file metadata into private MAGE-TAB plans at its source owner."""
import json
from collections import Counter, defaultdict

from ..metadata.file_resolution import structural_uri
from .sdrf.model import SDRFNode
DERIVED_LABELS = frozenset({'Derived Array Data File', 'Derived Array Data Matrix File'})
INDEPENDENT = ('Factor Value[', 'Characteristics[', 'Parameter Value[')


def _geo_read_rows(paths, read_rows, study_uris):
    """Remove surplus bulk read rows only within an otherwise identical generated workflow."""
    groups = defaultdict(list)
    for index, (scan, uri, allowed) in read_rows.items():
        path = paths[index]
        attrs = [c for c in scan.get('comments', []) if not (
            c.get('name') in {'FASTQ_URI', 'FASTQ_FILE'} and structural_uri(c.get('value')) == uri)]
        bare_scan = {**scan, 'comments': attrs}
        bare = {**path, 'steps': [bare_scan if step is scan else step for step in path['steps']]}
        groups[json.dumps(bare, sort_keys=True)].append((index, uri, allowed, bare))
    discard = set()
    for members in groups.values():
        seen = Counter()
        for index, uri, allowed, _ in members:
            seen[uri] += 1
            if uri in study_uris and seen[uri] > allowed:
                discard.add(index)
        if all(index in discard for index, *_ in members):
            # A real sample without a sample-owned read still has one assay row.
            index, _, _, bare = members[0]
            paths[index] = bare
            discard.remove(index)
    return [path for index, path in enumerate(paths) if index not in discard]


def _geo_study_files(data):
    """Project series declarations in order and repair file ownership on earlier generated paths."""
    from ..metadata.archive_workflows import is_file, path_ids
    from ..miniml.file_references import is_file_placeholder

    series = data['series']
    links = series.pop('supplementary_data', [])
    declared = [(structural_uri(link.get('value')), link.get('type') or '') for link in links]
    declared = [(uri, kind) for uri, kind in declared if uri and not is_file_placeholder(uri)]
    if not declared:
        return
    comments = series.setdefault('comments', [])
    fields = ('Study supplementary file', 'Study supplementary file type')
    widths = Counter(c.get('name') for c in comments)
    width = max(widths[field] for field in fields)
    for field in fields:
        comments.extend({'name': field, 'value': ''} for _ in range(width - widths[field]))
    for uri, kind in declared:
        comments.extend(({'name': fields[0], 'value': uri}, {'name': fields[1], 'value': kind}))

    # The legacy GEO handlers searched sample, platform and then series files for
    # each sample. Only those generated occurrences can be corrected from the
    # original inventories. An authored assay path is independent evidence.
    study_uris = {uri for uri, _ in declared}
    from .sdrf.handlers.base import classify_file
    has_study_reads = any(classify_file(link) == 'sequencing_raw' for link in links)
    platforms = {p['iid']: p for p in data.get('platform', []) if p.get('iid')}
    samples = {s['iid']: s for s in data.get('sample', [])}
    paths = series.get('assay_paths', [])
    read_rows = {}
    for index, path in enumerate(paths):
        if not any(c.get('name') == 'msc_workflow_origin' and
                   str(c.get('value')).casefold() in {'generated:geo', 'generated:geo miniml'}
                   for c in path.get('comments', [])):
            continue
        owners = {s.get('sample_ref') for s in path['steps'] if s['kind'] == 'source'}
        if len(owners) != 1 or (sample := samples.get(next(iter(owners)))) is None:
            continue
        platform = platforms.get((sample.get('platform_ref') or {}).get('ref'), {})
        local = Counter(structural_uri(f.get('value')) for f in [
            *sample.get('supplementary_data', []), *sample.get('raw_data', []), *platform.get('supplementary_data', [])])
        run_ids = path_ids(path, exact=True)
        for run in sample.get('sra_run', []):
            if run.get('run') in run_ids:
                local.update({structural_uri(f.get('uri')) for f in [*run.get('files', []), *run.get('fastq_files', [])]})
        seen = Counter()

        def keep(field, value):
            uri = structural_uri(value)
            if uri not in study_uris:
                return True
            seen[field, uri] += 1
            return seen[field, uri] <= local[uri]

        steps = []
        for step in path['steps']:
            if is_file(step) and not keep(step['kind'], (step.get('link') or {}).get('value') or step.get('name')):
                continue
            if step['kind'] == 'scan' and step.get('comments'):
                uris = [structural_uri(c['value']) for c in step['comments'] if c.get('name') == 'FASTQ_URI' and c.get('value')]
                if has_study_reads and len(uris) == 1 and sum(s['kind'] == 'scan' for s in path['steps']) == 1:
                    read_rows[index] = (step, uris[0], local[uris[0]])
                else:
                    step['comments'] = [c for c in step['comments'] if c.get('name', '').upper()
                                        not in {'FASTQ_FILE', 'FASTQ_URI'} or keep(c['name'], c.get('value'))]
            steps.append(step)
        path['steps'] = steps
    if read_rows:
        series['assay_paths'] = _geo_read_rows(paths, read_rows, study_uris)


def _source_file_annotations(step):
    """Retain typed row facts from native source-only file comment bundles."""
    from ..miniml.model import NamedValue
    kept = []
    for comment in step.get('comments', []):
        name = comment.get('name', '')
        if not name.startswith('SAMPLE_FILE_'):
            kept.append(comment)
        elif name == 'SAMPLE_FILE_NODE':
            try:
                node = json.loads(comment['value'])
                fields = {field: [NamedValue.from_mapping(v).to_mapping() for v in node.get(field, [])]
                          for field in ('characteristics', 'factor_values')}
            except (ValueError, TypeError, AttributeError, KeyError):
                # Uninterpretable file-owned metadata remains in the input JSON.
                continue
            for field, values in fields.items():
                if values:
                    step.setdefault(field, []).extend(values)
    if 'comments' in step:
        step['comments'] = kept


def prepare_export_files(data, *, curator=False):
    """Prevent generated supplementary-file comments from bypassing projection.

    Only the constructor's detached export view is passed here. Canonical file
    nodes are filtered after native file consolidation, preserving its existing
    acquisition occurrences, and before handler routing and column planning.
    Prose and provenance are not searched or rewritten.
    """
    from .sdrf.handlers.base import classify_file
    series = data.get('series', {})
    from ..metadata.reconciliation import provider
    if curator and provider(data) == 'GEO':
        _geo_study_files(data)
    samples = data.get('sample', [])
    sample_objects = {id(sample) for sample in samples}
    for entity in [series, *samples, *data.get('platform', [])]:
        if 'supplementary_data' in entity:
            entity['supplementary_data'] = [link for link in entity['supplementary_data']
                if link.get('type') != 'assembly report'
                and (curator or classify_file(link) != 'matrix_or_derived')]
        if id(entity) not in sample_objects:
            for link in entity.get('supplementary_data', []):
                if classify_file(link) == 'supplementary':
                    comment = {'name': 'Unclassified File' + (f" [{entity['iid']}]" if entity is not series and entity.get('iid') else ''),
                               'value': structural_uri(link.get('value'))}
                    if comment not in series.setdefault('comments', []):
                        series['comments'].append(comment)
    if curator:
        return
    # Native projection may represent source-only results as file comment
    # bundles. Strip those alongside nodes, without changing row occurrences.
    for path in series.get('assay_paths', []):
        for step in path['steps']:
            _source_file_annotations(step)
        removed = [step for step in path['steps'] if step['kind'].startswith('derived_array_data')]
        if not removed:
            continue
        retained = [step for step in path['steps'] if not step['kind'].startswith('derived_array_data')]
        nodes = [step for step in retained if step['kind'] != 'protocol_application']
        target = next((step for step in reversed(nodes) if step['kind'] in {'assay', 'hybridization'}),
                      nodes[0] if nodes else None)
        for step in removed:
            for field in ('characteristics', 'factor_values'):
                if step.get(field):
                    if target is None:
                        target = {'kind': 'source', 'name': ''}
                        retained.insert(0, target)
                    target.setdefault(field, []).extend(step[field])
        path['steps'] = retained


def _independent(attrs):
    for attr in attrs:
        if attr.label.startswith(INDEPENDENT):
            yield attr
        else:
            yield from _independent(attr.attrs)


def exclude_derived_paths(paths):
    """Filter typed nodes and attributes before planning columns, without dedup.

    Scientific annotations carry their complete qualifier trees to a retained
    assay (or source) node. File-specific comments/checksums leave with the file.
    """
    for path in paths:
        retained, annotations = [], []
        for part in path.parts:
            if isinstance(part, SDRFNode) and part.kind in DERIVED_LABELS:
                annotations.extend(_independent(part.attrs))
                continue
            def filtered(attrs):
                result = []
                for attr in attrs:
                    if attr.label in DERIVED_LABELS:
                        annotations.extend(_independent(attr.attrs))
                    else:
                        attr.attrs = filtered(attr.attrs)
                        result.append(attr)
                return result
            part.attrs = filtered(part.attrs)
            retained.append(part)
        if annotations:
            nodes = [part for part in retained if isinstance(part, SDRFNode)]
            target = next((part for part in reversed(nodes) if part.kind in {'Assay Name', 'Hybridization Name'}),
                          nodes[0] if nodes else None)
            if target is None:
                # A blank carrier preserves annotations without inventing identity.
                target = SDRFNode('Source Name', 'source:unidentified', '')
                retained.insert(0, target)
            target.attrs.extend(annotations)
        path.parts = retained
    return paths
