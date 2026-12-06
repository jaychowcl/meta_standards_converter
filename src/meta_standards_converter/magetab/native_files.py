# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Project native archive download alternatives onto experimental run rows.

This module operates only on the constructor's private export copy. Stored
MINiML keeps every file occurrence. Derived files remain explicit workflow nodes.
"""
from copy import deepcopy
from collections import Counter, defaultdict
from ._performance import measured_phase, work
import json
import re


_FIELDS = ('NAME', 'URI', 'FORMAT', 'ROLE', 'BYTES', 'MD5', 'CHECKSUM', 'CHECKSUM_METHOD')
_ALIASES = {'FILE FORMAT': 'FORMAT', 'FILE SIZE': 'BYTES', 'CHECKSUM METHOD': 'CHECKSUM_METHOD',
            'FILE URI': 'URI', 'FASTQ_URI': 'URI', 'FASTQ_FILE_NAME': 'NAME',
            'FASTQ_MD5': 'MD5', 'FASTQ_BYTES': 'BYTES'}


from ..miniml.native_selection import is_run


def _key(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False)


def _record(step):
    link = step.get('link') or {}
    result = {'NAME': step.get('name', ''), 'URI': link.get('value', '')}
    interpreted = {'value', 'type'}
    for field, target in (('bytes', 'BYTES'), ('role', 'ROLE'), ('checksum_method', 'CHECKSUM_METHOD'),
                          ('file_checksum', 'CHECKSUM'), ('aspera', 'ASPERA'), ('galaxy', 'GALAXY')):
        if link.get(field) not in (None, ''):
            result[target] = str(link[field])
            interpreted.add(field)
    if link.get('checksum'):
        result['MD5'] = str(link['checksum'])
        interpreted.add('checksum')
        if 'CHECKSUM' not in result:
            result['CHECKSUM'] = result['MD5']
            if result.get('CHECKSUM_METHOD', 'MD5').upper() != 'MD5':
                result.setdefault('_extra', []).append({'name':'CHECKSUM_METHOD', 'value':result['CHECKSUM_METHOD']})
            result['CHECKSUM_METHOD'] = 'MD5'
    for field, target in (('repository', '_repository'), ('source_accession', '_source')):
        if isinstance(link.get(field), str):
            result[target] = link[field]
            interpreted.add(field)
    for comment in step.get('comments', []):
        name = str(comment.get('name', '')).upper()
        name = _ALIASES.get(name, name)
        value = str(comment.get('value', ''))
        if name in result and result[name] != value:
            # Preserve repeated conflicting annotations rather than choosing one.
            result.setdefault('_extra', []).append(deepcopy(comment))
        else:
            result[name] = value
    if not result.get('FORMAT'):
        if any(c.get('name', '').upper() == 'FASTQ_URI' for c in step.get('comments', [])):
            result['FORMAT'] = 'fastq'
        elif link.get('type'):
            result['FORMAT'] = link['type']
    extra = {k: v for k, v in step.items() if k not in {'kind', 'name', 'link', 'comments'}}
    if extra:
        result['_node'] = extra
    if set(link) - interpreted:
        result['_link'] = {k: v for k, v in link.items() if k not in interpreted}
    from ..miniml.insdc_support import _filename_uri
    from ..metadata.file_resolution import structural_uri
    result['URI'] = structural_uri(_filename_uri(result.get('URI', ''), result.get('NAME')))
    return result


def file_metadata_columns(step):
    """Render structured link facts while retaining supplied comment spelling."""
    record = _record(step)
    comments = step.get('comments', [])
    result = [('Comment[File URI]', record['URI'])] if record.get('URI') else []
    # Preserve existing GEO/AE columns. Add represented link fields only where
    # a supplied comment has not already carried the same semantic value.
    for key in ('FORMAT', 'ROLE', 'BYTES', 'CHECKSUM', 'CHECKSUM_METHOD', 'ASPERA', 'GALAXY'):
        value = record.get(key)
        aliases = {key, 'MD5'} if key == 'CHECKSUM' and record.get('CHECKSUM_METHOD') == 'MD5' else {key}
        if value and not any(_ALIASES.get(str(c.get('name', '')).upper(), str(c.get('name', '')).upper()) in aliases
                             and str(c.get('value', '')) == str(value) for c in comments):
            result.append((f'Comment[{key}]', value))
    if record.get('MD5') and (record.get('CHECKSUM_METHOD') != 'MD5' or record.get('CHECKSUM') != record['MD5']):
        if not any(c.get('name', '').upper() == 'MD5' and c.get('value') == record['MD5'] for c in comments):
            result.append(('Comment[MD5]', record['MD5']))
    return result


def _checksums(record):
    from ..metadata.file_resolution import checksums
    return checksums(record)


def _combine(records, candidate, *, preserve_primary=False):
    from ..metadata.file_resolution import combine
    from .native_file_selection import _set
    return combine(records, candidate, preserve_primary=preserve_primary, rank=_set)


def _fastq(record):
    return str(record.get('FORMAT', '')).lower() in {'fastq', 'fastq.gz'} and bool(record.get('URI'))


def _scan_records(scan):
    records, kept = [], []
    current = {}
    for comment in scan.get('comments', []):
        name = comment.get('name', '')
        if name.startswith('SUBMITTED_FILE_') and name[15:] in _FIELDS:
            field = name[15:]
            if field in current:
                records.append(current)
                current = {}
            current[field] = comment.get('value', '')
        else:
            kept.append(comment)
    if current:
        records.append(current)
    scan['comments'] = kept
    return records


def _comments(record, prefix, *, fixed=False):
    fields = list(_FIELDS) + sorted(k for k in record if k not in _FIELDS and not k.startswith('_'))
    result = [{'name': prefix + k, 'value': record.get(k, '')}
              for k in fields if fixed or record.get(k)]
    for field in ('_extra', '_node', '_link'):
        if record.get(field):
            result.append({'name': prefix + field[1:].upper(), 'value': _key(record[field])})
    if prefix in ('ARCHIVE_FILE_', 'SUBMITTED_FILE_'):
        for alternative in record.get('_alternatives', []):
            result.extend(_comments(alternative, prefix, fixed=fixed))
    return result


def _complete_file(long, short):
    """Combine an exact file occurrence; a bare member name is not a URI."""
    left, right = _record(long), _record(short)
    if left.get('_extra') or right.get('_extra'):
        return None
    for record in (left, right):
        if record.get('URI') == record.get('NAME'):
            record['URI'] = ''
    # Mirrors are handled by run grouping, not by sparse workflow inference.
    if left.get('URI') and right.get('URI') and left['URI'] != right['URI']:
        return None
    combined = [deepcopy(left)]
    _combine(combined, right)
    if len(combined) != 1:
        return None
    node = deepcopy(long)
    for key, value in short.get('link', {}).items():
        if not node.setdefault('link', {}).get(key) or (key == 'value' and node['link'][key] == node.get('name')):
            node['link'][key] = value
    for comment in short.get('comments', []):
        key = str(comment.get('name', '')).upper()
        key = _ALIASES.get(key, key)
        if not left.get(key):
            empty = next((c for c in node.get('comments', []) if not c.get('value')
                          and _ALIASES.get(str(c.get('name', '')).upper(), str(c.get('name', '')).upper()) == key), None)
            if empty is not None:
                empty['value'] = comment['value']
                continue
            node.setdefault('comments', []).append(deepcopy(comment))
    for key, value in short.items():
        if key not in ('link', 'comments') and key not in node: node[key] = deepcopy(value)
    return node


def _complete_branches(paths, sample_ids, raw_inventories=None):
    """Suppress only fully represented sparse prefixes or result suffixes."""
    paths = deepcopy(paths)
    raw_records = [[_record(s) for s in p['steps'] if s['kind'] == 'array_data_file'] for p in paths]
    buckets = {}
    bound = {}
    for i, path in enumerate(paths):
        refs = {s['sample_ref'] for s in path.get('steps', []) if s.get('sample_ref')}
        if len(refs) != 1 or not refs <= sample_ids: continue
        bound[i] = next(iter(refs))
        for j, step in enumerate(path['steps']):
            if step['kind'] in ('array_data_file', 'derived_array_data_file'):
                buckets.setdefault((bound[i], step['kind'], step.get('name')), []).append((i, j))
    removed = set()
    for i in sorted(bound, key=lambda i: len(paths[i]['steps']), reverse=True):
        short = paths[i]; steps = short['steps']
        if not steps or steps[-1]['kind'] not in ('array_data_file', 'derived_array_data_file'): continue
        if sum(s['kind'] in ('array_data_file', 'derived_array_data_file') for s in steps) != 1: continue
        candidates = []
        for k, j in buckets.get((bound[i], steps[-1]['kind'], steps[-1].get('name')), []):
            long = paths[k]; full = long['steps']
            if k in removed or len(full) <= len(steps): continue
            if {key:v for key,v in short.items() if key != 'steps'} != {key:v for key,v in long.items() if key != 'steps'}: continue
            prefix = j == len(steps)-1 and steps[:-1] == full[:j]
            suffix = (steps[-1]['kind'] == 'derived_array_data_file' and len(steps) > 2 and j == len(full)-1
                      and steps[0] == full[0] and steps[1:-1] == full[j-len(steps)+2:j])
            if not (prefix or suffix): continue
            node = _complete_file(full[j], steps[-1])
            if node is not None: candidates.append((k,j,node))
        identities = {paths[k]['steps'][j].get('link', {}).get('value') for k,j,_ in candidates}
        identities -= {None, '', steps[-1].get('name')}
        # An unlocated filename cannot choose between distinct file versions.
        if len(identities) > 1: continue
        if any(_complete_file(a, b) is None for _,_,a in candidates for _,_,b in candidates): continue
        if candidates:
            for k,j,node in candidates:
                previous = _record(paths[k]['steps'][j])
                originals = [r for r in raw_records[k] if r == previous]
                if len(originals) == 1 and previous.get('URI') == previous.get('NAME') and node.get('link', {}).get('value'):
                    originals[0]['URI'] = node['link']['value']
                paths[k]['steps'][j] = node
                raw_records[k].extend(deepcopy(raw_records[i]))
            removed.add(i)
    retained = [p for i,p in enumerate(paths) if i not in removed]
    if raw_inventories is not None:
        raw_inventories.update({id(p): raw_records[i] for i,p in enumerate(paths) if i not in removed})
    return retained


def project_library_names(data):
    """Bind a source-supplied library to the identified sample, experiment and run."""
    from ..metadata.archive_workflows import path_ids
    by_run, by_experiment = defaultdict(set), defaultdict(set)
    for sample in data.get('sample', []):
        for run in sample.get('sra_run', []):
            name = run.get('library_name')
            if not name:
                continue
            if run.get('run'):
                by_run[(sample['iid'], run['run'])].add((run.get('experiment'), name))
            if run.get('experiment'):
                by_experiment[(sample['iid'], run['experiment'])].add(name)
    for path in data.get('series', {}).get('assay_paths', []):
        steps = path['steps']
        owners = {s['sample_ref'] for s in steps if s.get('sample_ref')}
        assays = [s for s in steps if s['kind'] == 'assay']
        if len(owners) != 1 or len(assays) != 1:
            continue
        owner, assay = next(iter(owners)), assays[0]
        identifiers = path_ids(path)
        runs = {v for v in identifiers if is_run(v)}
        experiments = identifiers - runs
        if (owner, assay['name']) in by_experiment:
            experiments.add(assay['name'])
        names = set()
        if len(experiments) == 1 and len(runs) <= 1:
            experiment = next(iter(experiments))
            if runs:
                names = {name for exp, name in by_run.get((owner, next(iter(runs))), ()) if exp == experiment}
            else:
                names = by_experiment.get((owner, experiment), set())
        if len(names) > 1 or len(experiments) > 1 or len(runs) > 1:
            from .findings import report
            report('curator_ambiguous_library', 'Library ownership requires review of the recorded run and experiment identifiers.',
                   field='Comment[LIBRARY_NAME]', location=f"{owner}/{assay['name']}/{','.join(sorted(identifiers))}",
                   action='Review the library_name values on the recorded sample runs.')
        if len(names) == 1 and not any(c['name'] == 'LIBRARY_NAME' for c in assay.get('comments', [])):
            assay.setdefault('comments', []).append({'name': 'LIBRARY_NAME', 'value': next(iter(names))})


def _ena_submitted_names(data):
    """Place the submitted inventory on its scan, independent of the selected FASTQ rows."""
    from ..metadata.archive_workflows import path_ids
    from ..metadata.file_resolution import origin

    by_run = defaultdict(dict)
    for sample in data.get('sample', []):
        for run in sample.get('sra_run', []):
            if not run.get('run'):
                continue
            files = by_run[sample['iid'], run['run']].setdefault(run.get('experiment'), {})
            for file in [*run.get('files', []), *run.get('fastq_files', [])]:
                name = file.get('filename')
                # Packages from earlier versions retain the ENA submission role.
                if name and (file.get('source_field') == 'submitted_ftp' or origin(file) == 'submitted'):
                    files[name, file.get('uri') or ''] = None
            legacy_name = run.get('submitted_file_name')
            if legacy_name and not any(name == legacy_name for name, _ in files):
                files[legacy_name, ''] = None
    for path in data['series'].get('assay_paths', []):
        owners = {s['sample_ref'] for s in path['steps'] if s.get('sample_ref')}
        scans = [s for s in path['steps'] if s['kind'] == 'scan']
        identifiers = path_ids(path, exact=True)
        runs = {v for v in identifiers if is_run(v)}
        if len(owners) != 1 or len(scans) != 1 or len(runs) != 1:
            continue
        experiments = by_run.get((next(iter(owners)), next(iter(runs))), {})
        declared = identifiers - runs
        if len(experiments) != 1 or (declared and declared != set(experiments)):
            continue
        comments = scans[0].setdefault('comments', [])
        present = Counter(c.get('value') for c in comments if c.get('name') == 'SUBMITTED_FILE_NAME')
        for name, uri in next(iter(experiments.values())):
            if present[name]:
                present[name] -= 1
            else:
                comments.extend(_comments({'NAME': name, 'URI': uri}, 'SUBMITTED_FILE_', fixed=True))


@measured_phase("magetab_file_projection")
def project_native_files(data, *, curator=False):
    """Consolidate native raw-file paths, keeping run-scoped archive annotations."""
    if str(data.get('source', {}).get('format', '')).upper() not in {'ENA', 'SRA'}:
        return
    series = data.get('series', {})
    work(input_paths=len(series.get('assay_paths', [])), samples=len(data.get('sample', [])))
    original_inventory = {}
    paths = _complete_branches(series.get('assay_paths', []), {s['iid'] for s in data.get('sample', [])}, original_inventory)
    sources_by_sample, locations_by_sample = {}, {}

    def index_path(path):
        steps = path['steps']
        refs = {s.get('sample_ref') for s in steps if s.get('sample_ref') is not None}
        locations = {s.get('link', {}).get('value') for s in steps}
        for ref in refs:
            locations_by_sample.setdefault(ref, set()).update(locations)
        for step in steps:
            if step['kind'] in ('source', 'sample'):
                sources_by_sample.setdefault(step.get('sample_ref'), []).append(step)

    # Completion changes path identities and bindings. Index its final result,
    # retaining every source occurrence and every explicitly scoped location.
    for path in paths:
        index_path(path)
    from urllib.parse import unquote, urlsplit
    for sample in data.get('sample', []):
        sources = list(sources_by_sample.get(sample['iid'], ()))
        for link in sample.get('supplementary_data', []):
            if link.get('type') != 'assembly report' or not link.get('value') or not sources:
                continue
            if link['value'] in locations_by_sample.get(sample['iid'], ()):
                continue
            node = {'kind': 'derived_array_data_file', 'name': unquote(urlsplit(link['value']).path.rsplit('/', 1)[-1]), 'link': deepcopy(link)}
            annotation = _comments(_record(node), 'SAMPLE_FILE_', fixed=True)
            if any(any(s.get('comments', [])[i:i+len(annotation)] == annotation for i in range(len(s.get('comments', [])))) for s in sources):
                continue
            # A sample-level report cannot inherit an arbitrary aliquot's facts.
            source = deepcopy(sources[0]) if all(s == sources[0] for s in sources) else {
                'kind': 'source', 'name': sample['iid'], 'sample_ref': sample['iid']}
            path = {'steps': [source, node]}
            paths.append(path)
            index_path(path)
    from .native_file_selection import (
        _coalesced, acquisition_layout, primary_sets, sample_aliases, source_annotations, take_source_aliases,
    )
    paths = source_annotations(paths, {s['iid'] for s in data.get('sample', [])}, _record, _comments)
    alias_owners = sample_aliases(data.get('sample', []))
    aliases_by_scope = {}
    acquisitions = {}
    groups, order, archives, inventories = {}, [], {}, {}
    for original in paths:
        path = deepcopy(original)
        steps = path.get('steps', [])
        scans = [s for s in steps if s.get('kind') == 'scan']
        raw = [s for s in steps if s.get('kind') == 'array_data_file']
        if len(scans) != 1 or not raw or not scans[0].get('name'):
            # Already projected, sample-scoped, or ambiguous run association.
            order.append((None, original))
            continue
        scan = scans[0]
        path['steps'] = [s for s in steps if s.get('kind') != 'array_data_file']
        acquisition = path['steps'][:path['steps'].index(scan) + 1]
        scan_records = _scan_records(scan)
        aliases = take_source_aliases(acquisition, alias_owners)
        workflow = _key({**path, 'steps': acquisition})
        evidence = aliases_by_scope.setdefault(workflow, [])
        evidence.extend(alias for alias in aliases if alias not in evidence)
        # Detailed exports retain the established run-wide archive inventory.
        # Coverage for curator suppression must be established within a workflow.
        scope = workflow if curator else _key([(s.get('kind'), s.get('sample_ref'), s.get('name')) for s in acquisition
                                              if s.get('kind') in {'source', 'sample', 'assay', 'scan'}])
        pool = archives.setdefault(scope, [])
        for record in scan_records:
            record['ROLE'] = 'SUBMISSION_FILE'
            pool.append(deepcopy(record))
        identity = _key(path)
        acquisitions[identity] = workflow
        if identity not in groups:
            groups[identity] = (path, scope, [])
            order.append((identity, None))
        files = groups[identity][2]
        for step in raw:
            record = _record(step)
            files.append(deepcopy(record))
        inventories.setdefault(identity, []).extend(deepcopy(original_inventory.get(id(original), [_record(s) for s in raw])))
    # Complete aliases before deciding their representation: an untyped copy of
    # an explicitly identified FASTQ is not a separate archival alternative.
    for path, scope, files in groups.values():
        files[:] = _coalesced(files, _combine)
        for record in files:
            if not _fastq(record):
                archives[scope].append(deepcopy(record))
    selected = primary_sets(groups, acquisitions, _fastq, _combine, archives, inventories)
    for scope, values in archives.items():
        archives[scope] = _coalesced(values, _combine)
    if curator:
        from .curator_view import uncovered_files
        primary_by_scope = {}
        layouts = {}
        for identity, reads in selected.items():
            if reads:
                path, scope, _ = groups[identity]
                primary_by_scope.setdefault(scope, []).extend(reads)
                layouts[scope] = acquisition_layout(path)
        for scope, reads in primary_by_scope.items():
            archives[scope] = uncovered_files(archives[scope], reads, layout=layouts[scope], native_primary=True)
    result = []
    for identity, original in order:
        if identity is None:
            result.append(original)
            continue
        path, scope, files = groups[identity]
        if identity in selected and selected[identity] is None:
            continue
        reads = selected.get(identity, [record for record in files if _fastq(record)])
        for read in reads or [{}]:
            row = deepcopy(path)
            for position, alias in aliases_by_scope[acquisitions[identity]]:
                row['steps'][position].setdefault('comments', []).append(deepcopy(alias))
            scan = next(s for s in row['steps'] if s.get('kind') == 'scan')
            comments = scan.setdefault('comments', [])
            comments.extend(_comments(read, 'FASTQ_'))
            for alternative in read.get('_alternatives', []):
                comments.extend(_comments(alternative, 'FASTQ_ALTERNATIVE_', fixed=True))
            # Use the established URI header and an explicit filename label.
            for comment in comments:
                if comment['name'] == 'FASTQ_NAME':
                    comment['name'] = 'FASTQ_FILE_NAME'
            if not read:
                comments.append({'name': 'FASTQ_URI', 'value': ''})
            for record in archives[scope]:
                prefix = 'SUBMITTED_FILE_' if record.get('ROLE', '').upper() in ('SUBMISSION_FILE', 'ORIGINAL') else 'ARCHIVE_FILE_'
                comments.extend(_comments(record, prefix, fixed=True))
            result.append(row)
    if paths:
        # Repeated, explicitly bound sample-result relationships do not imply
        # additional experiments. Do not match unbound sources by their names.
        seen = set()
        sample_ids = {s['iid'] for s in data.get('sample', [])}
        unique = []
        for path in result:
            bound = any(s.get('sample_ref') in sample_ids for s in path.get('steps', []))
            identity = _key(path)
            if not bound or identity not in seen:
                unique.append(path)
            if bound:
                seen.add(identity)
        series['assay_paths'] = unique
    if curator and data['source']['format'].upper() == 'ENA':
        _ena_submitted_names(data)
