# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Curator-only projection on detached, occurrence-bound SDRF data."""
from collections import defaultdict
import re
from urllib.parse import unquote, urlsplit

from ..metadata.file_resolution import checksums, format_name
from .native_file_selection import read_slot
from .sdrf.handlers.base import REQUIRED_CHARACTERISTICS


_DETAIL = {'FORMAT', 'ROLE', 'BYTES', 'MD5'}
_INVENTORY = ('ARCHIVE_FILE_', 'SUBMITTED_FILE_')
_UNCLASSIFIED_FILE = re.compile(r'comment\s*\[\s*unclassified\s+file(?:\s*\[[^\[\]]+\])?\s*\]', re.I)
_EXCLUDED_HEADERS = {f'comment[fastq_{field}]'.casefold() for field in _DETAIL} | {
    f'comment[{prefix}{field}]'.casefold() for prefix in _INVENTORY for field in _DETAIL | {'NAME', 'URI'}}
_EXCLUDED_HEADERS.discard('comment[submitted_file_name]')
_INVENTORY_ROLES = {'', 'ORIGINAL', 'GENERATED_FILE', 'SUBMISSION_FILE', 'ARCHIVAL_FILE', 'PRIMARY ETL'}
_FILE_FIELDS = _DETAIL | {'NAME', 'URI', 'CHECKSUM', 'CHECKSUM_METHOD', 'LANE', 'READ_INDEX', 'READ_ROLE',
                         'READ_TYPE', '_repository', '_source'}


def unclassified_file_comment(label):
    return isinstance(label, str) and bool(_UNCLASSIFIED_FILE.fullmatch(label.strip()))


def _has_location(record):
    value = str(record.get('URI') or '').strip()
    try:
        parsed = urlsplit(value)
    except ValueError:
        return False
    return bool(parsed.scheme and parsed.netloc or value.startswith(('/', 'file:///')))


def uncovered_files(records, reads, *, layout='', native_primary=False):
    """Keep a sole location, a distinct read role, and conflicting file facts."""
    reads = [read for read in reads if _has_location(read)]
    if not reads:
        return records
    primary = defaultdict(set)
    slots = defaultdict(set)
    for read in reads:
        slot = read_slot(read, infer_name=True)
        primary[read['URI']].add((read.get('BYTES') or '', tuple(sorted(checksums(read).items())), slot))
        slots[slot].add(read['URI'])
    alternatives = defaultdict(set)
    for record in records:
        if format_name(record.get('FORMAT')) == 'fastq':
            alternatives[read_slot(record, infer_name=True)].add(record.get('URI') or record.get('NAME'))
    kept = []
    for record in records:
        uri = record.get('URI')
        slot = read_slot(record, infer_name=True)
        fmt = format_name(record.get('FORMAT'))
        if (not uri or str(record.get('ROLE', '')).strip().upper() not in _INVENTORY_ROLES
                or any(value for key, value in record.items() if key not in _FILE_FIELDS)):
            kept.append(record)
            continue
        if uri in primary:
            size, digest = record.get('BYTES'), checksums(record)
            if (fmt not in {'', 'fastq'} or
                    any((slot and slot != other_slot) or (size and other_size and size != other_size)
                        or any(digest[k] != v for k, v in sums if k in digest)
                        for other_size, sums, other_slot in primary[uri])):
                kept.append(record)
            continue
        # NCBI's Primary ETL containers are alternate representations of the run.
        if native_primary and fmt in {'sra normalized', 'sra lite'} and str(record.get('ROLE', '')).upper() == 'PRIMARY ETL':
            continue
        if fmt == 'fastq' and len(alternatives[slot]) == 1:
            if slot and len(slots.get(slot, ())) == 1:
                continue
            if layout == 'SINGLE' and len(primary) == 1 and len(alternatives) == 1 and (
                    slot is None or slot == ('', '1', '')):
                continue
        kept.append(record)
    return kept


def _file_columns(projected):
    """Index scoped occurrences. Only aligned inventories can be compacted."""
    owners = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    detail = set()
    nonfile = []
    for i, (key, label) in enumerate(projected):
        name = label.removeprefix('Comment[').removesuffix(']') if label.startswith('Comment[') else ''
        if name.startswith('FASTQ_ALTERNATIVE_'):
            continue
        prefix = next((p for p in (*_INVENTORY, 'FASTQ_') if name.startswith(p)), None)
        if prefix:
            owner = key.rsplit('|', 1)[0]
            field = name[len(prefix):]
            owners[owner][prefix][field].append(i)
            if prefix == 'FASTQ_' and field in _DETAIL:
                detail.add(i)
        elif name in {'READ_ROLE', 'READ_INDEX', 'READ_TYPE', 'LANE', 'MD5'}:
            owners[key.rsplit('|', 1)[0]]['FASTQ_'][name].append(i)
        elif label not in {'Array Data File', 'Raw Data File'} and not name.lower().startswith(('read1 file', 'read2 file')):
            nonfile.append(i)
    return owners, detail, nonfile


def _occurrences(fields):
    if len({len(indices) for indices in fields.values()}) != 1:
        return ()
    return zip(*fields.values())


def _aligned_records(fields, row):
    return [(dict(zip(fields, (row[i] for i in indices))), indices) for indices in _occurrences(fields)]


def _redundant_submitted_names(projected, rows, owners):
    """Prove equivalence within one workflow occurrence. Scan names alone are insufficient."""
    optional = set()
    for owner, families in owners.items():
        names = families.get('SUBMITTED_FILE_', {}).get('NAME', [])
        uris = families.get('FASTQ_', {}).get('URI', [])
        if len(names) != 1 or len(uris) != 1:
            continue
        name, uri = names[0], uris[0]
        ids = [i for i, (key, label) in enumerate(projected)
               if label in {'Source Name', 'Sample Name', 'Assay Name', 'Hybridization Name'} or
               (key.rsplit('|', 1)[0] == owner and label in {'Comment[ENA_RUN]', 'Comment[SRA_RUN]'})]
        scan = next((i for i, (key, label) in enumerate(projected)
                     if key == owner and label == 'Scan Name'), None)
        run = [i for i in ids if projected[i][1] in {'Comment[ENA_RUN]', 'Comment[SRA_RUN]'}]
        locations = defaultdict(set)
        matches = []
        for row in rows:
            has_owner = any(row[i] for i in ids if i not in run)
            explicit_run = any(row[i] for i in run)
            scan_run = scan is not None and re.fullmatch(r'[SED]RR\d+', str(row[scan] or ''))
            if not row[uri] or not has_owner or not (explicit_run or scan_run):
                continue
            try:
                parts = urlsplit(str(row[uri]))
            except ValueError:
                continue
            basename = unquote(parts.path.rsplit('/', 1)[-1])
            if not basename or not parts.scheme or not parts.netloc:
                continue
            scope = tuple(row[i] for i in ids)
            if not any(row[i] for i in run):
                scope += (row[scan],)
            key = (scope, basename)
            slots = tuple(row[i] for i in families['FASTQ_'].get('READ_INDEX', []))
            locations[key].add((row[uri], slots))
            submitted = families['SUBMITTED_FILE_']
            submitted_uris = [row[i] for i in submitted.get('URI', []) if row[i]]
            if submitted_uris and submitted_uris != [row[uri]]:
                continue
            submitted_slots = [row[i] for i in submitted.get('READ_INDEX', []) if row[i]]
            if submitted_slots and (len(slots) != 1 or submitted_slots != list(slots)):
                continue
            if row[name] == basename:
                matches.append((row, key))
        for row, key in matches:
            if len(locations[key]) == 1:
                row[name] = ''
        if all(not row[name] for row in rows):
            optional.add(name)
    return optional


def _compact_files(projected, rows):
    owners, details, context = _file_columns(projected)
    optional = set(details) | _redundant_submitted_names(projected, rows, owners)
    for owner, families in owners.items():
        primary_fields = families.get('FASTQ_', {})
        if not primary_fields.get('URI'):
            continue
        # Pool mates only within the same material, workflow and named scan.
        scan = next((i for i, (key, label) in enumerate(projected)
                     if label == 'Scan Name' and owner.split('|')[0] == key), None)
        reads = defaultdict(dict)
        scopes = []
        for n, row in enumerate(rows):
            scope = tuple(row[i] for i in context) if scan is not None and row[scan] else (n,)
            scopes.append(scope)
            for record, indices in _aligned_records(primary_fields, row):
                if _has_location(record):
                    record['NAME'] = record.get('FILE_NAME', '')
                    reads[scope][tuple(record.items())] = record
                    for i in details.intersection(indices):
                        if (projected[i][1] != 'Comment[FASTQ_ROLE]' or
                                str(row[i]).strip().upper() in _INVENTORY_ROLES):
                            row[i] = ''
        for row, scope in zip(rows, scopes):
            primary = list(reads[scope].values())
            if not primary:
                continue
            for prefix in _INVENTORY:
                aligned = _aligned_records(families.get(prefix, {}), row)
                kept = uncovered_files([record for record, _ in aligned], primary)
                for record, indices in aligned:
                    if record not in kept and not (prefix == 'SUBMITTED_FILE_' and record.get('NAME')):
                        for i in indices:
                            row[i] = ''
        # A surviving repeated file occurrence keeps its field positions,
        # including blanks between other populated file records.
        for prefix in _INVENTORY:
            fields = families.get(prefix, {})
            for indices in _occurrences(fields):
                if all(not row[i] for row in rows for i in indices):
                    optional.update(indices)
    return optional


def curate_idf(rows, data):
    """Retain submitted headings and ordered declarations alongside newly supported facts."""
    from .validation import normalized
    evidence = data.get('extensions', {}).get('magetab', {})
    headings = evidence.get('submitted_idf_headings')
    if headings is None and data.get('source', {}).get('format') == 'MAGE-TAB':
        return rows
    keep = {normalized(h) for h in headings or ()} | {'magetabversion', 'sdrffile'}
    labels = {normalized(r[0]) for r in rows}
    rows += [[h] for h in evidence.get('empty_idf_headings', ()) if normalized(h) not in labels]
    order = evidence.get('term_source_order', ())
    if order:
        keys = ['Term Source Name', 'Term Source File', 'Term Source Version']
        fields = {r[0]: r for r in rows if r[0] in keys}
        actual = [tuple(str(v or '') for v in values) for values in zip(*(fields[k][1:] for k in keys))]
        declared = set(actual)
        ordered = [tuple(values) for values in order if tuple(values) in declared or not any(values)]
        placed = set(ordered)
        ordered.extend(v for v in actual if v not in placed)
        for i, key in enumerate(keys):
            fields[key][1:] = [values[i] for values in ordered]
    return [r for r in rows if normalized(r[0]) in keep or any(v is not None and str(v).strip() for v in r[1:])]


def curate_document(table, projected):
    """Return removable positions after updating this newly rendered document."""
    rows = table[1:]
    optional = _compact_files(projected, rows)
    populated = {i for row in rows for i, value in enumerate(row) if value not in ('', None)}
    for i, (key, label) in enumerate(projected):
        if (not label.startswith('Characteristics[')
                or label.removeprefix('Characteristics[').removesuffix(']').casefold() in REQUIRED_CHARACTERISTICS):
            continue
        for row in rows:
            if str(row[i]).strip().casefold() == 'missing':
                row[i] = ''
        if any(row[i] not in ('', None) for row in rows):
            continue
        companions = [j for j, (other, _) in enumerate(projected) if other.startswith(key + '|')]
        if not any(j in populated for j in companions):
            optional.update([i, *companions])
            populated.discard(i)
    excluded = {i for i, (_, label) in enumerate(projected)
                if label.casefold().replace('comment [', 'comment[') in _EXCLUDED_HEADERS
                or unclassified_file_comment(label)}
    return (optional - populated) | excluded
