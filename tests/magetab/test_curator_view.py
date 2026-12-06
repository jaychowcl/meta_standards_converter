# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
import json
from copy import deepcopy

from meta_standards_converter.converters import Converter, PreparationPolicy
from tests.support.conversion import converted
from tests.support.magetab import parse


def export(package, tmp_path, view):
    path = tmp_path / 'input.json'
    original = package.to_mapping()
    path.write_text(json.dumps(original))
    tables = converted(Converter(), str(path), out_type='magetab',
                       preparation=PreparationPolicy(enrichment='off', expand_studies=False),
                       output_options={'magetab_view': view})
    assert json.loads(path.read_text()) == original
    return next(r[1] for r in tables[0] if r[0] == 'SDRF File')


def test_missing_policy_preserves_repeated_qualifiers_and_real_values(tmp_path):
    header = ['Source Name', 'Characteristics[strain]', 'Characteristics[age]', 'Unit',
              'Characteristics[age]', 'Unit', 'Characteristics[isolate]', 'Characteristics[disease]', 'Assay Name']
    rows = [['s1', 'missing', 'missing', '', '12', 'weeks', 'not collected', 'missing', 'a1'],
            ['s2', 'missing', '4', 'days', 'missing', 'weeks', 'missing', 'missing', 'a2']]
    pkg = parse(header, rows)
    detailed = export(pkg, tmp_path, 'detailed')
    header, *rows = export(pkg, tmp_path, 'curator')
    assert 'Characteristics[strain]' not in header and 'Characteristics[strain]' in detailed[0]
    first = header.index('Characteristics[age]')
    assert [r[first:first+4] for r in rows] == [['', '', '12', 'weeks'], ['4', 'days', '', 'weeks']]
    assert [r[header.index('Characteristics[isolate]')] for r in rows] == ['not collected', '']
    assert all(r[header.index('Characteristics[disease]')] == 'missing' for r in rows)


def test_curator_file_columns_are_compacted_by_run_and_occurrence(tmp_path):
    fields = ['Source Name', 'Assay Name', 'Scan Name', 'Comment[FASTQ_URI]', 'Comment[FASTQ_MD5]',
              'Comment[FASTQ_READ_INDEX]']
    inventory = ['Comment[SUBMITTED_FILE_NAME]', 'Comment[SUBMITTED_FILE_URI]',
                 'Comment[SUBMITTED_FILE_FORMAT]', 'Comment[SUBMITTED_FILE_READ_INDEX]']
    rows = []
    for index in ('1', '2'):
        row = ['s1', 'a1', 'SRR1', 'ftp://reads/' + index, 'a' * 32, index]
        for mate in ('1', '2'):
            row += ['original' + mate, 's3://original/' + mate, 'fastq', mate]
        rows.append(row)
    paired = parse(fields + inventory * 2, rows)
    detailed = export(paired, tmp_path, 'detailed')
    header, *reads = export(paired, tmp_path, 'curator')
    assert all(label not in header for label in [*inventory[1:3], 'Comment[FASTQ_MD5]'])
    names = [i for i, label in enumerate(header) if label == inventory[0]]
    assert [[row[i] for i in names] for row in reads] == [['original1', 'original2']] * 2
    assert all(label in detailed[0] for label in inventory)
    assert {r[header.index('Comment[FASTQ_READ_INDEX]')] for r in reads} == {'1', '2'}
    submitted_mates = [i for i, label in enumerate(header) if label == inventory[-1]]
    assert [[row[i] for i in submitted_mates] for row in reads] == [['1', '2']] * 2
    different = deepcopy(rows)
    different.append(['s2', 'a2', 'SRR2', '', '', '', 'only.bam', 'ftp://reads/only.bam', 'bam', '', '', '', '', ''])
    for row in different[:2]:
        row[-4:] = ['index.fq', 's3://extra/index', 'fastq', 'I1']
    header, *reads = export(parse(fields + inventory * 2, different), tmp_path, 'curator')
    assert not set(inventory[1:3]).intersection(header)
    assert any('only.bam' in row for row in reads)
    assert any('I1' in r for r in reads)
    detail = export(parse(fields + inventory * 2, different), tmp_path, 'detailed')
    assert any('ftp://reads/only.bam' in r for r in detail)
    assert any('s3://extra/index' in r for r in detail)
    assert all('s3://original/1' not in r for r in reads)


def test_shared_uri_does_not_erase_conflicting_or_technical_read_evidence(tmp_path):
    fields = ['Source Name', 'Scan Name', 'Comment[FASTQ_URI]', 'Comment[FASTQ_READ_INDEX]',
              'Comment[ARCHIVE_FILE_URI]', 'Comment[ARCHIVE_FILE_FORMAT]', 'Comment[ARCHIVE_FILE_READ_INDEX]']
    pkg = parse(fields, [['source', 'SRR1', 'ftp://reads/both.fq', '1', 'ftp://reads/both.fq', 'fastq', 'I1']])
    header, row = export(pkg, tmp_path, 'curator')
    assert row[header.index('Comment[ARCHIVE_FILE_READ_INDEX]')] == 'I1'


def test_curator_retains_an_inventory_with_conflicting_format_or_unique_annotation(tmp_path):
    fields = ['Source Name', 'Scan Name', 'Comment[FASTQ_URI]', 'Comment[ARCHIVE_FILE_URI]',
              'Comment[ARCHIVE_FILE_FORMAT]', 'Comment[ARCHIVE_FILE_DESCRIPTION]']
    rows = [['source', 'SRR1', 'ftp://reads/sample.fq', 'ftp://reads/sample.fq', 'bam', ''],
            ['source', 'SRR2', 'ftp://reads/other.fq', 'ftp://reads/other.fq', 'fastq', 'original barcode file']]
    header, *observed = export(parse(fields, rows), tmp_path, 'curator')
    assert 'Comment[ARCHIVE_FILE_FORMAT]' not in header
    assert observed[1][header.index('Comment[ARCHIVE_FILE_DESCRIPTION]')] == 'original barcode file'


def test_unlinked_fastq_digest_is_available_in_detailed_export(tmp_path):
    fields = ['Source Name', 'Scan Name', 'Comment[FASTQ_URI]', 'Comment[FASTQ_MD5]']
    rows = [['source', 'SRR1', 'ftp://reads/file.fq', 'a' * 32],
            ['source', 'SRR1', '', 'b' * 32]]
    header, *observed = export(parse(fields, rows), tmp_path, 'curator')
    assert 'Comment[FASTQ_MD5]' not in header
    assert any('b' * 32 in r for r in export(parse(fields, rows), tmp_path, 'detailed'))


def test_primary_index_read_uri_survives_role_exclusion(tmp_path):
    fields = ['Source Name', 'Scan Name', 'Comment[FASTQ_URI]', 'Comment[FASTQ_ROLE]']
    rows = [['source', 'SRR1', 'ftp://reads/one.fq', 'GENERATED_FILE'],
            ['source', 'SRR1', 'ftp://reads/two.fq', 'index read']]
    header, *observed = export(parse(fields, rows), tmp_path, 'curator')
    assert 'Comment[FASTQ_ROLE]' not in header
    assert [r[header.index('Comment[FASTQ_URI]')] for r in observed] == [r[2] for r in rows]


def test_sole_submitted_uri_is_available_in_detailed_export(tmp_path):
    fields = ['Source Name', 'Scan Name', 'Comment[FASTQ_URI]', 'Comment[FASTQ_READ_INDEX]',
              'Comment[SUBMITTED_FILE_URI]', 'Comment[SUBMITTED_FILE_FORMAT]', 'Comment[SUBMITTED_FILE_READ_INDEX]']
    rows = [['source', 'SRR1', 'reads_R1.fq', '1', 'ftp://archive/original.fq', 'fastq', '1']]
    header, row = export(parse(fields, rows), tmp_path, 'curator')
    assert 'Comment[SUBMITTED_FILE_URI]' not in header
    assert 'ftp://archive/original.fq' in export(parse(fields, rows), tmp_path, 'detailed')[1]


def test_sequencing_handler_uses_the_same_curator_file_policy(tmp_path):
    from tests.support.conversion import package
    data = package()
    files = [{'filename': f'read{i}.fastq', 'uri': f'ftp://archive/read{i}.fastq',
              'bytes': str(100 * i), 'read_role': 'paired', 'read_index': str(i)} for i in (1, 2)]
    data['sample'][0]['sra_run'] = [{'run': 'SRR1', 'fastq_files': files}]
    path = tmp_path / 'sequencing.json'
    path.write_text(json.dumps(data))
    for view in ('detailed', 'curator'):
        tables = converted(Converter(), str(path), out_type='magetab',
                           preparation=PreparationPolicy(enrichment='off', expand_studies=False),
                           output_options={'platform_handler': 'sequencing', 'magetab_view': view})
        header, row = next(r[1] for r in tables[0] if r[0] == 'SDRF File')
        assert ('Comment[FASTQ_BYTES]' in header) == (view == 'detailed')
        assert [v for k, v in zip(header, row) if k == 'Comment[FASTQ_URI]'] == [f['uri'] for f in files]
        assert [v for k, v in zip(header, row) if k == 'Comment[READ_INDEX]'] == ['1', '2']


def test_curator_preserves_unresolved_names_and_hides_other_file_detail(tmp_path):
    excluded = ['Comment[FASTQ_' + s + ']' for s in ('FORMAT', 'ROLE', 'BYTES', 'MD5')]
    excluded += [f'Comment[{prefix}_FILE_{s}]' for prefix in ('SUBMITTED', 'ARCHIVE')
                 for s in ('NAME', 'URI', 'FORMAT', 'ROLE', 'BYTES', 'MD5')]
    fields = ['Source Name', 'Scan Name', 'Comment[FASTQ_URI]', *(excluded * 2)]
    data = parse(fields, [['s', 'SRR1', 'ftp://reads/file.fq', *[str(i) for i in range(32)]]])
    header, row = export(data, tmp_path, 'curator')
    assert set(excluded).intersection(header) == {'Comment[SUBMITTED_FILE_NAME]'}
    assert header.count('Comment[SUBMITTED_FILE_NAME]') == 2
    assert row[header.index('Comment[FASTQ_URI]')] == 'ftp://reads/file.fq'
    header, row = export(data, tmp_path, 'detailed')
    assert all(header.count(label) == 2 for label in excluded)
