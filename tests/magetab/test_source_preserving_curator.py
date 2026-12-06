# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Curator preserves evidence on its original workflow occurrence."""
import csv
from io import StringIO

import pytest

from meta_standards_converter.magetab.constructor import AEConstructor
from meta_standards_converter.magetab.parser import AEParser
from meta_standards_converter.magetab.validation import MAGETabValidationError
from meta_standards_converter.sources.magetab import MAGETabInput, TextResource


def source(header, rows, extra_idf=()):
    def tsv(table):
        stream = StringIO()
        csv.writer(stream, delimiter='\t').writerows(table)
        return stream.getvalue()
    idf = [['Investigation Accession', 'E-TEST-1'], ['Investigation Title', 'test'],
           *extra_idf, ['SDRF File', 'x.sdrf.txt']]
    return MAGETabInput(TextResource('x.idf.txt', tsv(idf), 'memory:idf'),
                        (TextResource('x.sdrf.txt', tsv([header, *rows]), 'memory:sdrf'),),
                        'E-TEST-1', 'local')


def curator(package):
    return dict((r[0], r[1:]) for r in AEConstructor().miniml2magetab(package, magetab_view='curator'))


def table(package):
    return curator(package)['SDRF File'][0]


def test_processed_matrix_and_legacy_nodes_keep_channel_and_ftp_owner():
    headers = ['Source Name', 'LabeledExtract Name', 'Label', 'Hybridization Name',
               'ArrayDesign REF', 'ArrayData File', 'Derived Array Data Matrix File',
               'Comment[Derived ArrayExpress FTP file]']
    data = [['s1','ex1','Cy3','h','A-1','raw.gpr','matrix.txt','ftp://host/matrix.txt'],
            ['s2','ex2','Cy5','h','A-1','raw.gpr','matrix.txt','ftp://host/matrix.txt']]
    h, *rows = table(AEParser().parse(source(headers, data)))
    names = ['Source Name','Labeled Extract Name','Label','Hybridization Name','Array Design REF',
             'Array Data File','Derived Array Data Matrix File',headers[-1]]
    assert [[r[h.index(k)] for k in names] for r in rows] == data


def test_legacy_header_provenance_keeps_original_spelling_and_column():
    doc = source(['Source Name','LabeledExtract Name','Hybridization Name'],[['s','e','h']])
    parsed = AEParser().parse(doc).to_mapping()
    assert parsed['extensions']['magetab']['header_aliases'] == [
        {'document':'x.sdrf.txt','column':2,'submitted':'LabeledExtract Name','canonical':'Labeled Extract Name'}]


def test_unresolved_sample_comment_preserves_physical_cell():
    headers = ['Source Name','Characteristics[dose]','Unit[time]','Comment[ENA_SAMPLE]','Assay Name']
    data = AEParser().parse(source(headers,[['s','0','','ERS123','a']])).to_mapping()
    unresolved = data['extensions']['magetab']['unbound_annotations']
    assert any(r['value'] == 'ERS123' and (r['sdrf'],r['row'],r['column']) == ('x.sdrf.txt',2,4) for r in unresolved)
    from meta_standards_converter.magetab.findings import collect_findings
    diagnostics = []
    with collect_findings(diagnostics):
        curator(data)
    assert any(d.code == 'curator_unresolved_annotation' and d.location == 'x.sdrf.txt row 2, column 4'
               for d in diagnostics)


def test_filename_redundancy_is_bound_to_a_single_owner_and_mate():
    headers = ['Source Name','Assay Name','Scan Name','Comment[ENA_RUN]','Comment[FASTQ_URI]',
               'Comment[SUBMITTED_FILE_NAME]']
    rows = [['s','a','read1','ERR11','ftp://host/r1.fq','r1.fq'],
            ['s','a','read2','ERR11','ftp://host/r2.fq','r1.fq'],
            ['t','b','read3','ERR12','ftp://other/x.fq','r2.fq']]
    h,*out = table(AEParser().parse(source(headers,rows)))
    assert [r[h.index(headers[-1])] or '' for r in out] == ['', 'r1.fq','r2.fq']


def test_sample_annotations_follow_descriptive_fields_without_guessing_unknown_owners():
    headers = ['Source Name','Provider','Comment[ENA_SAMPLE]','Description',
               'Comment[Sample_source_name]','Assay Name']
    h,*rows = table(AEParser().parse(source(headers,[['s','p','SAMEA12','desc','supplied','a']])))
    assert [rows[0][h.index(k)] for k in (headers[2], headers[4])] == ['SAMEA12','supplied']


def test_qualifiers_on_explicit_empty_occurrences_keep_their_position():
    h = ['Source Name','Assay Name','Technology Type','Array Design REF','Term Source REF',
         'Protocol REF','Term Source REF','Factor Value[treatment]','Unit[dimensionless]',
         'Term Source REF','Term Accession Number']
    row = ['s','','array assay','A-1','AE','','AE','control','','UO','UO:1']
    doc = source(h,[row], [['Term Source Name','UO','AE']])
    headers,*rows = table(AEParser().parse(doc))
    for parent, expected in [('Array Design REF',['A-1','AE']),('Unit[dimensionless]',['','UO','UO:1'])]:
        i = headers.index(parent)
        assert [v or '' for v in rows[0][i:i+len(expected)]] == expected
    assert any(headers[i:i+2] == ['Protocol REF','Term Source REF'] and
               not rows[0][i] and rows[0][i+1] == 'AE' for i in range(len(headers)-1))


def test_authored_protocol_refs_keep_names_even_for_equivalent_definitions():
    h = ['Source Name','Protocol REF','Assay Name']
    data = [['s1','method-one','a1'],['s2','method-two','a2']]
    pkg = AEParser().parse(source(h,data,[['Protocol Name','method-one','method-two'],
                      ['Protocol Type','treatment protocol','treatment protocol'],
                      ['Protocol Description','equal text','equal  text']]))
    headers,*rows=table(pkg)
    assert all(name in [v for head,v in zip(headers,row) if head=='Protocol REF']
               for name,row in zip(['method-one','method-two'],rows))


def test_source_idf_headings_and_repeated_vocabularies():
    doc = source(['Source Name','Assay Name'],[['s','a']],
                 [['Person Fax',''],['Term Source Name','Z','A','Z'],
                  ['Term Source File','z','a','z']])
    out = curator(AEParser().parse(doc))
    assert 'Person Fax' in out and 'Comment[AECurator]' not in out and 'Protocol Performer' not in out
    assert out['Term Source Name'][:3] == ['Z','A','Z']
    assert out['Term Source File'][:3] == ['z','a','z']


def test_optional_tail_repair_and_ambiguous_row_error():
    h=['Source Name','Assay Name','Factor Value[dose]','Unit[dose]']
    doc=source(h,[['s','a'],['other','b','2','mg']])
    with pytest.raises(MAGETabValidationError):
        AEParser().parse(doc)
    parser=AEParser()
    out=parser.parse(doc, recover_trailing_blanks=True)
    assert len(table(out))==3 and any('trailing' in str(w).lower() for w in parser.warnings)
    with pytest.raises(MAGETabValidationError):
        parser.parse(source(h,[['s'],['other','b','2','mg']]), recover_trailing_blanks=True)


def test_reused_sdrf_handler_resets_the_curator_view():
    from types import SimpleNamespace
    from meta_standards_converter.magetab.sdrf.constructor import SDRFConstructor
    child = SimpleNamespace()
    handler = SimpleNamespace(children=[child], prepare_paths=lambda: [], audit=None)
    builder = SDRFConstructor()
    builder.prepare(handler, curator=True)
    assert handler.curator and child.curator
    builder.prepare(handler)
    assert not handler.curator and not child.curator


def test_native_library_is_emitted_for_the_identified_run_only():
    from tests.support.archive import package
    data = package()
    data['sample'][0]['sra_run'][0]['library_name'] = 'original-library'
    h, *rows = table(data)
    assert all(r[h.index('Comment[LIBRARY_NAME]')] == 'original-library' for r in rows)
    del data['sample'][0]['sra_run'][0]['library_name']
    assert 'Comment[LIBRARY_NAME]' not in table(data)[0]


def test_library_on_named_archive_workflow_uses_verified_accessions():
    from copy import deepcopy
    from meta_standards_converter.magetab.native_files import project_library_names
    from tests.support.archive import package
    data = package()
    run = data['sample'][0]['sra_run'][0]
    run['library_name'] = 'authored library'
    assay = next(s for s in data['series']['assay_paths'][0]['steps'] if s['kind']=='assay')
    scan = next(s for s in data['series']['assay_paths'][0]['steps'] if s['kind']=='scan')
    assay['name'],scan['name'] = 'GSM1','local scan'
    assay['comments'] = [{'name':'ENA_EXPERIMENT','value':run['experiment']}, {'name':'ENA_RUN','value':run['run']}]
    conflicting = deepcopy(data)
    project_library_names(data)
    assert {'name':'LIBRARY_NAME','value':'authored library'} in assay['comments']
    disputed = next(s for s in conflicting['series']['assay_paths'][0]['steps'] if s['kind']=='assay')
    disputed['comments'].append({'name':'ENA_RUN','value':'SRR999'})
    project_library_names(conflicting)
    assert not any(c['name']=='LIBRARY_NAME' for c in disputed['comments'])


def test_curator_factors_and_contacts_require_source_evidence():
    from tests.support.archive import package
    data = package()
    data['database'][0]['email'] = 'archive@example.org'
    data['organization'] = [{'iid':'org','name':'unassigned organization'}]
    out = curator(data)
    assert 'archive@example.org' not in out.get('Person Email', []) and 'unassigned organization' not in out.get('Person Affiliation', [])
    h = ['Source Name','Characteristics[cell type]','Assay Name']
    metadata = AEParser().parse(source(h,[['a','x','a1'],['b','y','b1']]))
    assert 'cell type' not in curator(metadata).get('Experimental Factor Name', [])


def test_native_run_selection_and_saved_replay():
    from copy import deepcopy
    from meta_standards_converter.converters import Converter, PreparationPolicy
    from tests.support.archive import package
    from tests.support.conversion import converted
    data = package()
    runs = data['sample'][0]['sra_run']
    paths = data['series']['assay_paths']
    for accession in ('SRR2','SRR3'):
        runs.append(dict(runs[0], run=accession))
        path = deepcopy(paths[0])
        path['steps'][-1]['name'] = accession
        paths.append(path)
    off = PreparationPolicy(enrichment='off', expand_studies=False)
    result = converted(Converter(), data, in_type='json', out_type='json', preparation=off,
                       input_options={'selected_ids':['SRR1','SRR2']})[0]
    assert [r['run'] for r in result['sample'][0]['sra_run']] == ['SRR1','SRR2']
    assert all(step.get('name') != 'SRR3' for p in result['series']['assay_paths'] for step in p['steps'])
    replay = converted(Converter(),result,in_type='json',out_type='json',preparation=off)[0]
    assert replay['sample'] == result['sample']
    item = Converter().convert(data,in_type='json',out_type='json',preparation=off,
                               input_options={'selected_ids':['SRR999']}).items[0]
    assert not item.payload and any('SRR999' in d.message for d in item.diagnostics)


def test_refining_a_saved_sample_selection_cannot_leak_other_runs():
    from meta_standards_converter.miniml.native_selection import select_input
    from meta_standards_converter.miniml.selection import select_miniml_samples
    from tests.support.archive import package
    data = package()
    sample = data['sample'][0]
    runs = sample['sra_run']
    runs.append(dict(runs[0],run='SRR2'))
    saved = select_miniml_samples(data,[sample['iid']]).package
    result = select_input(saved,['SRR2']).to_mapping()
    assert [r['run'] for r in result['sample'][0]['sra_run']] == ['SRR2']
    pointers = result['extensions']['msc_sample_selection']['selected_to_source']
    assert pointers['/sample/0/sra_run/0/run'] == '/sample/0/sra_run/1/run'


def test_native_archive_defaults_to_supplied_members_and_selects_accession_scope():
    from meta_standards_converter.miniml.native_selection import supplied_scope
    from tests.support.archive import package
    data = package()
    runs = data['sample'][0]['sra_run']
    runs.append(dict(runs[0], run='SRR2'))
    whole = supplied_scope(data).to_mapping()
    assert whole['extensions']['msc_native_scope']['runs'] == ['SRR1', 'SRR2']
    one = supplied_scope(data, ['SRR2']).to_mapping()
    assert [r['run'] for r in one['sample'][0]['sra_run']] == ['SRR2']


def test_remote_inventory_is_scoped_before_supplementary_retrieval():
    from meta_standards_converter.sources.archive_support import StudyRecords, StudySeed, scope_records
    from xml.etree.ElementTree import fromstring
    records = StudyRecords(StudySeed('SRP1','PRJNA1'))
    records.indexed['read_run'] = [{'run_accession': r, 'experiment_accession': 'SRX1', 'sample_accession': 'SAMS1'}
                                   for r in ('SRR1','SRR2')]
    records.xml = [fromstring('<EXPERIMENT_PACKAGE_SET><EXPERIMENT_PACKAGE><EXPERIMENT accession="SRX1"/>'
                              '<SAMPLE accession="SRS1"/><RUN_SET><RUN accession="SRR1"/>'
                              '<RUN accession="SRR2"/></RUN_SET></EXPERIMENT_PACKAGE></EXPERIMENT_PACKAGE_SET>')]
    scope_records(records, {'SRR2'})
    assert [r['run_accession'] for r in records.indexed['read_run']] == ['SRR2']
    assert [r.get('accession') for r in records.xml[0].iter('RUN')] == ['SRR2']


def test_conflicting_explicit_mates_keep_even_matching_basename():
    headers = ['Source Name', 'Assay Name', 'Scan Name', 'Comment[FASTQ_URI]',
               'Comment[FASTQ_READ_INDEX]', 'Comment[SUBMITTED_FILE_NAME]', 'Comment[SUBMITTED_FILE_READ_INDEX]']
    h, row = table(AEParser().parse(source(headers, [['s','a','SRR1','ftp://host/x.fq','1','x.fq','2']])))
    assert row[h.index('Comment[SUBMITTED_FILE_NAME]')] == 'x.fq'
    assert row[h.index('Comment[SUBMITTED_FILE_READ_INDEX]')] == '2'


def test_selection_records_the_supplier_field_and_emits_curator_provenance():
    from meta_standards_converter.metadata.reconciliation import SourceSelection
    from meta_standards_converter.magetab.findings import collect_findings
    from tests.support.archive import package
    data = package()
    extra = {'source': {'format': 'MAGE-TAB'}, 'series': {'iid': 'E-TEST-1'}}
    selector = SourceSelection(data, extra, [], mode='standard')
    assert selector.prefer(None, 'title from deposit', '/series/title', True)
    selected = selector.selections['/series/title']
    assert selected['source_field'] == '/series/title' and selected['provider'] == 'ArrayExpress'
    data.setdefault('extensions', {}).setdefault('insdc', {})['records'] = selector.evidence()
    diagnostics = []
    with collect_findings(diagnostics):
        curator(data)
    assert any(d.code == 'curator_ae_recovery' and '/series/title' in d.location for d in diagnostics)


@pytest.mark.parametrize('accession', ['E-MTAB-14560','E-MTAB-16856','E-GEOD-52564'])
def test_curator_keeps_deposited_processed_file_occurrences_on_each_owner(accession):
    from collections import Counter
    from pathlib import Path
    from meta_standards_converter.converters import Converter, PreparationPolicy
    folder = Path(__file__).resolve().parents[1]/'fixtures'/'fidelity'
    with (folder/(accession+'.sdrf.txt')).open() as stream:
        original = list(csv.reader(stream, delimiter='\t'))
    output = Converter().convert(folder/(accession+'.idf.txt'), in_type='magetab', out_type='magetab',
            preparation=PreparationPolicy(enrichment='off',expand_studies=False),
            output_options={'magetab_view':'curator'}).items[0]
    assert output.payload
    result = next(row[1] for row in output.payload[0] if row[0]=='SDRF File')
    def occurrences(rows):
        header = [h.replace(' [','[') for h in rows[0]]
        owner = [i for i,h in enumerate(header) if h in ('Source Name','Assay Name','Hybridization Name','Scan Name','Label','Comment[ENA_RUN]')]
        files = [i for i,h in enumerate(header) if h.startswith('Derived Array Data') or h=='Comment[Derived ArrayExpress FTP file]']
        return Counter((tuple(row[i] for i in owner), header[j], row[j]) for row in rows[1:] for j in files if row[j])
    deposited = occurrences(original)
    assert deposited and occurrences(result) == deposited


def test_undeclared_protocol_reports_its_source_coordinate():
    with pytest.raises(MAGETabValidationError) as failure:
        AEParser().parse(source(['Source Name','Protocol REF','Assay Name'],[['s','unknown','a']]))
    assert failure.value.detail['row'] == 2 and failure.value.detail['column'] == 2
    assert failure.value.detail['filename'] == 'x.sdrf.txt'
