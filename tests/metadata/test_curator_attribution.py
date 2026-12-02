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
from meta_standards_converter.metadata.archive_workflows import merge_declarations
from tests.support.conversion import package


OFF = PreparationPolicy(enrichment='off', expand_studies=False)
PAPER = {'pubmed_id': '37104526', 'doi': '10.1371/journal.pone.0284929',
         'title': 'Transcriptomic analysis of the honey bee queen brain',
         'author_list': 'Dickey M, Walsh EM, Shepherd TF, Medina RF, Tarone A, Rangel J'}


def convert_saved(data, tmp_path):
    path = tmp_path / 'reviewed.json'
    path.write_text(json.dumps(data))
    item = Converter().convert(str(path), out_type='magetab', preparation=OFF).items[0]
    assert item.execution == 'succeeded', item.error
    return item, {r[0]: r[1:] for r in item.payload[0]}


def test_study_literature_candidate_and_reviewed_idf(tmp_path):
    data = package()
    relation = {'type': 'literature cross-reference', 'target': '37104526',
                'reference_source': 'EuropePMC', 'publication': PAPER}
    data['series']['relation'] = [relation, deepcopy(relation)]
    data['sample'][0]['relation'] = [deepcopy(relation)]
    item, rows = convert_saved(data, tmp_path)
    findings = [d for d in item.diagnostics if d.code == 'curation_publication_candidate']
    assert len(findings) == 1
    finding = findings[0]
    assert finding.location == '/series/relation/0/publication'
    for value in [PAPER['pubmed_id'], PAPER['doi'], PAPER['title'], 'EuropePMC']:
        assert value in finding.message
    assert finding.to_dict()['curation']['review']['identifiers']['pubmed_id'] == '37104526'
    assert not any(rows['PubMed ID'])
    data['series']['pubmed_publication'] = [deepcopy(PAPER)]
    item, rows = convert_saved(data, tmp_path)
    assert not any(d.code == 'curation_publication_candidate' for d in item.diagnostics)
    assert [rows[key] for key in ('PubMed ID', 'Publication DOI', 'Publication Title', 'Publication Author List')] == [
        [PAPER[k]] for k in ('pubmed_id', 'doi', 'title', 'author_list')]
    del data['series']['pubmed_publication']
    del data['series']['relation']
    item, rows = convert_saved(data, tmp_path)
    assert not any(d.code == 'curation_publication_candidate' for d in item.diagnostics)
    assert not any(rows['PubMed ID'])


def test_contact_review_survives_saved_json_and_checks_all_members(tmp_path):
    data = package()
    person = {'person': {'first': 'Rodolfo', 'last': 'Aramayo'}, 'organization': 'Texas A&M University'}
    data['contributor'] = [dict(person, iid=i) for i in ('experiment', 'sample-a', 'sample-b')]
    data['contributor'][0]['email'] = 'researcher@example.org'
    item, rows = convert_saved(data, tmp_path)
    findings = [d for d in item.diagnostics if d.code == 'curation_probable_duplicate']
    assert len(findings) == 1 and rows['Person Last Name'] == ['Aramayo', 'Aramayo']
    assert findings[0].to_dict()['curation']['review']['contributor_groups'] == [['experiment'], ['sample-a', 'sample-b']]
    data['contributor'][0]['extensions'] = {'msc_identity': {'same_as': [{'ref': 'sample-a'}, {'ref': 'sample-b'}]}}
    item, rows = convert_saved(data, tmp_path)
    assert rows['Person Email'] == ['researcher@example.org']
    assert not any(d.code == 'curation_probable_duplicate' for d in item.diagnostics)
    data['contributor'][1]['email'] = 'different@example.org'
    _, rows = convert_saved(data, tmp_path)
    assert 'different@example.org' in rows['Person Email']
    assert 'researcher@example.org' in rows['Person Email']
    extra = {'series': {}, 'contributor': deepcopy(data['contributor'])}
    merge_declarations({}, extra, 'linked:')
    refs = extra['contributor'][0]['extensions']['msc_identity']['same_as']
    assert refs == [{'ref': 'linked:sample-a'}, {'ref': 'linked:sample-b'}]


def test_unresolved_confirmation_cannot_link_to_a_different_package(tmp_path):
    data = package()
    person = {'person': {'first': 'Rodolfo', 'last': 'Aramayo'}, 'organization': 'University'}
    data['contributor'] = [dict(person, iid='base', email='person@example.org')]
    extra = {'contributor': [dict(person, iid='local', extensions={
        'msc_identity': {'same_as': [{'ref': 'base'}]}})]}
    merge_declarations({'contributor': data['contributor']}, extra, 'linked:')
    _, rows = convert_saved(data, tmp_path)
    assert len(rows['Person Last Name']) == 2


def test_confirmed_same_name_colleagues_keep_conflicting_personal_identifiers(tmp_path):
    data = package()
    person = {'person': {'first': 'Rodolfo', 'last': 'Aramayo'}, 'organization': 'University'}
    data['contributor'] = [
        dict(person, iid='one', email='one@example.org', extensions={'msc_identity': {
            'orcid': '0000-0002-1825-0097', 'same_as': [{'ref': 'two'}]}}),
        dict(person, iid='two', extensions={'msc_identity': {'orcid': '0000-0001-5109-3700'}}),
    ]
    item, rows = convert_saved(data, tmp_path)
    assert rows['Person Last Name'] == ['Aramayo', 'Aramayo']
    assert not any(d.code == 'curation_probable_duplicate' for d in item.diagnostics)


def test_verbose_cli_and_report_name_the_same_literature_candidate(tmp_path, capsys):
    from meta_standards_converter.cli.convert import main
    data = package()
    publications = [PAPER, *[{'pubmed_id': str(i), 'title': f'Candidate study {i}'} for i in (1231, 1232, 1233)]]
    data['series']['relation'] = [
        {'type': 'literature cross-reference', 'target': paper['pubmed_id'],
         'reference_source': 'EuropePMC', 'publication': paper} for paper in publications]
    source = tmp_path / 'source.json'
    source.write_text(json.dumps(data))
    assert main([str(source), '--out-type', 'magetab', '--magetab-view', 'curator',
                 '--enrichment', 'off', '--no-expand-studies', '--out', str(tmp_path / 'out'),
                 '--report-json', '-', '-v']) == 0
    streams = capsys.readouterr()
    findings = json.loads(streams.out)['items'][0]['diagnostics']
    candidates = [d for d in findings if d['code'] == 'curation_publication_candidate']
    assert len(candidates) == len(publications)
    for candidate in candidates:
        assert candidate['message'] in streams.err and candidate['location'] in streams.err
