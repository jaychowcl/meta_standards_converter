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

import pytest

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


def test_malformed_deposited_doi_keeps_its_value_and_scoped_pubmed_evidence(tmp_path):
    from unittest.mock import Mock
    from meta_standards_converter.metadata.enrichment import MINiMLEnricher
    from meta_standards_converter.miniml import MINiMLCodec

    pmid, literal, alternative = '29925636', 'UNKNOWN_1625850_E-MTAB-6483', '10.1126/scitranslmed.aao2565'
    data = package()
    data['series']['pubmed_publication'] = [dict(PAPER, pubmed_id=pmid, doi=literal,
        status='published', status_term_source_ref='EFO', status_term_accession_number='EFO_0001796')]
    def findings(data):
        item, rows = convert_saved(data, tmp_path)
        assert rows['Publication DOI'] == [literal]
        issue, = [d for d in item.diagnostics if d.code == 'curation_invalid_doi']
        assert issue.location == '/series/pubmed_publication/0/doi' and literal in issue.message
        return issue.curation.review
    assert 'suggested_doi' not in findings(data)
    fetcher = Mock()
    fetcher.pubmed_summary.return_value = (alternative, 'Authors', 'Title', 'published', None, None)
    enriched = MINiMLEnricher(pubmed_fetcher=fetcher).enrich_selected(
        MINiMLCodec().decode(data).package, publications=True, run_metadata=False).to_mapping()
    fetcher.pubmed_summary.assert_called_once_with(pubmed_id=pmid)
    review = findings(enriched)
    assert review == {'deposited_doi': literal, 'pubmed_id': pmid, 'suggested_doi': alternative, 'provider': 'PubMed'}
    MINiMLEnricher(pubmed_fetcher=fetcher).enrich_pubmed(deepcopy(enriched), fill_missing=True)
    fetcher.pubmed_summary.assert_called_once_with(pubmed_id=pmid)
    enriched['series']['pubmed_publication'][0]['pubmed_id'] = '123'
    enriched['series']['pubmed_id'] = ['123']
    assert 'suggested_doi' not in findings(enriched)


def test_valid_doi_url_and_missing_doi_keep_their_existing_review_semantics(tmp_path):
    data = package()
    data['series']['pubmed_publication'] = [dict(PAPER, doi='https://doi.org/' + PAPER['doi']),
                                             {'pubmed_id': '12345'}]
    item, rows = convert_saved(data, tmp_path)
    assert rows['Publication DOI'] == ['https://doi.org/' + PAPER['doi'], None]
    assert not any(d.code == 'curation_invalid_doi' for d in item.diagnostics)
    assert any(d.curation and d.curation.field == 'publication.doi' and d.curation.reason == 'missing'
               for d in item.diagnostics)


@pytest.mark.parametrize('kind', ['sample', 'experiment', 'run'])
def test_pubmed_doi_review_follows_the_child_citation_owner(kind, tmp_path):
    from unittest.mock import Mock
    from meta_standards_converter.metadata.enrichment import MINiMLEnricher
    from meta_standards_converter.miniml import MINiMLCodec
    from tests.support.archive import package as native_package
    data = native_package()
    data['series']['pubmed_publication'] = [dict(PAPER)]
    owner = {'sample': 'SRS1', 'experiment': 'SRX1', 'run': 'SRR1'}[kind]
    data['sample'][0]['relation'] = [{'type': 'literature cross-reference', 'target': '123',
        kind + '_ref': owner, 'publication': {'pubmed_id': '123', 'doi': 'deposited-placeholder'}}]
    fetcher = Mock()
    fetcher.pubmed_summary.return_value = ('10.1000/child', 'Authors', 'Title', 'published', None, None)
    enriched = MINiMLEnricher(pubmed_fetcher=fetcher).enrich_selected(
        MINiMLCodec().decode(data).package, publications=True, run_metadata=False)
    item, rows = convert_saved(enriched.to_mapping(), tmp_path)
    issue, = [d for d in item.diagnostics if d.code == 'curation_invalid_doi']
    assert issue.location == '/sample/0/relation/0/publication/doi' and owner in issue.curation.entity_id
    assert issue.curation.review['suggested_doi'] == '10.1000/child'
    assert rows['Publication DOI'] == [PAPER['doi']]


def test_study_literature_in_idf_without_manual_copy(tmp_path):
    data = package()
    relation = {'type': 'literature cross-reference', 'target': '37104526',
                'reference_source': 'EuropePMC', 'publication': PAPER}
    data['series']['relation'] = [relation, deepcopy(relation)]
    data['sample'][0]['relation'] = [deepcopy(relation)]
    item, rows = convert_saved(data, tmp_path)
    assert not any(d.code == 'curation_publication_candidate' for d in item.diagnostics)
    assert [rows[key] for key in ('PubMed ID', 'Publication DOI', 'Publication Title', 'Publication Author List')] == [
        [PAPER[k]] for k in ('pubmed_id', 'doi', 'title', 'author_list')]
    del data['series']['relation']
    item, rows = convert_saved(data, tmp_path)
    assert not any(d.code == 'curation_publication_candidate' for d in item.diagnostics)
    assert not any(rows['PubMed ID'])


def test_direct_ids_details_and_distinct_linked_papers_stay_aligned(tmp_path):
    data = package()
    data['series'].update(
        pubmed_publication=[{'pubmed_id': PAPER['pubmed_id'], 'title': 'Deposited title'}],
        pubmed_id=[PAPER['pubmed_id'], '7654321'],
        citation=['https://doi.org/10.1000/cited'],
        relation=[
            {'type': 'literature cross-reference', 'target': PAPER['pubmed_id'], 'publication': PAPER},
            {'type': 'PubMed', 'target': 'https://pubmed.ncbi.nlm.nih.gov/7654321/'},
            {'type': 'literature cross-reference', 'target': '8765432'},
            {'type': 'DOI', 'target': '10.1000/CITED'},
        ],
    )
    item, rows = convert_saved(data, tmp_path)
    assert rows['PubMed ID'] == [PAPER['pubmed_id'], '7654321', None, '8765432']
    assert rows['Publication DOI'] == [PAPER['doi'], None, '10.1000/cited', None]
    assert rows['Publication Title'] == ['Deposited title', None, None, None]
    assert rows['Publication Author List'] == [PAPER['author_list'], None, None, None]
    assert not any(d.curation and d.curation.field in {'publication.doi', 'publication.authors'}
                   and PAPER['pubmed_id'] in d.curation.entity_id for d in item.diagnostics)


def test_bare_pmid_joins_a_doi_only_byline_through_a_study_link(tmp_path):
    data = package()
    data['series'].update(pubmed_id=[PAPER['pubmed_id']], relation=[
        {'type': 'DOI', 'target': PAPER['doi'], 'publication': {'doi': PAPER['doi'], 'author_list': PAPER['author_list']}},
        {'type': 'literature cross-reference', 'target': PAPER['pubmed_id'],
         'publication': {'pubmed_id': PAPER['pubmed_id'], 'doi': PAPER['doi'], 'title': PAPER['title']}}])
    item, rows = convert_saved(data, tmp_path)
    assert [rows[k] for k in ('PubMed ID', 'Publication DOI', 'Publication Title', 'Publication Author List')] == [
        [PAPER[k]] for k in ('pubmed_id', 'doi', 'title', 'author_list')]
    assert not any(d.curation and d.curation.field in {'publication.authors', 'publication.title'}
                   for d in item.diagnostics)


def test_partial_status_on_a_link_is_reviewed_at_its_source_when_pmid_is_bare(tmp_path):
    data = package()
    data['series'].update(pubmed_id=[PAPER['pubmed_id']], relation=[{
        'type': 'literature cross-reference', 'target': PAPER['pubmed_id'],
        'publication': dict(PAPER, status='published', status_term_source_ref='EFO')}])
    item, rows = convert_saved(data, tmp_path)
    assert rows['Publication Status'] == ['published']
    assert any(d.curation and d.curation.field == 'publication.status_term_accession_number'
               and d.location == '/series/relation/0/publication/status_term_accession_number'
               for d in item.diagnostics)


@pytest.mark.parametrize('owner', ['sample', 'experiment', 'run', 'analysis', 'assembly'])
def test_scoped_link_cannot_complete_a_study_paper(tmp_path, owner):
    data = package()
    data['series'].update(pubmed_id=[PAPER['pubmed_id']], relation=[
        {'type': 'literature cross-reference', 'target': PAPER['pubmed_id'],
         owner + '_ref': 'child1', 'publication': PAPER}])
    item, rows = convert_saved(data, tmp_path)
    assert rows['PubMed ID'] == [PAPER['pubmed_id']]
    assert not any(rows['Publication DOI'])
    assert any(d.curation and d.curation.field == 'publication.status'
               and 'child1' in d.curation.entity_id for d in item.diagnostics)


def test_conflicting_link_never_joins_different_papers(tmp_path):
    data = package()
    data['series']['pubmed_publication'] = [dict(PAPER)]
    data['series']['relation'] = [
        {'type': 'literature cross-reference', 'target': '123',
         'publication': {'pubmed_id': '123', 'doi': PAPER['doi'], 'author_list': 'Other authors'}}]
    item, rows = convert_saved(data, tmp_path)
    assert rows['PubMed ID'] == [PAPER['pubmed_id']]
    assert rows['Publication Author List'] == [PAPER['author_list']]
    assert any(d.code == 'curation_publication_conflict' and d.location.startswith('/series/relation/')
               for d in item.diagnostics)


def test_native_hydration_retains_the_owner_of_a_typed_relation():
    from meta_standards_converter.metadata.enrichment import MINiMLEnricher
    from tests.support.archive import NoRuns, PubMed

    data = package()
    data['source']['format'] = 'SRA'
    data['series']['relation'] = [{'type': 'PubMed', 'target': '123', 'experiment_ref': 'SRX1'}]
    enriched = MINiMLEnricher(pubmed_fetcher=PubMed(), insdc_fetcher=NoRuns()).enrich_pubmed(
        data, fill_missing=True)
    assert not enriched['series'].get('pubmed_id')
    assert not enriched['series'].get('pubmed_publication')
    assert enriched['series']['relation'][0]['experiment_ref'] == 'SRX1'


@pytest.mark.parametrize('source_format', ['GEO MINiML', 'MAGE-TAB'])
def test_explicit_literature_relations_are_hydrated_in_place(source_format, tmp_path):
    from meta_standards_converter.metadata.enrichment import MINiMLEnricher
    from meta_standards_converter.miniml import MINiMLCodec
    from tests.support.archive import NoRuns, PubMed

    data = package()
    data['source']['format'] = source_format
    link = {'type': 'literature cross-reference', 'target': '123', 'publication': {'pubmed_id': '123'}}
    data['series']['relation'] = [deepcopy(link)]
    data['sample'][0]['relation'] = [deepcopy(link), dict(link, target='456', publication={'pubmed_id': '456'})]
    pubmed = PubMed()
    enricher = MINiMLEnricher(pubmed_fetcher=pubmed, insdc_fetcher=NoRuns())
    codec = MINiMLCodec()
    source = codec.decode(data).package
    offline = codec.encode(enricher.enrich_selected(source, publications=False, run_metadata=False))
    assert not pubmed.calls and not offline['series']['relation'][0]['publication'].get('title')
    hydrated = codec.encode(enricher.enrich_selected(source, publications=True, run_metadata=False))
    assert pubmed.calls == ['123', '456']
    assert hydrated['sample'][0]['relation'][1]['publication']['author_list'] == 'Fetched authors'
    assert not hydrated['series'].get('pubmed_publication')
    _, rows = convert_saved(hydrated, tmp_path)
    assert rows['PubMed ID'] == ['123']
    assert rows['Publication Title'] == ['Fetched title']


def test_invalid_scoped_link_cannot_be_reassigned_to_the_study(tmp_path):
    data = package()
    data['series']['relation'] = [{'type': 'PubMed', 'target': 'invalid', 'analysis_ref': 'ERZ1',
                                   'publication': PAPER}]
    _, rows = convert_saved(data, tmp_path)
    assert not any(rows['PubMed ID'])


def test_conflicting_direct_identifiers_are_reported_and_preserved(tmp_path):
    data = package()
    data['series']['pubmed_publication'] = [PAPER, dict(PAPER, pubmed_id='123')]
    item, rows = convert_saved(data, tmp_path)
    assert rows['PubMed ID'] == [PAPER['pubmed_id'], '123']
    assert any(d.code == 'curation_publication_conflict' for d in item.diagnostics)


def test_unidentified_related_paper_is_not_a_direct_study_declaration(tmp_path):
    data = package()
    data['series']['relation'] = [{'type': 'literature cross-reference', 'target': 'unresolved',
                                   'publication': {'title': 'Possible paper'}}]
    item, rows = convert_saved(data, tmp_path)
    assert not any(rows['Publication Title'])
    assert any(d.curation and d.curation.field == 'publication.identifier' for d in item.diagnostics)


def test_representable_study_links_and_unresolved_pmcid_are_distinguished(tmp_path):
    data = package()
    data['series']['relation'] = [{'type': 'PMC', 'target': 'PMC12345'},
                                  {'type': 'DOI', 'target': '10.1000/example'}]
    item, rows = convert_saved(data, tmp_path)
    assert rows['Publication DOI'] == ['10.1000/example']
    assert not any(rows['PubMed ID'])
    assert any(d.code == 'curation_publication_unrepresented' and d.location == '/series/relation/0/target'
               for d in item.diagnostics)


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


def test_verbose_cli_exports_each_linked_paper_once(tmp_path, capsys):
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
    assert not any(d['code'] == 'curation_publication_candidate' for d in findings)
    import csv
    with next((tmp_path / 'out').rglob('*.idf.txt')).open() as stream:
        rows = {r[0]: r[1:] for r in csv.reader(stream, delimiter='\t')}
    assert rows['PubMed ID'] == [p['pubmed_id'] for p in publications]
    assert rows['Publication Title'] == [p['title'] for p in publications]
