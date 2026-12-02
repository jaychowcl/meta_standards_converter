# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Regressions from the six-study archive fidelity evaluation."""
import xml.etree.ElementTree as ET
import pytest
from meta_standards_converter.sources.sra import SRASource
from meta_standards_converter.sources.ena import ENASource
from meta_standards_converter.sources.archive_support import StudySeed, Resolution, accession_kind
from meta_standards_converter.miniml.insdc_support import files_from_ena, accessions
from tests.support.transport import HTTP


@pytest.mark.parametrize('alias,expected', [('SRP224376', [StudySeed('SRP224376', 'PRJNA575879')]),
                                           ('SRP999999', [])])
def test_ena_can_verify_the_exact_study_when_portal_search_is_unavailable(alias, expected):
    from requests import HTTPError, Response

    def handler(url, params, fmt):
        if url.endswith('/search'):
            response = Response()
            response.status_code = 500
            raise HTTPError(response=response)
        assert '/xml/SRP224376' in url
        return ET.fromstring(f'<PROJECT_SET><PROJECT accession="PRJNA575879"><IDENTIFIERS>'
                             f'<SECONDARY_ID>{alias}</SECONDARY_ID></IDENTIFIERS></PROJECT></PROJECT_SET>')

    result = ENASource(http=HTTP(handler)).resolve('SRP224376')
    assert result.studies == expected
    assert result.issues  # Retain the original provider failure and partial status.

@pytest.mark.parametrize('accession,uid', [('PRJEB43529','713744'), ('PRJEB2208','203921'), ('PRJDA38027','38027')])
def test_project_fetch_resolves_exact_uid_and_validates(accession, uid):
    def handler(url,p,fmt):
        if 'esearch' in url:
            assert p['db']=='bioproject' and p['term']==accession+'[PRJA]'
            return {'esearchresult': {'count':'1','idlist':[uid]}}
        assert p['id']==uid
        return ET.fromstring(f'<RecordSet><DocumentSummary uid="{uid}"><Project><ProjectID><ArchiveID accession="{accession}" id="{uid}"/></ProjectID></Project></DocumentSummary></RecordSet>')
    result=Resolution()
    root=SRASource(http=HTTP(handler)).project_xml(accession,result)
    assert root is not None and not result.issues

@pytest.mark.parametrize('body', ['<DocumentSummary uid="713744"><error>not public</error></DocumentSummary>', '<DocumentSummary uid="713744"><Project><ProjectID><ArchiveID accession="PRJNA43529" id="713744"/></ProjectID></Project></DocumentSummary>', '<DocumentSummary uid="713744"/>'])
def test_bad_projects_rejected(body):
    http=HTTP(lambda u,p,f: {'esearchresult':{'count':'1','idlist':['713744']}} if 'esearch' in u else ET.fromstring('<RecordSet>'+body+'</RecordSet>'))
    result=Resolution()
    assert SRASource(http=http).project_xml('PRJEB43529',result) is None
    assert result.issues


def test_legacy_project_is_recognized_and_retained():
    assert accession_kind('PRJDA38027')==('PRJDA38027','project')
    node=ET.fromstring('<STUDY><IDENTIFIERS><EXTERNAL_ID>PRJDA38027</EXTERNAL_ID></IDENTIFIERS></STUDY>')
    assert {'value':'PRJDA38027','database':'BioProject'} in accessions(node,'DRP000001')

@pytest.mark.parametrize('path', ['ftp.example.org/33308_4#4.cram','ftp://ftp.example.org/33308_4%234.cram'])
def test_portal_ftp_paths_preserve_reserved_filename(path):
    file=files_from_ena({'submitted_ftp':path,'submitted_format':'CRAM'})[0]
    assert file['filename']=='33308_4#4.cram'
    assert file['uri']=='ftp://ftp.example.org/33308_4%234.cram'

@pytest.mark.parametrize('requested,version,missing', [('GCA_000209795','GCA_000209795.2',False),('GCA_000209795.1','GCA_000209795.2',True)])
def test_assembly_version_reconciliation(requested,version,missing):
    def handler(url,p,fmt):
        if '/xml/' in url:
            if 'GCA_' in url: return ET.fromstring(f'<ASSEMBLY_SET><ASSEMBLY accession="{version}"/></ASSEMBLY_SET>')
            acc=url.rsplit('/',1)[-1]
            return ET.fromstring(f'<STUDY_SET><STUDY accession="{acc}"/></STUDY_SET>')
        if 'returnFields' in url: return 'columnId\nassembly_accession\n'
        if '/count' in url: return {'count':'0'}
        if p.get('result')=='assembly': return [{'assembly_accession':requested}]
        return []
    records=ENASource(http=HTTP(handler)).fetch(StudySeed('DRP000001','PRJDA38027'))
    assert any('missing XML record '+requested in x for x in records.issues)==missing


def test_wrong_study_package_cannot_trigger_linked_project_discovery():
    calls=[]
    def handler(url,p,fmt):
        calls.append((url,p))
        if 'esearch' in url:return {'esearchresult':{'count':'1','idlist':['1']}}
        if 'elink' in url:return ET.fromstring('<eLinkResult/>')
        return ET.fromstring('<EXPERIMENT_PACKAGE_SET><EXPERIMENT_PACKAGE><STUDY accession="SRP99"><IDENTIFIERS><EXTERNAL_ID namespace="BioProject">PRJNA99</EXTERNAL_ID></IDENTIFIERS></STUDY><EXPERIMENT accession="SRX99"><STUDY_REF accession="SRP99"/></EXPERIMENT></EXPERIMENT_PACKAGE></EXPERIMENT_PACKAGE_SET>')
    records=SRASource(http=HTTP(handler)).fetch(StudySeed('SRP1','SRP1'))
    assert records.issues
    assert not records.xml
    assert not any(p.get('db')=='bioproject' for _,p in calls)


def test_biosample_batch_resolves_accessions_before_fetching_uids():
    def handler(url,p,fmt):
        if 'esearch' in url:
            assert p['db']=='biosample'
            assert p['term']=='SAMEA7520545[Accession] OR SAMEA7524342[Accession]'
            return {'esearchresult':{'count':'2','idlist':['16695373','16699556']}}
        assert p['id']=='16695373,16699556'
        return ET.fromstring('<BioSampleSet><BioSample id="16695373" accession="SAMEA7520545"/><BioSample id="16699556" accession="SAMEA7524342"/></BioSampleSet>')
    result=Resolution();root=SRASource(http=HTTP(handler)).linked_xml('biosample',['SAMEA7520545','SAMEA7524342'],result)
    assert not result.issues
    assert [n.get('accession') for n in root]==['SAMEA7520545','SAMEA7524342']


def test_biosample_mismatch_is_rejected_after_uid_resolution():
    def handler(url,p,fmt):
        if 'esearch' in url:return {'esearchresult':{'count':'1','idlist':['16695373']}}
        return ET.fromstring('<BioSampleSet><BioSample id="16695373" accession="SAMN07520545"/></BioSampleSet>')
    result=Resolution()
    assert SRASource(http=HTTP(handler)).linked_xml('biosample',['SAMEA7520545'],result) is None
    assert result.issues


def test_ena_linked_json_and_publication_identity_validation():
    source=ENASource(http=HTTP(lambda u,p,f: {'taxId':'99'}))
    result=Resolution()
    assert source.linked_json('url','1','taxId',result) is None
    assert result.issues
    source.http=HTTP(lambda u,p,f:ET.fromstring('<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>99</PMID></MedlineCitation></PubmedArticle></PubmedArticleSet>'))
    assert source.publications(['1'],result) is None
    assert len(result.issues)==2


@pytest.mark.parametrize('url,expected', [
    ('https://files.example.org/18858_6#91_1.fastq.gz','https://files.example.org/18858_6%2391_1.fastq.gz'),
    ('https://files.example.org/18858_6%2391_1.fastq.gz','https://files.example.org/18858_6%2391_1.fastq.gz'),
])
def test_sra_file_uri_preserves_explicit_filename_hash(url, expected):
    from meta_standards_converter.miniml.insdc_support import files_from_sra
    root = ET.fromstring(f'<RUN><SRAFiles><SRAFile filename="18858_6#91_1.fastq.gz" url="{url}" semantic_name="fastq"><Alternatives url="{url}"/></SRAFile></SRAFiles></RUN>')
    files = files_from_sra(root)
    assert len(files) == 2
    assert all(f['filename'] == '18858_6#91_1.fastq.gz' and f['uri'] == expected for f in files)
    assert all(f['url'] == url for f in files)


def test_filename_uri_normalization_does_not_reinterpret_actual_query_or_fragment():
    from meta_standards_converter.miniml.insdc_support import files_from_sra
    for url in ['https://files.example.org/a.txt#section','https://files.example.org/a.txt?download=1']:
        root=ET.fromstring(f'<RUN><SRAFiles><SRAFile filename="a.txt" url="{url}"/></SRAFiles></RUN>')
        assert files_from_sra(root)[0]['uri'] == url
