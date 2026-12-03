# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
import copy
from xml.etree import ElementTree as ET

from meta_standards_converter.sources.insdc import INSDCWebfetcher, file_report_request
from meta_standards_converter.sources.pubmed import PubmedWebFetcher


def package(n):
    return ET.fromstring(f'<EXPERIMENT_PACKAGE><STUDY accession="SRP1"/><EXPERIMENT accession="SRX{n}"/><SAMPLE accession="SRS{n}"><IDENTIFIERS><EXTERNAL_ID namespace="GEO">GSM{n}</EXTERNAL_ID></IDENTIFIERS></SAMPLE><RUN_SET><RUN accession="SRR{n}"/></RUN_SET></EXPERIMENT_PACKAGE>')


def row(n):
    return dict(secondary_study_accession='SRP1', experiment_accession=f'SRX{n}',
                secondary_sample_accession=f'SRS{n}', run_accession=f'SRR{n}',
                fastq_ftp=f'ftp.sra.ebi.ac.uk/{n}.fastq.gz', fastq_md5='a'*32, fastq_bytes='12')


def test_batch_respects_series_sample_experiment_run_and_repair_cache(monkeypatch, tmp_path):
    from meta_standards_converter.sources.enrichment_batch import ExperimentBatch
    monkeypatch.setenv('MSC_COLLECTION_CACHE', str(tmp_path))
    fetcher = INSDCWebfetcher()
    lookups, projects, singles = [], [], []
    def xml(ids):
        lookups.append(tuple(ids))
        return {f'SRX{n}': package(n) for n in range(1, 5)}
    def project(accession):
        projects.append(accession)
        return [row(1), row(9), dict(row(2), secondary_sample_accession='SRS999'),
                row(3), dict(row(3), fastq_md5='b'*32), dict(row(4), fastq_ftp='')]
    def fallback(accession):
        singles.append(accession)
        return []
    monkeypatch.setattr(fetcher, 'experiment_packages', xml)
    monkeypatch.setattr(fetcher, 'project_file_rows', project)
    monkeypatch.setattr(fetcher, 'fetch_ena_file_report', fallback)
    with ExperimentBatch(fetcher, [f'SRX{n}' for n in range(1,5)]) as batch:
        results = [batch.runs(f'SRX{n}', f'GSM{n}') for n in range(1,5)]
    assert [r[0]['run'] for r in results] == ['SRR1','SRR2','SRR3','SRR4']
    assert [bool(r[0]['fastq_files']) for r in results] == [True,False,False,False]
    assert projects == ['SRP1'] and len(lookups)==1 and singles == ['SRX2','SRX3','SRX4']
    cached = INSDCWebfetcher()
    monkeypatch.setattr(cached, 'fetch_ena_file_report', lambda accession: (_ for _ in ()).throw(AssertionError(accession)))
    assert cached.retry_file_report(file_report_request('SRX1'), ['SRR1'])['SRR1'][0]['md5']=='a'*32


def test_pubmed_batch_associates_unique_articles_and_bounds_ids(monkeypatch):
    fetcher = PubmedWebFetcher()
    sizes = []
    def xml(ids):
        sizes.append(len(ids))
        root=ET.Element('PubmedArticleSet')
        for key in reversed(ids):
            node=ET.fromstring(f'<PubmedArticle><MedlineCitation><PMID>{key}</PMID></MedlineCitation><PubmedData><PublicationStatus>epublish</PublicationStatus></PubmedData></PubmedArticle>')
            if key!='4': root.append(node)
            if key=='5': root.append(copy.deepcopy(node))
        return root
    monkeypatch.setattr(fetcher, '_article_batch', xml)
    ids=list(map(str,range(1,57)))
    result=fetcher.article_fields_many(ids)
    assert sizes==[50,6] and list(result)==[n for n in ids if n not in ('4','5')]
    assert all(value['identifier']==k and value['values']['status']=='published' for k,value in result.items())


def test_collection_workers_share_two_slots_across_hosts(monkeypatch):
    import threading
    from concurrent.futures import ThreadPoolExecutor
    from meta_standards_converter.helpers.request_helper import RateLimitedRequester
    monkeypatch.setenv('MSC_COLLECTION_BATCH','1')
    monkeypatch.setenv('SCIENTIFIC_PROVIDER_SHARED_LIMITS','atlas')
    first=RateLimitedRequester.acquire_host_slot('test-one',4)
    second=RateLimitedRequester.acquire_host_slot('test-two',4)
    entered=threading.Event()
    def third():
        permit=RateLimitedRequester.acquire_host_slot('test-three',4)
        try:entered.set()
        finally:RateLimitedRequester.release_host_slot(permit)
    with ThreadPoolExecutor(max_workers=1) as pool:
        future=pool.submit(third)
        try: assert not entered.wait(.08)
        finally:
            RateLimitedRequester.release_host_slot(first)
            RateLimitedRequester.release_host_slot(second)
        future.result(timeout=2)
    assert entered.is_set()


def test_oversized_article_batch_leaves_owners_due_but_cooldown_propagates(monkeypatch):
    from meta_standards_converter.helpers.request_helper import HostRequestCooldownDeferred
    from meta_standards_converter.xml_safety import XMLSizeLimitError
    import pytest
    client=PubmedWebFetcher()
    def fail_size(ids): raise XMLSizeLimitError('bytes')
    monkeypatch.setattr(client,'_article_batch',fail_size)
    assert client.article_fields_many(['9','10'])=={}
    def defer(ids): raise HostRequestCooldownDeferred('ncbi',2000000000)
    monkeypatch.setattr(client,'_article_batch',defer)
    with pytest.raises(HostRequestCooldownDeferred):
        client.article_fields_many(['9','10'])


def test_consume_supports_injected_get_returning_an_unread_response(monkeypatch):
    from unittest.mock import Mock
    import requests
    from meta_standards_converter.helpers.request_helper import RateLimitedRequester

    response = requests.Response()
    response.status_code = 200
    response._content = b'recorded XML'
    response._content_consumed = True
    requester = RateLimitedRequester('geo_ftp')
    monkeypatch.setattr(requester, 'get', Mock(return_value=response))
    consumer = Mock(return_value=response.content)
    assert requester.consume('https://example.test', consumer) == b'recorded XML'
    consumer.assert_called_once_with(response)


def test_slow_gate_sync_does_not_spend_next_requests_spacing(tmp_path,monkeypatch):
    from meta_standards_converter.helpers.request_helper import HostRequestGate

    gate=HostRequestGate(directory=tmp_path)
    now=[1200.0]
    def advance(seconds):
        now[0]+=seconds
    write=gate._write_state
    def slow_disk(handle,state,**options):
        write(handle,state,**options)
        if options.get('durable',True):
            advance(0.08)
    monkeypatch.setattr(gate,'_write_state',slow_disk)
    elapsed=[]
    for _ in range(2):
        gate.wait('ncbi_eutils',min_interval_seconds=0.5,sleep=advance,clock=lambda:now[0])
        elapsed.append(now[0])
        # Only the first caller experiences a slow disk.
        monkeypatch.setattr(gate,'_write_state',write)
    assert elapsed[1]-elapsed[0]>=0.5
