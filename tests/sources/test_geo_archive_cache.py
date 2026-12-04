# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
from unittest.mock import Mock
from meta_standards_converter.sources.geo import GEOWebFetcher
from .test_geo_webfetcher import miniml_archive


def reply(status, payload=b'', etag='"one"'):
    return Mock(status_code=status, headers={'Content-Length':str(len(payload)), 'ETag':etag},
                iter_content=Mock(return_value=iter([payload])), raise_for_status=Mock())


def test_geo_cache_requires_verified_bytes_and_current_validator(monkeypatch,tmp_path):
    monkeypatch.setenv('MSC_GEO_ARCHIVE_CACHE',str(tmp_path))
    client=Mock()
    raw=miniml_archive('GSE1','<MINiML/>')
    changed=miniml_archive('GSE1','<MINiML changed="yes"/>')
    again=reply(304)
    client.get.side_effect=[reply(200,raw),again,reply(200,changed,'"two"'),reply(200,raw)]
    service=GEOWebFetcher(requester=client)
    assert service.fetch_gse_miniml('GSE1')=='<MINiML/>'
    assert service.fetch_gse_miniml('GSE1')=='<MINiML/>'
    assert client.get.call_args.kwargs['headers']=={'If-None-Match':'"one"'}
    assert not again.iter_content.called
    assert 'changed' in service.fetch_gse_miniml('GSE1')
    (tmp_path/'GSE1.tgz').write_bytes(b'bad')
    assert service.fetch_gse_miniml('GSE1')=='<MINiML/>'
    assert 'headers' not in client.get.call_args.kwargs
