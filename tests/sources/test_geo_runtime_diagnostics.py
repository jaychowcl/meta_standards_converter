# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
from pathlib import Path
from unittest.mock import Mock, patch
import hashlib
import xml.etree.ElementTree as ET

import pytest
from meta_standards_converter.sources.geo import GEOWebFetcher
from meta_standards_converter.sources.metadata import GEOMetadataSource
from meta_standards_converter.miniml.geo_parser import GEOParser
from meta_standards_converter.diagnostics import diagnose
from meta_standards_converter.xml_safety import XMLSizeLimitError, parse_xml
from .test_geo_webfetcher import miniml_archive


def fetcher(xml, **limits):
    body = miniml_archive("GSE1", xml)
    response = Mock(headers={"Content-Length": str(len(body))}, iter_content=Mock(return_value=[body]))
    return GEOWebFetcher(requester=Mock(get=Mock(return_value=response)), resource_overrides=limits or None)


def test_study_loads_identical_packages_with_one_secure_parse():
    xml = (Path(__file__).parents[1]/'GSE328265_family.xml').read_text()
    expected = GEOParser().parse(xml, remove_empty=True)
    with patch('meta_standards_converter.sources.geo.parse_xml', wraps=parse_xml) as fetch_parse, \
         patch('meta_standards_converter.miniml.geo_parser.parse_xml', wraps=parse_xml) as parser_parse:
        actual = GEOMetadataSource(fetcher=fetcher(xml)).load('GSE1')
    assert actual == expected
    assert fetch_parse.call_count + parser_parse.call_count == 1


def test_archive_limit_retains_observation_and_guard():
    with pytest.raises(XMLSizeLimitError) as error:
        fetcher('<MINiML>' + 'X'*200 + '</MINiML>', max_xml_bytes=100).fetch_gse_miniml('GSE1')
    receipt = diagnose(error.value, stage='retrieval')
    assert receipt.code == 'retrieval_size_limit'
    assert receipt.to_dict()['resource_guard'] == {'guard':'xml_member','observed':217,'limit':100,'unit':'bytes'}
    assert receipt.source_identity['accession']=='GSE1' and len(receipt.source_identity['archive_sha256'])==64
    assert 'xml_member' in receipt.message and '217' in receipt.message and '100' in receipt.message


def test_malformed_xml_has_safe_content_digest():
    text = '<MINiML>broken'
    with pytest.raises(ET.ParseError) as error:
        fetcher(text).fetch_gse_miniml('GSE1')
    assert hashlib.sha256(text.encode()).hexdigest() in diagnose(error.value, stage='retrieval').message


def test_unchanged_malformed_series_uses_conditional_fetch_and_keeps_diagnostic():
    from meta_standards_converter.sources.geo import revalidate_geo_source
    previous={'source_sha256':'a'*64, 'etag':'"rev1"','line':2,'column':7}
    client=Mock()
    client.get.return_value=Mock(status_code=304, headers={})
    observed=[]
    with revalidate_geo_source('GSE1',previous,observed.append), pytest.raises(ET.ParseError) as error:
        GEOWebFetcher(requester=client).fetch_gse_miniml('GSE1')
    assert client.get.call_args.kwargs['headers']=={'If-None-Match':'"rev1"'}
    assert error.value.position == (2,7) and observed == [previous]


def test_changed_parser_revisits_identical_bytes_without_a_conditional_request(monkeypatch):
    from meta_standards_converter.sources import geo
    text = '<MINiML/>'
    loader = fetcher(text)
    prior = {'source_sha256':hashlib.sha256(text.encode()).hexdigest(), 'etag':'"one"', 'parser_version':1}
    monkeypatch.setattr(geo, 'GEO_XML_PARSER_VERSION', 2)
    seen = []
    with geo.revalidate_geo_source('GSE1', prior, seen.append):
        assert loader.fetch_gse_miniml('GSE1') == text
    assert 'headers' not in loader.requester.get.call_args.kwargs and seen == [None]


def test_new_validator_allows_corrected_source():
    from meta_standards_converter.sources.geo import revalidate_geo_source
    loader=fetcher('<MINiML/>')
    observed=[]
    with revalidate_geo_source('GSE1',{'source_sha256':'a'*64,'etag':'"rev1"'},observed.append):
        assert loader.fetch_gse_miniml('GSE1') == '<MINiML/>'
    assert observed == [None]


def test_archive_rejections_identify_safe_structural_cause():
    from meta_standards_converter.sources.geo import _normalise_archive_member_name
    with pytest.raises(ValueError) as problem:
        _normalise_archive_member_name('../confidential.txt')
    diagnostic = diagnose(problem.value, stage='retrieval')
    assert 'unsafe path' in diagnostic.message
    assert 'confidential' not in diagnostic.message


def test_partial_operations_classify_replay_from_the_exact_provider_failure():
    from meta_standards_converter.provider_issues import recovery_for_operation
    from meta_standards_converter.sources.insdc import file_report_request
    issue = {'reason':'provider_transport_failure','operation':'run_inventory','retry_at':123,
             'error':{'provider':'ena','retry_category':'retryable','correlation_id':'a'},
             'request':file_report_request('SRX1')}
    assert recovery_for_operation(None) == {'eligible':False,'reason':'no_retryable_source_evidence'}
    assert recovery_for_operation(issue)['replay'] == 'ena_file_report'
    assert recovery_for_operation({**issue, 'request':{'accession':'SRX1'}})['eligible'] is False
