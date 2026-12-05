# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Curator file links for the two-colour arrays deposited in GSE351836."""
import gzip
import io
import json
from pathlib import Path
from unittest.mock import Mock

import pytest
from requests import Response
from urllib3.response import HTTPResponse

from meta_standards_converter.converters import Converter, PreparationPolicy
from meta_standards_converter.metadata.file_resolution import classify
from meta_standards_converter.miniml.geo_parser import GEOParser
from meta_standards_converter.sources.metadata import GEOMetadataSource
from tests.support.conversion import converted
from tests.support.magetab import import_tables


SOURCE = Path(__file__).parents[1] / 'fixtures/edge_cases/curator-feedback/GSE351836.xml'
URLS = [
    f'ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10144nnn/{gsm}/suppl/{gsm}_US14702392_251486837979_1_{i}.txt.gz'
    for i, gsm in enumerate(('GSM10144894', 'GSM10144895'), 1)
]
HEADER = b'FEPARAMS\tProtocol_Name\tScan_NumChannels\nDATA\tGE2\t2\nFEATURES\tFeatureNum\tgMedianSignal\trMedianSignal\n'
OFFLINE = PreparationPolicy(enrichment='off', expand_studies=False)
ONLINE = PreparationPolicy(enrichment='curators', expand_studies=False)


def response(body, status=206):
    reply = Response()
    reply.status_code = status
    reply.raw = HTTPResponse(body=io.BytesIO(body), preload_content=False)
    reply.headers['Content-Range'] = f'bytes 0-{len(body) - 1}/{len(body)}'
    return reply


def converter(get):
    fetcher = Mock()
    fetcher.fetch_gse_miniml.return_value = SOURCE.read_text()
    requester = Mock()
    requester.get.side_effect = get
    return Converter(services={'geo_source': GEOMetadataSource(fetcher=fetcher), 'geo_file_requester': requester}), requester


def export(engine, source, policy, view='curator'):
    return converted(engine, source, out_type='magetab', preparation=policy,
                     output_options={'magetab_view': view})[0]


def sdrf(idf):
    return next(row[1] for row in idf if row[0] == 'SDRF File')


@pytest.mark.parametrize('enrichment', ['curators', 'standard'])
def test_direct_and_refreshed_json_preserve_the_two_arrays(tmp_path, enrichment):
    engine, requests = converter(lambda *args, **kwargs: response(gzip.compress(HEADER)))
    policy = PreparationPolicy(enrichment=enrichment, expand_studies=False)
    direct = export(engine, 'GSE351836', policy)
    headers, *rows = sdrf(direct)
    assert len(rows) == 4
    assert not any('Unclassified File' in row[0] for row in direct)
    assert not any('Unclassified File' in h for h in headers)
    assert [row[headers.index('Array Data File')] for row in rows] == [URLS[0], URLS[0], URLS[1], URLS[1]]
    assert 'Comment[ArrayExpress FTP file]' not in headers
    assert [row[headers.index('Comment[msc_channel]')] for row in rows] == ['0', '1', '0', '1']
    assert [row[headers.index('Label')] for row in rows] == ['Cy3', 'Cy5', 'Cy3', 'Cy5']
    for name in ('organism part', 'developmental stage', 'disease', 'genotype'):
        assert all(not row[headers.index(f'Characteristics[{name}]')] for row in rows)
    assert [call.args[0] for call in requests.get.call_args_list] == [url.replace('ftp:', 'https:') for url in URLS]
    for call in requests.get.call_args_list:
        assert call.kwargs['headers']['Range'] == 'bytes=0-32767'

    # A previously generated JSON has canonical paths with source-owned fallback comments.
    old = converted(engine, SOURCE, out_type='json', preparation=OFFLINE)[0].to_mapping()
    path = tmp_path / 'old.json'
    path.write_text(json.dumps([old]))
    assert all('extensions' not in s['supplementary_data'][0] for s in old['sample'])
    refreshed = converted(engine, path, out_type='json', preparation=policy)[0].to_mapping()
    assert requests.get.call_count == 4
    assert json.loads(path.read_text()) == [old]
    for sample, url in zip(refreshed['sample'], URLS, strict=True):
        link = sample['supplementary_data'][0]
        assert link['type'] == 'TXT'
        evidence = link['extensions']['msc_file_verification']
        assert evidence['uri'] == url
        assert evidence['foreground_fields'] == ['gMedianSignal', 'rMedianSignal']
    path = tmp_path / 'refreshed.json'
    path.write_text(json.dumps([refreshed]))
    assert export(engine, path, OFFLINE) == direct
    assert requests.get.call_count == 4
    parsed, _ = import_tables(direct)
    assert [(s.iid, len(s.channels)) for s in parsed.samples] == [('GSM10144894', 2), ('GSM10144895', 2)]


def test_saved_fallbacks_are_removed_by_label_only(tmp_path):
    engine, requests = converter(None)
    old = converted(engine, SOURCE, out_type='json', preparation=OFFLINE)[0].to_mapping()
    extra = [
        {'name': 'Unclassified File [GPL4134]', 'value': 'platform'},
        {'name': 'Unclassified File note', 'value': 'keep this comment'},
    ]
    old['series'].setdefault('comments', []).extend(extra)
    for path in old['series']['assay_paths']:
        source = path['steps'][0]
        fallback = next(c for c in source['comments'] if c['name'] == 'Unclassified File')
        source['comments'] += [fallback, *extra]
    saved = tmp_path / 'legacy.json'
    saved.write_text(json.dumps(old))
    for view in ('detailed', 'curator'):
        idf = export(engine, saved, OFFLINE, view)
        headers, *rows = sdrf(idf)
        idf_labels = [r[0] for r in idf]
        assert headers.count('Comment[Unclassified File]') == (2 if view == 'detailed' else 0)
        for labels in (headers, idf_labels):
            assert ('Comment[Unclassified File [GPL4134]]' in labels) == (view == 'detailed')
            assert 'Comment[Unclassified File note]' in labels
        assert ('Comment[Unclassified File]' in idf_labels) == (view == 'detailed')
        assert 'Array Data File' not in headers
        assert len(rows) == 4
    requests.get.assert_not_called()


@pytest.mark.parametrize('body,status', [
    (b'FEATURES\tFeatureNum\tgMedianSignal\n', 206),
    (b'FEPARAMS\tProtocol_Name\nFEATURES\tFeatureNum\tgMedianSignal', 206),
    (b'FEPARAMS\tProtocol_Name\nFEATURES\tFeatureNum\tgProcessedSignal\n', 200),
    (b'X' * (256 * 1024) + b'\n' + HEADER, 206),
    (b'Unavailable', 503),
])
def test_inconclusive_headers_keep_only_the_known_measurement(tmp_path, body, status):
    def get(url, **kwargs):
        if 'GSM10144894' in url:
            return response(gzip.compress(body), status)
        return response(gzip.compress(HEADER))
    engine, requests = converter(get)
    # Repeated mentions of one file should also share a failed verification.
    old = converted(engine, SOURCE, out_type='json', preparation=OFFLINE)[0].to_mapping()
    old['sample'][0]['raw_data'] = old['sample'][0]['supplementary_data']
    saved = tmp_path / 'saved.json'
    saved.write_text(json.dumps(old))
    item = engine.convert(saved, out_type='json', preparation=ONLINE).items[0]
    assert item.execution == 'succeeded' and item.validation == 'valid'
    assert any(d.operation == 'geo_array_files' and URLS[0] in d.message for d in item.diagnostics)
    refreshed = item.payload[0].to_mapping()
    result = refreshed['sample'][0]['supplementary_data'][0]['extensions']['msc_file_verification']
    assert result['status'] == ('unavailable' if status == 503 else 'inconclusive')
    saved.write_text(json.dumps(refreshed))
    replay = engine.convert(saved, out_type='magetab', preparation=OFFLINE).items[0]
    assert any(result['reason'] in d.message for d in replay.diagnostics)
    for view in ('curator', 'detailed'):
        headers, *rows = sdrf(export(engine, saved, OFFLINE, view))
        assert [r[headers.index('Array Data File')] or '' for r in rows] == ['', '', URLS[1], URLS[1]]
        assert (any(URLS[0] in r for r in rows)) == (view == 'detailed')
    assert requests.get.call_count == 2


def test_file_ownership_and_byte_cap_when_geo_sends_full_response(tmp_path):
    def get(url, **kwargs):
        body = gzip.compress(HEADER) + bytes(64 * 1024)
        reply = response(body, 200)
        reply.raw.read = Mock(wraps=reply.raw.read)
        readers.append(reply.raw.read)
        return reply
    readers = []
    engine, requests = converter(get)
    data = GEOParser().parse(SOURCE.read_text())[0].to_mapping()
    first = data['sample'][0]
    first['raw_data'] = [dict(first['supplementary_data'][0])]
    foreign = [URLS[1], URLS[0].replace('ftp.ncbi.nlm.nih.gov', 'example.org')]
    first['supplementary_data'] += [{'value': uri, 'type': 'TXT'} for uri in foreign]
    saved = tmp_path / 'input.json'
    saved.write_text(json.dumps(data))
    package = converted(engine, saved, out_type='json', preparation=ONLINE)[0].to_mapping()
    assert requests.get.call_count == 2
    for read in readers:
        read.assert_called_once_with(32768, decode_content=False)
    links = package['sample'][0]['supplementary_data']
    assert all('extensions' not in link for link in links[1:])
    verified = links[0]
    assert classify(verified) == 'array_raw'
    assert classify(dict(verified, value=URLS[1])) == 'supplementary'
    assert classify(dict(verified, checksum='a' * 32)) == 'supplementary'
    assert classify(dict(verified, file_role='processed')) == 'matrix_or_derived'
    saved.write_text(json.dumps(package))
    headers, *rows = sdrf(export(engine, saved, OFFLINE))
    assert headers.count('Array Data File') == 1
    assert [r[headers.index('Array Data File')] for r in rows] == [URLS[0], URLS[0], URLS[1], URLS[1]]


def test_sequencing_platform_with_agilent_equipment_skips_array_check(tmp_path):
    engine, requests = converter(None)
    data = GEOParser().parse(SOURCE.read_text())[0].to_mapping()
    data['platform'][0]['technology'] = 'high-throughput sequencing'
    for sample in data['sample']:
        sample['data_processing'] = 'RNA quality assessed using an Agilent Bioanalyzer.'
    saved = tmp_path / 'sequencing.json'
    saved.write_text(json.dumps(data))
    converted(engine, saved, out_type='json', preparation=ONLINE)
    requests.get.assert_not_called()
