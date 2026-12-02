# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Fallback is accession loading, independent of optional preparation policy."""
import json
import pytest
from meta_standards_converter.converters import Converter, PreparationPolicy, RuntimeOptions
from meta_standards_converter.sources.errors import MetadataSourceError
from tests.support.ae import MAPPINGS, services


def test_direct_ena_names_inaccessible_link_in_default_cli(monkeypatch, capsys, tmp_path):
    from meta_standards_converter.cli import convert
    ae, study, project = MAPPINGS[0]
    deps, _ = services(ae, study, project)
    monkeypatch.setattr(convert, 'Converter', lambda: Converter(services=deps))
    assert convert.main([study, '--in-type', 'ena', '--out-type', 'magetab', '--out', str(tmp_path),
                         '--no-peer-provider', '--no-expand-studies', '--progress', 'off',
                         '--report-json', '-']) == 1
    out = capsys.readouterr()
    assert all(value in out.err for value in [ae, 'BioStudies denied access', 'IDF', 'SDRF'])
    item = json.loads(out.out)['items'][0]
    assert (item['execution'], item['validation'], item['completeness']) == ('succeeded', 'valid', 'partial')
    issue = next(d for d in item['diagnostics'] if d['code'] == 'source_inaccessible')
    assert issue['correlation_id'] and issue['location'] == ae and issue['provider'] == 'biostudies'
    assert issue['http_status'] == 403


def test_legacy_linked_enrichment_retains_text_issues():
    from meta_standards_converter.metadata.archive_enrichment import LinkedArchiveEnricher
    from meta_standards_converter.miniml import MINiMLCodec
    deps, data = services(*MAPPINGS[0])
    package = MINiMLCodec().decode(data, strict=True).package
    returned, issues = LinkedArchiveEnricher(ae_source=deps['ae_source']).enrich(package)
    assert returned == package
    message, = issues
    assert isinstance(message, str) and 'E-MTAB-16245' in message and 'HTTP 403' in message


@pytest.mark.parametrize('mapping', MAPPINGS)
@pytest.mark.parametrize('preset', ['off', 'standard', 'curators'])
@pytest.mark.parametrize('expand', [False, True])
def test_verified_fallback_is_valid_partial_for_every_policy(mapping, preset, expand, tmp_path):
    deps, original = services(*mapping)
    result = Converter(services=deps).convert(mapping[0], out_type='json', outdir=tmp_path,
        preparation=PreparationPolicy(enrichment=preset, expand_studies=expand))
    item = result.items[0]
    assert (item.execution, item.validation, item.completeness) == ('succeeded', 'valid', 'partial'), result.to_dict()
    assert item.provider == 'ena' and item.source == mapping[0] and item.artifacts
    assert deps['ae_source'].load.call_count == 1  # Linked enrichment reuses the denial.
    deps['ena_source'].resolve_arrayexpress.assert_called_once_with(mapping[0])
    assert any(r['operation'] == 'source_fallback' for r in item.preparation)
    data = item.payload[0].to_mapping()
    assert data['source']['format'] == 'ENA'
    evidence = next(r for r in data['extensions']['insdc']['records'] if r['kind'] == 'source_fallback')
    assert evidence['accession'] == mapping[0] and evidence['metadata']['study'] == mapping[1]
    assert original.get('extensions') is None  # injected package is detached
    saved = next(iter(item.artifacts.values()))
    again = Converter(services=deps).convert(saved, out_type='magetab', outdir=tmp_path / 'tables',
        preparation=PreparationPolicy(enrichment='off', expand_studies=False))
    assert again.items[0].completeness == 'partial' and again.items[0].validation == 'valid', again.to_dict()
    idf = next(path for path in again.items[0].artifacts.values() if path.endswith('.idf.txt'))
    assert 'MSCSourceFallback' in open(idf).read()


@pytest.mark.parametrize('failure', ['source_not_found', 'missing_idf', 'missing_sdrf'])
def test_missing_source_metadata_allows_fallback(failure):
    deps, _ = services(*MAPPINGS[0], failure=failure)
    result = Converter(services=deps).convert(MAPPINGS[0][0], out_type='json', preparation=PreparationPolicy(enrichment='off', expand_studies=False))
    assert result.items[0].execution == 'succeeded'


@pytest.mark.parametrize('failure', ['ambiguous_idf', 'ambiguous_sdrf', 'provider_response_invalid'])
def test_nonavailability_failures_do_not_substitute_source(failure):
    deps, _ = services(*MAPPINGS[0], failure=failure)
    result = Converter(services=deps).convert(MAPPINGS[0][0], out_type='json')
    assert result.status == 'failed'
    assert result.items[0].diagnostics[0].code == failure
    deps['ena_source'].resolve_arrayexpress.assert_not_called()


def test_optional_biosamples_failure_remains_separately_retryable():
    deps, _ = services(*MAPPINGS[0], optional_failure=True)
    result = Converter(services=deps).convert(MAPPINGS[0][0], out_type='json', preparation=PreparationPolicy(enrichment='off', expand_studies=False))
    assert result.items[0].execution == 'succeeded'
    issues = [d.provider_issue for d in result.items[0].diagnostics if d.provider_issue]
    assert {(i.error.provider, i.error.retry_category.value) for i in issues} == {('biosamples', 'retryable'), ('biostudies', 'terminal')}


def test_cli_reports_action_and_no_output(monkeypatch, capsys, tmp_path):
    from meta_standards_converter.cli import convert
    deps, _ = services(*MAPPINGS[0], failure='ambiguous_idf')
    monkeypatch.setattr(convert, 'Converter', lambda: Converter(services=deps))
    assert convert.main([MAPPINGS[0][0], '--out-type', 'json', '--out', str(tmp_path), '--progress', 'off', '--report-json', '-']) == 1
    captured = capsys.readouterr()
    assert json.loads(captured.out)['status'] == 'failed'
    assert 'no output produced' in captured.err
    assert f'msc-convert {MAPPINGS[0][0]}.idf.txt' in captured.err
    assert 'several possible IDFs' in captured.err and 'used metadata from ENA' not in captured.err
    finding = json.loads(captured.out)['items'][0]['diagnostics'][0]
    assert finding['code'] == 'ambiguous_idf' and finding['archive_files']['outcome'] == 'original_unavailable'


def test_cli_partial_output_and_direct_json_mediated_exports_agree(monkeypatch, capsys, tmp_path):
    from meta_standards_converter.cli import convert
    from pathlib import Path
    deps, _ = services(*MAPPINGS[0])
    monkeypatch.setattr(convert, 'Converter', lambda: Converter(services=deps))
    flags = ['--enrichment', 'off', '--no-expand-studies', '--progress', 'off']
    assert convert.main([MAPPINGS[0][0], '--out-type', 'magetab', '--out', str(tmp_path/'direct'), *flags]) == 1
    assert 'partial output written' in capsys.readouterr().err
    assert convert.main([MAPPINGS[0][0], '--out-type', 'json', '--out', str(tmp_path/'json'), *flags]) == 1
    path = next((tmp_path/'json').glob('*.json'))
    assert convert.main([str(path), '--out-type', 'magetab', '--out', str(tmp_path/'via'), *flags]) == 1
    assert {p.name: p.read_bytes() for p in (tmp_path/'direct').glob('*.txt')} == {p.name: p.read_bytes() for p in (tmp_path/'via').glob('*.txt')}


@pytest.mark.parametrize('error', [MetadataSourceError('fallback_unverified', MAPPINGS[0][0], provider='ena'), TimeoutError('PRIVATE')])
def test_fallback_failure_keeps_both_causes_and_writes_nothing(error, tmp_path):
    deps, _ = services(*MAPPINGS[0])
    deps['ena_source'].resolve_arrayexpress.side_effect = error
    result = Converter(services=deps).convert(MAPPINGS[0][0], out_type='json', outdir=tmp_path)
    assert result.status == 'failed' and not result.items[0].artifacts
    codes = {d.code for d in result.items[0].diagnostics}
    assert {'source_inaccessible', 'fallback_failed'} <= codes
    assert 'PRIVATE' not in json.dumps(result.to_dict())
    assert result.items[0].error.retry_category.value == ('retryable' if isinstance(error, TimeoutError) else 'terminal')


def test_access_denial_cache_survives_default_option_spelling():
    from meta_standards_converter.metadata.session import PreparationSession
    deps, _ = services(*MAPPINGS[0])
    session = PreparationSession()
    for options in ({'sdrf_sources': None}, {}):
        with pytest.raises(MetadataSourceError):
            session.load(deps['ae_source'], MAPPINGS[0][0], **options)
    assert deps['ae_source'].load.call_count == 1


def test_fallback_uses_shared_http_budget_and_resource_profile(tmp_path):
    from tests.support.ae import fetcher, response, INFO
    from meta_standards_converter.sources.metadata import MAGETabMetadataSource, NativeMetadataSource
    from meta_standards_converter.sources.ena import ENASource
    from meta_standards_converter.sources.archive_support import ArchiveHTTP
    ae, calls = fetcher(tmp_path, lambda *args: response({'errorMessage': 'Study not accessible'}, 403))
    ena = NativeMetadataSource('ena', source=ENASource(http=ArchiveHTTP('ena', requester=ae.requester)))
    result = Converter(services={'ae_source': MAGETabMetadataSource(fetcher=ae), 'ena_source': ena}).convert(
        MAPPINGS[0][0], out_type='json', runtime=RuntimeOptions(metadata_max_requests=1))
    assert result.status == 'failed' and len(calls) == 1
    assert 'retrieval_budget_exhausted' in {d.code for d in result.items[0].diagnostics}


def test_empty_alias_retry_obeys_remaining_request_budget(tmp_path):
    from tests.support.ae import fetcher, response
    from meta_standards_converter.sources.metadata import MAGETabMetadataSource, NativeMetadataSource
    from meta_standards_converter.sources.ena import ENASource
    from meta_standards_converter.sources.archive_support import ArchiveHTTP
    def reply(url, kwargs):
        return response({'errorMessage': 'Study not accessible'}, 403) if '/biostudies/' in url else response([])
    ae, calls = fetcher(tmp_path, reply)
    ena = NativeMetadataSource('ena', source=ENASource(http=ArchiveHTTP('ena', requester=ae.requester)))
    item = Converter(services={'ae_source': MAGETabMetadataSource(fetcher=ae), 'ena_source': ena}).convert(
        MAPPINGS[0][0], out_type='json', runtime=RuntimeOptions(metadata_max_requests=2)).items[0]
    assert item.execution == 'failed' and len(calls) == 2
    assert any(d.code == 'retrieval_budget_exhausted' for d in item.diagnostics)


@pytest.mark.parametrize('error', [ValueError('bad parse'), RuntimeError('validation')])
def test_parsing_errors_never_fall_back(error):
    deps, _ = services(*MAPPINGS[0])
    deps['ae_source'].load.side_effect = error
    result = Converter(services=deps).convert(MAPPINGS[0][0], out_type='json')
    assert result.status == 'failed'
    deps['ena_source'].resolve_arrayexpress.assert_not_called()


@pytest.mark.parametrize('provider', ['ena', 'sra'])
def test_native_fallback_and_peer_activity_reaches_consumer_metrics(tmp_path, provider):
    from tests.support.ae import fetcher, response
    from meta_standards_converter.sources.metadata import NativeMetadataSource
    from meta_standards_converter.sources.archive_support import ArchiveHTTP
    source, _ = fetcher(tmp_path, lambda *args: response([]))
    native = NativeMetadataSource(provider)
    native.source.http = ArchiveHTTP(provider, requester=source.requester)
    native.source.http.get('https://www.ebi.ac.uk/ena/portal/api/search', fmt='json')
    assert native.metrics().provider_attempts == 1


@pytest.mark.parametrize('ae,ena,project', MAPPINGS)
@pytest.mark.parametrize('direct_ena,verbose', [(False, False), (True, False), (False, True)])
def test_curator_can_locate_partial_files_understand_loss_and_import_originals(ae, ena, project, direct_ena, verbose,
                                                                              tmp_path, capsys, monkeypatch):
    from meta_standards_converter.cli import convert
    deps, _ = services(ae, ena, project)
    monkeypatch.setattr(convert, 'Converter', lambda: Converter(services=deps))
    logfile = tmp_path / 'events.jsonl'
    args = [ena if direct_ena else ae, '--in-type', 'ena' if direct_ena else 'ae_accession',
            '--out-type', 'magetab', '--out', str(tmp_path / 'tables'), '--progress', 'off',
            '--no-peer-provider', '--no-expand-studies', '--report-json', '-',
            '--log-file', str(logfile), '--log-format', 'jsonl']
    assert convert.main(args + (['-v'] if verbose else [])) == 1
    streams = capsys.readouterr()
    item, = json.loads(streams.out)['items']
    for fragment in ('IDF', 'SDRF', 'BioStudies denied access', 'sample annotations', 'protocol descriptions',
                     f'ENA study {ena}', f'msc-convert {ae}.idf.txt --in-type magetab --sdrf-source {ae}.sdrf.txt',
                     *(path for path in item['artifacts'].values() if path.endswith('.txt'))):
        assert fragment in streams.err
    events = [json.loads(line) for line in logfile.read_text().splitlines()]
    outcome = next(d for d in item['diagnostics'] if d.get('archive_files', {}).get('ena_study') == ena)
    assert outcome['archive_files']['arrayexpress_accession'] == ae
    assert outcome['archive_files']['reason'] == 'source_inaccessible'
    assert any(e['attributes'].get('archive_files') == outcome['archive_files'] for e in events)
    assert any(d.get('provider') == 'biostudies' and d.get('http_status') == 403 for d in item['diagnostics'])
    assert all(d.get('provider') != 'ena' or d.get('http_status') != 403 for d in item['diagnostics'])
    assert all(e['attributes'].get('http_status') != 403 or e['attributes'].get('provider') != 'ena'
               for e in events)
    if not verbose:
        lead = streams.err.split('Technical details for support')[0]
        assert 'could not finish linked metadata' not in lead
        assert 'experiment type ambiguous experiment type' not in lead
    if verbose:
        assert 'HTTP 403' in streams.err and 'source_inaccessible' in streams.err


def test_accessible_link_reports_deposited_files_and_exports_their_metadata(tmp_path, capsys, monkeypatch):
    from meta_standards_converter.cli import convert
    from meta_standards_converter.miniml import MINiMLCodec
    from unittest.mock import Mock
    ae, ena, project = MAPPINGS[0]
    deps, data = services(ae, ena, project)
    from copy import deepcopy
    data = deepcopy(data)
    data['source'] = {'format': 'MAGE-TAB'}
    data['series']['title'] = 'Title from deposited IDF'
    deps['ae_source'].load = Mock(return_value=[MINiMLCodec().decode(data).package])
    monkeypatch.setattr(convert, 'Converter', lambda: Converter(services=deps))
    convert.main([ena, '--in-type', 'ena', '--out-type', 'magetab', '--out', str(tmp_path),
                  '--no-peer-provider', '--no-expand-studies', '--progress', 'off', '--report-json', '-'])
    streams = capsys.readouterr()
    item, = json.loads(streams.out)['items']
    assert item['validation'] == 'valid'
    assert 'deposited IDF and SDRF' in streams.err and ae in streams.err
    assert any(d.get('archive_files', {}).get('outcome') == 'deposited' for d in item['diagnostics'])
    assert 'Title from deposited IDF' in next(tmp_path.glob('*.idf.txt')).read_text()
    assert all(r['status'] == 'completed' for r in item['preparation'] if r['operation'] == 'linked_metadata')


def test_failed_ena_recovery_gives_a_local_import_without_claiming_files_were_written(tmp_path, capsys, monkeypatch):
    from meta_standards_converter.cli import convert
    ae, ena, project = MAPPINGS[0]
    deps, _ = services(ae, ena, project)
    deps['ena_source'].resolve_arrayexpress.side_effect = MetadataSourceError('fallback_unverified', ae, provider='ena')
    monkeypatch.setattr(convert, 'Converter', lambda: Converter(services=deps))
    assert convert.main([ae, '--out-type', 'magetab', '--out', str(tmp_path), '--progress', 'off',
                         '--report-json', '-']) == 1
    streams = capsys.readouterr()
    assert not json.loads(streams.out)['items'][0]['artifacts']
    assert 'no output produced' in streams.err and 'BioStudies denied access' in streams.err
    assert 'could not recover' in streams.err and f'msc-convert {ae}.idf.txt' in streams.err
    report = json.loads(streams.out)['items'][0]['diagnostics']
    assert all(d.get('provider') != 'ena' or 'http_status' not in d for d in report)


def test_ena_failure_keeps_its_own_http_status():
    ae, _, _ = MAPPINGS[0]
    deps, _ = services(*MAPPINGS[0])
    deps['ena_source'].resolve_arrayexpress.side_effect = MetadataSourceError(
        'provider_response_invalid', ae, provider='ena', http_status=503)
    item = Converter(services=deps).convert(ae, out_type='json').items[0]
    assert item.execution == 'failed'
    assert {(d.provider, d.http_status) for d in item.diagnostics if d.http_status} == {
        ('biostudies', 403), ('ena', 503)}


def test_empty_alias_discovery_is_explained_in_terminal_report_and_log(tmp_path, capsys, monkeypatch):
    from meta_standards_converter.cli import convert
    from meta_standards_converter.sources.ena import ENASource
    from unittest.mock import Mock
    ae, _, _ = MAPPINGS[1]
    deps, _ = services(*MAPPINGS[1])
    source = ENASource(http=Mock())
    source.search = Mock(return_value=[])
    deps['ena_source'].resolve_arrayexpress = source.resolve_arrayexpress
    monkeypatch.setattr(convert, 'Converter', lambda: Converter(services=deps))
    log = tmp_path / 'log.jsonl'
    assert convert.main([ae, '--out-type', 'magetab', '--out', str(tmp_path), '--progress', 'off',
                         '--report-json', '-', '--log-file', str(log), '--log-format', 'jsonl']) == 1
    streams = capsys.readouterr()
    assert '0 rows then 0 rows' in streams.err and 'no output produced' in streams.err
    report = json.loads(streams.out)['items'][0]['diagnostics']
    detail, = [d['archive_verification'] for d in report if d.get('archive_verification')]
    assert detail == {'search_rows': [0, 0], 'exact_candidates': 0,
                      'verified_studies': 0, 'reasons': {'no_search_results': 1}}
    assert any(json.loads(s)['attributes'].get('archive_verification') == detail for s in log.read_text().splitlines())


def test_older_saved_fallback_status_belongs_to_original_archive(tmp_path):
    ae, ena, _ = MAPPINGS[0]
    _, data = services(*MAPPINGS[0])
    data['extensions'] = {'insdc': {'version': '1.0', 'records': [
        {'provider': 'ena', 'kind': 'source_fallback', 'accession': ae, 'metadata': {
            'requested_accession': ae, 'source': 'ena', 'study': ena,
            'reason': 'source_inaccessible', 'http_status': 403, 'complete': False}}]}}
    path = tmp_path / 'legacy.json'
    path.write_text(json.dumps(data))
    item = Converter().convert(path, out_type='magetab',
        preparation=PreparationPolicy(enrichment='off', expand_studies=False)).items[0]
    assert (item.execution, item.completeness) == ('succeeded', 'partial')
    denial, = [d for d in item.diagnostics if d.http_status == 403]
    assert denial.provider == 'biostudies' and denial.location == ae
    assert 'saved' in denial.message.casefold()
    assert any(d.provider == 'ena' and d.code == 'source_fallback' and d.http_status is None for d in item.diagnostics)


def test_unmatched_linked_deposit_names_the_originals_and_reason_without_claiming_use(tmp_path, capsys, monkeypatch):
    from meta_standards_converter.cli import convert
    from unittest.mock import Mock
    from meta_standards_converter.miniml import MINiMLCodec
    ae, ena, project = MAPPINGS[0]
    deps, _ = services(ae, ena, project)
    _, other = services(*MAPPINGS[1])
    deps['ae_source'].load = Mock(return_value=[MINiMLCodec().decode(other).package])
    monkeypatch.setattr(convert, 'Converter', lambda: Converter(services=deps))
    assert convert.main([ena, '--in-type', 'ena', '--out-type', 'magetab', '--out', str(tmp_path),
                         '--no-peer-provider', '--no-expand-studies', '--progress', 'off', '--report-json', '-']) == 1
    streams = capsys.readouterr()
    assert 'could not match' in streams.err and ae in streams.err and ena in streams.err
    assert 'MSC used the deposited IDF' not in streams.err
    issues = json.loads(streams.out)['items'][0]['diagnostics']
    assert any(d.get('archive_files', {}).get('reason') == 'study_identity_unresolved' for d in issues)


def test_older_partial_evidence_with_no_accessions_still_exports(tmp_path):
    _, data = services(*MAPPINGS[0])
    data['extensions'] = {'insdc': {'version': '2.0', 'records': [
        {'provider': 'ena', 'kind': 'source_fallback', 'metadata': {'complete': False}}]}}
    source = tmp_path / 'old.json'
    source.write_text(json.dumps(data))
    item, = Converter().convert(source, out_type='magetab', outdir=tmp_path / 'out',
        preparation=PreparationPolicy(enrichment='off', expand_studies=False)).items
    assert (item.execution, item.validation, item.completeness) == ('succeeded', 'valid', 'partial')
    warning = next(d for d in item.diagnostics if d.code == 'source_fallback')
    assert not warning.archive_files and 'None' not in warning.message
