# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Curator-facing diagnostics survive the public converter and command boundaries."""

import json

import pytest

from meta_standards_converter.cli import convert
from meta_standards_converter.converters import Converter
from meta_standards_converter.diagnostics import diagnose
from meta_standards_converter.magetab.validation import MAGETabValidationError, validate_magetab
from meta_standards_converter.sources.ena import ENASource
from meta_standards_converter.sources.sra import SRASource
from tests.magetab.test_required_protocols import package as protocol_package
from tests.support.conversion import FailingSource, package


def run(source, folder, *flags):
    return convert.main(
        [
            str(source),
            '--out-type',
            'magetab',
            '--out',
            str(folder),
            '--enrichment',
            'off',
            '--no-expand-studies',
            '--progress',
            'off',
            '--report-json',
            '-',
            *flags,
        ]
    )


@pytest.mark.parametrize(
    'accession,provider', [('SRP99999', 'sra'), ('SRR99999', 'sra'), ('DRR99999', 'ena')]
)
def test_successful_empty_search(accession, provider, tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(SRASource, 'search', lambda *args, **kw: ([], []))
    monkeypatch.setattr(SRASource, '_supplement', lambda self, records, *args, **kwargs: records)
    monkeypatch.setattr(ENASource, 'search', lambda *args: [])
    assert run(accession, tmp_path) == 1
    streams = capsys.readouterr()
    (item,) = json.loads(streams.out)['items']
    finding = next(d for d in item['diagnostics'] if d['code'] == 'source_no_public_records')
    assert (finding['provider'], finding['location']) == (provider, accession)
    assert 'release' in finding['action'].lower()
    assert 'no output produced' in streams.err and not list(tmp_path.glob('*.txt'))
    assert streams.err.index('Conversion: failed') < streams.err.index('Technical details for support')


def test_generated_validation_explains_the_cell():
    with pytest.raises(MAGETabValidationError) as caught:
        validate_magetab([['SDRF File', [['Source Name', 'Protocol REF'], ['S1', 'P-unlisted']]]])
    d = diagnose(caught.value, stage='conversion').to_dict()
    assert d['code'] == 'projection_invalid'
    assert {k: d['validation_detail'][k] for k in ('document', 'row', 'column', 'field')} == {
        'document': 'SDRF',
        'row': 2,
        'column': 2,
        'field': 'Protocol REF',
    }
    assert 'row 2' in d['message'] and 'support' in d['action'].lower()


def test_protocol_review_is_scoped_to_each_export(tmp_path, capsys):
    studies = []
    for index in (1, 2):
        data = protocol_package()
        data['series']['iid'] = f'E-MTAB-{index}'
        data['series']['assay_paths'][0]['steps'] = [{'kind': 'source', 'name': 'S1', 'sample_ref': 'S1'}]
        studies.append(data)
    path = tmp_path / 'studies.json'
    path.write_text(json.dumps(studies))
    assert run(path, tmp_path / 'out') == 0
    streams = capsys.readouterr()
    (item,) = json.loads(streams.out)['items']
    findings = [d for d in item['diagnostics'] if d['code'] == 'protocol_unlinked']
    assert {(d['dataset_id'], d['package_index']) for d in findings} == {('E-MTAB-1', 0), ('E-MTAB-2', 0)}
    assert all('S1' in d['message'] and d['action'] for d in findings)
    assert 'Protocol REF' in streams.err and len(list((tmp_path / 'out').glob('*.txt'))) == 4


@pytest.mark.parametrize('flags', [[], ['-v'], ['-vv']])
def test_support_trace_follows_summary_once(flags, tmp_path, capsys, monkeypatch):
    monkeypatch.setattr(
        convert, 'Converter', lambda: Converter(handlers=[FailingSource(ValueError('private-canary'))])
    )
    assert run('GSE1', tmp_path, *flags) == 1
    streams = capsys.readouterr()
    assert 'private-canary' not in streams.err + streams.out
    top, appendix = streams.err.split('Technical details for support')
    assert 'Conversion: failed' in top and 'FailingSource' not in top and 'internal_failure' not in top
    finding = json.loads(streams.out)['items'][0]['diagnostics'][-1]
    assert appendix.count(finding['correlation_id']) == 1
    assert 'ValueError' in appendix and 'tests.support.conversion' in appendix


def test_receipt_outcomes_and_mixed_batch(tmp_path, capsys):
    source = tmp_path / 'study.json'
    source.write_text(json.dumps(package()))
    assert run(source, tmp_path / 'first') == 0
    streams = capsys.readouterr()
    assert 'prior_review_unknown' in streams.err
    source.with_name('study.json.msc-receipt').write_text('{}')
    assert run(source, tmp_path / 'second') == 1
    streams = capsys.readouterr()
    (item,) = json.loads(streams.out)['items']
    assert item['diagnostics'][-1]['code'] == 'invalid_receipt'
    assert 'study.json.msc-receipt' in streams.err and not item['artifacts']


def test_default_curator_summary_for_missing_paper(tmp_path, capsys):
    source = tmp_path / 'study.json'
    source.write_text(json.dumps(package()))
    assert run(source, tmp_path / 'out') == 0
    streams = capsys.readouterr()
    assert 'citation missing' in streams.err and 'Check the source' in streams.err
    assert json.loads(streams.out)['status'] == 'complete'


def test_incomplete_reads_report_the_run(tmp_path, capsys):
    from tests.archive.files.test_primary_aliases import read_sets

    data = read_sets(('1',), ('1',))
    data.update(miniml_schema_version='3.1')
    data['series']['iid'] = 'SRP123'
    for path in data['series']['assay_paths']:
        path['steps'][-2]['comments'] = [{'name': 'LIBRARY_LAYOUT', 'value': 'PAIRED'}]
    source = tmp_path / 'source.json'
    source.write_text(json.dumps(data))
    run(source, tmp_path / 'out')
    streams = capsys.readouterr()
    (item,) = json.loads(streams.out)['items']
    d = next(d for d in item['diagnostics'] if d['code'] == 'read_set_incomplete')
    assert d['dataset_id'] == 'SRP123' and 'SRR1' in streams.err and d['action']


def test_skip_and_report_failure_keep_artifact_paths(tmp_path, monkeypatch, capsys):
    source = tmp_path / 'study.json'
    source.write_text(json.dumps(package()))
    report = tmp_path / 'report.json'

    def fail_report(*args, **kwargs):
        raise OSError('private-report')

    monkeypatch.setattr(convert, 'atomic_write', fail_report)
    assert (
        convert.main(
            [
                str(source),
                str(source),
                '--out-type',
                'magetab',
                '--out',
                str(tmp_path / 'out'),
                '--enrichment',
                'off',
                '--no-expand-studies',
                '--report-json',
                str(report),
            ]
        )
        == 1
    )
    stderr = capsys.readouterr().err
    assert 'duplicate input' in stderr.lower() and 'report.json' in stderr
    before, after = stderr.split('Technical details for support')
    assert 'Conversion:' in before and '.sdrf.txt' in before
    assert 'report.json' in after and 'private-report' not in stderr


def test_imported_unmapped_idf_annotation_is_reported(tmp_path, capsys):
    (tmp_path / 'study.idf.txt').write_text(
        'Comment[ArrayExpressAccession]\tE-MTAB-123\nCurator local field\tvalue\nSDRF File\tstudy.sdrf.txt\n'
    )
    (tmp_path / 'study.sdrf.txt').write_text('Source Name\tSample Name\nS1\tS1\n')
    run(tmp_path / 'study.idf.txt', tmp_path / 'out')
    streams = capsys.readouterr()
    (item,) = json.loads(streams.out)['items']
    assert any(
        d['code'] == 'import_annotation' and 'Curator local field' in d['message']
        for d in item['diagnostics']
    )


def test_long_wait_is_announced_once_without_changing_delays(capsys, tmp_path):
    from argparse import Namespace
    from meta_standards_converter.cli.common import configure_logging
    from meta_standards_converter.cli.logging_output import cli_entrypoint
    from meta_standards_converter.conversion_logging import operation, labels
    from meta_standards_converter.helpers.request_helper import RateLimitedRequester

    delays = []
    requester = RateLimitedRequester(service='ena')
    requester._sleep = delays.append

    @cli_entrypoint
    def command():
        configure_logging(Namespace(quiet=False, verbose=0, log_file=None, progress='plain'))
        with operation('test', heartbeat=False), labels(item_id='study'):
            for seconds in (1, 31, 40):
                requester._cancellable_sleep(seconds)
        return 0

    assert command() == 0 and delays == [1, 31, 40]
    stderr = capsys.readouterr().err
    assert stderr.lower().count('waiting for ena') == 1
    assert 'automatically' in stderr


def test_all_expression_groups_retain_their_causes(tmp_path):
    from meta_standards_converter.converters import PreparationPolicy

    result = Converter().convert(
        [package(), package('GSE2', 'GSM2')],
        out_type='h5ad',
        outdir=tmp_path,
        preparation=PreparationPolicy(enrichment='off', expand_studies=False),
    )
    (item,) = result.items
    assert item.status == 'failed'
    assert item.diagnostics[-1].code == 'expression_no_output'
    assert {d.dataset_id for d in item.diagnostics if d.code == 'sample_binding_required'} == {
        'GSE1',
        'GSE2',
    }


def test_input_document_with_no_study_identifier(tmp_path, capsys):
    (tmp_path / 'local.idf.txt').write_text('Investigation Title\tMy study\nSDRF File\tlocal.sdrf.txt\n')
    (tmp_path / 'local.sdrf.txt').write_text('Source Name\nS1\n')
    assert run(tmp_path / 'local.idf.txt', tmp_path / 'out') == 1
    (item,) = json.loads(capsys.readouterr().out)['items']
    d = item['diagnostics'][-1]
    assert d['code'] == 'invalid_metadata' and d['validation_detail']['origin'] == 'input'


def test_error_before_logging_starts_has_terminal_support(capsys, monkeypatch, tmp_path):
    def fail_parser(*args, **kwargs):
        raise RuntimeError('private-startup')

    monkeypatch.setattr(convert, '_parser', fail_parser)
    assert run('GSE1', tmp_path) == 1
    out = capsys.readouterr()
    readable, support = out.err.split('Technical details for support')
    assert 'Conversion: failed' in readable and 'RuntimeError' in support
    assert 'private-startup' not in out.err and out.out == ''


def test_archive_denial_and_malformed_reply_are_not_clean_searches(tmp_path, monkeypatch, capsys):
    import requests
    from meta_standards_converter.sources.archive_support import ArchiveHTTP
    from meta_standards_converter.sources.errors import MetadataSourceError

    for name, failure, expected in [
        ('unavailable', requests.Timeout(), 'provider_transport_failure'),
        (
            'denied',
            MetadataSourceError('source_inaccessible', 'DRR9999', provider='ena', http_status=403),
            'source_inaccessible',
        ),
        ('bad', {'unexpected': True}, 'provider_response_invalid'),
    ]:

        def fetch(*args, **kwargs):
            if isinstance(failure, Exception):
                raise failure
            return failure

        monkeypatch.setattr(ArchiveHTTP, 'get', fetch)
        assert run('DRR9999', tmp_path / name) == 1
        streams = capsys.readouterr()
        (item,) = json.loads(streams.out)['items']
        codes = {d['code'] for d in item['diagnostics']}
        assert expected in codes and 'source_no_public_records' not in codes
        assert 'no output produced' in streams.err


@pytest.mark.parametrize('provider,accession', [('sra', 'SRR9999'), ('ena', 'DRR9999')])
def test_named_commands_share_empty_search_diagnosis(provider, accession, tmp_path, monkeypatch, capsys):
    from meta_standards_converter.cli import ena2json, sra2json

    monkeypatch.setattr(SRASource, 'search', lambda *args, **kw: ([], []))
    monkeypatch.setattr(ENASource, 'search', lambda *args: [])
    command = sra2json if provider == 'sra' else ena2json
    assert command.main([accession, '--out', str(tmp_path), '--progress', 'off']) == 1
    err = capsys.readouterr().err
    assert 'source_no_public_records' in err and accession in err and 'public release' in err
    assert 'no output produced' in err and not list(tmp_path.glob('*.json'))


def test_retry_after_appears_in_curator_advice(tmp_path, monkeypatch, capsys):
    import requests
    from meta_standards_converter.sources.archive_support import ArchiveHTTP

    error = requests.Timeout()
    error.retry_at = 1893456000

    def timeout(*args, **kwargs):
        raise error

    monkeypatch.setattr(ArchiveHTTP, 'get', timeout)
    assert run('DRR9999', tmp_path) == 1
    streams = capsys.readouterr()
    human, support = streams.err.split('Technical details for support')
    assert '2030-01-01' in human and 'retry' in human.lower()
    assert 'retry_at=' in support
    assert json.loads(streams.out)['items'][0]['retry_at'] == 1893456000


def test_unmatched_requested_replacement_keeps_original(tmp_path, capsys):
    profile = {'schema_version': '1.0', 'replacements': {'disease': ['sample_disease_name']}}
    data = package()
    path = tmp_path / 'study.json'
    path.write_text(json.dumps(data))
    assert run(path, tmp_path / 'out', '--replacement-profile', json.dumps(profile)) == 0
    streams = capsys.readouterr()
    (item,) = json.loads(streams.out)['items']
    conditions = [d for d in item['diagnostics'] if d['code'] == 'replacement_unapplied']
    assert conditions and all(d['dataset_id'] == 'GSE1' and d['action'] for d in conditions)
    assert 'disease' in streams.err and json.loads(path.read_text()) == data


def test_interruption_lists_unattempted_batch_inputs(tmp_path, capsys, monkeypatch):
    monkeypatch.setattr(
        convert, 'Converter', lambda: Converter(handlers=[FailingSource(KeyboardInterrupt())])
    )
    with pytest.raises(KeyboardInterrupt):
        convert.main(['GSE1', 'GSE2', '--out-type', 'json', '--out', str(tmp_path)])
    err = capsys.readouterr().err
    assert 'GSE1 — interrupted' in err and 'GSE2 — unattempted' in err
    assert not list(tmp_path.glob('*.json'))


def test_recognisable_but_mistyped_accession_is_identified_offline(tmp_path, capsys):
    assert run('SRP22X', tmp_path) == 1
    streams = capsys.readouterr()
    (item,) = json.loads(streams.out)['items']
    assert item['diagnostics'][-1]['code'] == 'invalid_accession'
    assert 'SRP22X' in streams.err and not item['artifacts']


def test_report_preflight_names_path_and_failure(tmp_path, capsys):
    report = tmp_path / 'existing-report.json'
    report.write_text('previous contents')
    with pytest.raises(SystemExit) as result:
        convert.main(
            ['GSE1', '--out-type', 'json', '--out', str(tmp_path / 'out'), '--report-json', str(report)]
        )
    assert result.value.code == 2
    human, support = capsys.readouterr().err.split('Technical details for support')
    assert report.name in human and 'files' in human and report.name in support
    assert report.read_text() == 'previous contents' and not (tmp_path / 'out').exists()


@pytest.mark.parametrize('provider,accession', [('ena', 'PRJEB9999'), ('sra', 'PRJNA9999')])
def test_verified_umbrella_with_zero_children(provider, accession, tmp_path, capsys, monkeypatch):
    from xml.etree.ElementTree import fromstring

    if provider == 'sra':
        monkeypatch.setattr(
            SRASource, 'project_xml', lambda *args: fromstring('<Project><ProjectTypeTopAdmin/></Project>')
        )
        monkeypatch.setattr(SRASource, 'links', lambda *args: [])
    else:
        monkeypatch.setattr(
            ENASource, 'verified_xml', lambda *args: fromstring('<PROJECT><UMBRELLA_PROJECT/></PROJECT>')
        )
    assert run(accession, tmp_path) == 1
    (item,) = json.loads(capsys.readouterr().out)['items']
    assert item['diagnostics'][-1]['code'] == 'source_no_public_records'
    assert item['diagnostics'][-1]['location'] == accession


def test_incompatible_saved_packages_get_an_input_error(tmp_path, capsys):
    path = tmp_path / 'obsolete.json'
    path.write_text(json.dumps({'harmonization_overrides': {}, 'miniml_json': []}))
    assert run(path, tmp_path / 'out') == 1
    streams = capsys.readouterr()
    (item,) = json.loads(streams.out)['items']
    assert item['diagnostics'][-1]['code'] == 'invalid_metadata'
    assert '--replacement-profile-file' in streams.err and not item['artifacts']


@pytest.mark.parametrize("with_sample", [True, False])
def test_study_with_verified_metadata_but_no_runs_stays_partial(with_sample, tmp_path, monkeypatch, capsys):
    from xml.etree import ElementTree
    from meta_standards_converter.sources.archive_support import Resolution, StudyRecords, StudySeed

    seed = StudySeed('ERP1', 'PRJEB1')
    documents = [
        ElementTree.fromstring(
            '<STUDY_SET><STUDY accession="ERP1"><DESCRIPTOR><STUDY_TITLE>Verified study</STUDY_TITLE></DESCRIPTOR></STUDY></STUDY_SET>'
        )
    ]
    if with_sample:
        documents.append(
            ElementTree.fromstring(
                '<SAMPLE_SET><SAMPLE accession="ERS1"><SAMPLE_NAME><SCIENTIFIC_NAME>Homo sapiens</SCIENTIFIC_NAME></SAMPLE_NAME></SAMPLE></SAMPLE_SET>'
            )
        )
    monkeypatch.setattr(ENASource, 'resolve', lambda *_: Resolution(studies=[seed]))
    monkeypatch.setattr(
        ENASource,
        'fetch',
        lambda *args, **kw: StudyRecords(seed, xml=documents, issues=['ERP1: no public run records']),
    )
    rc = convert.main(
        [
            'ERP1',
            '--out-type',
            'json',
            '--out',
            str(tmp_path),
            '--enrichment',
            'off',
            '--no-expand-studies',
            '--report-json',
            '-',
        ]
    )
    streams = capsys.readouterr()
    (item,) = json.loads(streams.out)['items']
    assert rc == 1 and bool(item['artifacts']) == with_sample
    assert item['status'] == ('partial' if with_sample else 'failed')
    assert 'no public run records' in streams.err and 'source_no_public_records' not in streams.err


def test_two_packages_for_one_study_keep_both_review_locations():
    from meta_standards_converter.converters import PreparationPolicy

    study = protocol_package()
    study['series']['assay_paths'][0]['steps'] = [{'kind': 'source', 'name': 'S1', 'sample_ref': 'S1'}]
    second = json.loads(json.dumps(study).replace('"S1"', '"S2"'))
    result = Converter().convert(
        [study, second],
        out_type='magetab',
        preparation=PreparationPolicy(enrichment='off', expand_studies=False),
    )
    (item,) = result.items
    findings = [d.to_dict() for d in item.diagnostics if d.code == 'protocol_unlinked']
    assert {d.get('package_index') for d in findings} == {0, 1}


def test_magetab_file_destination_recommends_the_folder_option(tmp_path, capsys):
    source = tmp_path / "study.json"
    source.write_text(json.dumps(package()))
    with pytest.raises(SystemExit):
        convert.main([str(source), "--out-type", "magetab", "--outfile", str(tmp_path / "study.txt")])
    last = capsys.readouterr().err.splitlines()[-1]
    assert "IDF" in last and "SDRF" in last and "--out " in last
    assert not (tmp_path / "study.txt").exists()


def test_two_equally_complete_fastq_sets_identify_the_run(tmp_path, capsys):
    from tests.archive.files.test_primary_aliases import read_sets

    data = read_sets()
    data.update(miniml_schema_version="3.1")
    data["series"]["iid"] = "SRP123"
    for path in data["series"]["assay_paths"]:
        for comment in path["steps"][-1]["comments"]:
            if comment["name"] == "ROLE":
                comment["value"] = "ORIGINAL"
    source = tmp_path / "reads.json"
    source.write_text(json.dumps(data))
    assert run(source, tmp_path / "out") == 0
    streams = capsys.readouterr()
    item, = json.loads(streams.out)["items"]
    findings = [d for d in item["diagnostics"] if d["code"] == "read_set_ambiguous"]
    assert {(d["dataset_id"], d["location"]) for d in findings} == {("SRP123", "SRR1")}
    assert "Compare the separate file lists" in streams.err and "SRR1" in streams.err
