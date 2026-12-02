# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
import csv
from copy import deepcopy
from pathlib import Path

import pytest

from tests.support.magetab import comments, file, projected


def read_sets(generated=('1', '2'), original=('1', '2'), alias='SAMN1'):
    sample = {'iid': 'SRS1', 'accession': [{'value': 'SAMN1'}]}
    paths = []
    for repository, indices in [('ENA', generated), ('SRA', original)]:
        for index in indices:
            source = {'kind': 'source', 'name': 'SRS1', 'sample_ref': 'SRS1'}
            if repository == 'SRA':
                source['comments'] = [{'name': 'SRA source name', 'value': alias}]
            generated_file = repository == 'ENA'
            uri = ('ftp://reads/' if generated_file else 's3://original/') + index + '.fastq.gz'
            raw = file(uri, ROLE='GENERATED_FILE' if generated_file else 'ORIGINAL',
                       READ_INDEX=index, MD5=('a' if generated_file else 'b') * 32)
            raw['link']['repository'] = repository
            paths.append({'steps': [source, {'kind': 'assay', 'name': 'SRX1'},
                                    {'kind': 'scan', 'name': 'SRR1'}, raw]})
    return {'source': {'format': 'SRA'}, 'sample': [sample], 'series': {'assay_paths': paths}}


@pytest.mark.parametrize(('generated', 'original', 'prefix'), [
    (('1', '2'), ('1', '2'), 'ftp://reads/'),
    (('1',), ('1', '2'), 's3://original/'),
    (('1', '2'), ('1', '2', 'I1'), 's3://original/'),
])
def test_only_verified_complete_read_set_is_primary(generated, original, prefix):
    paths = projected(read_sets(generated, original))
    expected = generated if prefix.startswith('ftp:') else original
    assert sorted(v for p in paths for k, v in comments(p) if k == 'FASTQ_URI') == [
        prefix + i + '.fastq.gz' for i in sorted(expected)]
    assert all(('SRA source name', 'SAMN1') in comments(p) for p in paths)
    assert all(('FASTQ_MD5', ('a' if prefix.startswith('ftp:') else 'b') * 32)
               in comments(p) for p in paths)


def test_unverified_alias_and_distinct_workflow_stay_separate():
    assert len(projected(read_sets(alias='SAMN999'))) == 4
    data = read_sets()
    branch = deepcopy(data['series']['assay_paths'][-1])
    branch['steps'][0]['description'] = 'different material preparation'
    data['series']['assay_paths'].append(branch)
    assert len(projected(data)) == 3


def test_incomplete_paired_inventories_and_distinct_lanes_are_not_certified(caplog):
    data = read_sets(('1',), ('1',))
    for path in data['series']['assay_paths']:
        path['steps'][-2]['comments'] = [{'name': 'LIBRARY_LAYOUT', 'value': 'PAIRED'}]
    assert len(projected(data)) == 2
    assert 'No complete primary read set' in caplog.text
    data = read_sets(('1',), ('1',))
    for lane, path in enumerate(data['series']['assay_paths'], 1):
        path['steps'][-1]['comments'].append({'name': 'LANE', 'value': str(lane)})
    assert len(projected(data)) == 2


def test_extra_unlabelled_read_prevents_a_smaller_primary_set():
    data = read_sets(('1',), ('1', 'other'))
    for path in data['series']['assay_paths']:
        raw = path['steps'][-1]
        raw['comments'] = [c for c in raw['comments'] if c['name'] not in {'READ_INDEX', 'MD5'}]
    reads = [v for path in projected(data) for k, v in comments(path) if k == 'FASTQ_URI']
    assert 's3://original/other.fastq.gz' in reads


def test_unlabelled_single_file_is_ambiguous_in_competing_paired_native_sets(caplog):
    data = read_sets(('thing',), ('other',))
    for path in data['series']['assay_paths']:
        path['steps'][1]['comments'] = [{'name': 'LIBRARY_LAYOUT', 'value': 'PAIRED'}]
        raw = path['steps'][-1]
        raw['comments'] = [c for c in raw['comments'] if c['name'] != 'READ_INDEX']
    assert len(projected(data)) == 2
    assert 'No complete primary read set' in caplog.text


def test_srp224376_matches_every_run_and_primary_uri_in_the_ena_manifest():
    manifest = Path(__file__).resolve().parents[2] / 'fixtures/edge_cases/curator-feedback/SRP224376-reads.tsv'
    samples, paths, expected = {}, [], set()
    with manifest.open() as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            sample, biosample, run = row['sample'], row['biosample'], row['run']
            samples[sample] = {'iid': sample, 'accession': [{'value': biosample}]}
            ftp = row['ena_fastq_ftp'].split(';')
            expected.update((run, url) for url in ftp)
            for repository, role, urls in [('ENA', 'GENERATED_FILE', ftp),
                                           ('SRA', 'Original', row['sra_original_uri'].split(';'))]:
                for url in urls:
                    source = {'kind': 'source', 'name': sample, 'sample_ref': sample}
                    if repository == 'ENA':
                        source['comments'] = [{'name': 'ENA source name', 'value': biosample}]
                    assay = {'kind': 'assay', 'name': row['experiment'], 'comments': [
                        {'name': 'LIBRARY_LAYOUT', 'value': row['library_layout']}]}
                    raw = file(url, ROLE=role)
                    raw['link']['repository'] = repository
                    paths.append({'steps': [source, assay, {'kind': 'scan', 'name': run}, raw]})
    data = {'source': {'format': 'SRA'}, 'sample': list(samples.values()), 'series': {'assay_paths': paths}}
    actual = [(next(s['name'] for s in p['steps'] if s['kind'] == 'scan'), uri)
              for p in projected(data) for name, uri in comments(p) if name == 'FASTQ_URI']
    assert len({run for run, _ in actual}) == 96
    assert len(actual) == len(expected) == 144
    assert set(actual) == expected
