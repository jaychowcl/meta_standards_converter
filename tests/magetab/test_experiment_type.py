# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""ArrayExpress experiment types use evidence belonging to each library."""
from copy import deepcopy
import xml.etree.ElementTree as ET

import pytest

from meta_standards_converter.metadata.curation import assess_curation
from meta_standards_converter.miniml.insdc_support import library
from tests.support.conversion import package
from tests.support.magetab import render


def study(*runs):
    data = package('SRP1', 'SRS1')
    data['source'] = {'format': 'SRA'}
    data['series']['iid'] = 'SRP1'
    data['database'][0]['iid'] = 'GEO'
    data['sample'][0].update(type='SRA', sra_run=[dict(run, run=f'SRR{i + 1}') for i, run in enumerate(runs)])
    return data


def old_record(experiment, name):
    descriptor = {'tag': 'LIBRARY_DESCRIPTOR', 'children': [{'tag': 'LIBRARY_NAME', 'text': name}]}
    return {'provider': 'sra', 'kind': 'EXPERIMENT', 'accession': experiment, 'metadata': {
        'tag': 'EXPERIMENT', 'attributes': {'accession': experiment},
        'children': [{'tag': 'DESIGN', 'children': [descriptor]}]}}


def types(data):
    return next((r[1:] for r in render(data) if r[0] == 'Comment[AEExperimentType]'), [])


def test_native_reader_keeps_the_experiment_library_name():
    root = ET.fromstring('<EXPERIMENT><DESIGN><LIBRARY_DESCRIPTOR><LIBRARY_NAME>48_FC_04C_mRNAs</LIBRARY_NAME>'
                         '</LIBRARY_DESCRIPTOR></DESIGN></EXPERIMENT>')
    assert library(root)['library_name'] == '48_FC_04C_mRNAs'


@pytest.mark.parametrize('legacy', [False, True])
def test_mixed_libraries_write_each_supported_type_once(legacy):
    runs = [{'experiment': 'SRX2', 'library_strategy': 'ncRNA-Seq', 'library_name': '96_FC_01C_04_ncRNAs'},
            {'experiment': 'SRX1', 'library_strategy': 'RNA-Seq', 'library_name': '48_FC_04C_mRNAs'}]
    data = study(*runs, runs[1])
    if legacy:
        records = [old_record(r['experiment'], r.pop('library_name')) for r in data['sample'][0]['sra_run']]
        records += [old_record('SRX3', 'total RNA'), deepcopy(records[0])]
        data['extensions'] = {'insdc': {'version': '2.0', 'records': records}}
    assert types(data) == ['RNA-seq of coding RNA', 'RNA-seq of non coding RNA']


def test_conflicting_same_library_evidence_is_reported_and_deposited_value_wins():
    data = study({'experiment': 'SRX1', 'library_strategy': 'ncRNA-Seq', 'library_name': 'example_mRNAs'})
    assert not types(data)
    issues = assess_curation(data, dataset_id='SRP1')
    assert any(d.curation.entity_id == 'SRX1' and d.curation.reason == 'ambiguous_experiment_type' for d in issues)
    data['series']['comments'] = [{'name': 'AEExperimentType', 'value': 'deposited type'},
                                  {'name': 'AEExperiment', 'value': 'legacy value'}]
    assert types(data) == ['deposited type']
    assert ['Comment[AEExperiment]', 'legacy value'] in render(data)


@pytest.mark.parametrize('strategy,name,expected', [
    ('RNA-Seq', 'RNA library 01', []), ('RNA-Seq', 'total RNA', ['RNA-seq of total RNA']),
    ('WGS', '', ['DNA-seq']), ('ChIP-Seq', '', ['ChIP-seq']), ('RIP-Seq', '', ['RIP-seq']),
    ('ATAC-seq', '', ['ATAC-seq']), ('Bisulfite-Seq', '', ['Bisulfite-seq'])])
def test_strategy_or_explicit_rna_class_is_required(strategy, name, expected):
    assert types(study({'experiment': 'SRX1', 'library_strategy': strategy, 'library_name': name})) == expected


def test_other_experiment_cannot_supply_an_rna_class():
    data = study({'experiment': 'SRX1', 'library_strategy': 'RNA-Seq'})
    data['extensions'] = {'insdc': {'version': '2.0', 'records': [old_record('SRX2', 'mRNAs')]}}
    assert not types(data)


def test_blank_deposited_type_allows_library_evidence_and_preserves_other_comments():
    data = study({'experiment': 'SRX1', 'library_name': 'batch_mRNAs', 'library_strategy': 'RNA-Seq'})
    data['series']['comments'] = [{'name': 'AEExperimentType', 'value': ''},
                                  {'name': 'AEExperiment', 'value': 'authored'}]
    assert types(data) == ['RNA-seq of coding RNA']
    assert ['Comment[AEExperiment]', 'authored'] in render(data)


def test_only_trusted_matched_archive_descriptors_supply_library_names():
    data = study({'experiment': 'SRX1', 'library_strategy': 'RNA-Seq'})
    foreign = dict(old_record('SRX1', 'mRNAs'), provider='unrelated')
    wrong = old_record('SRX1', 'mRNAs')
    wrong['metadata']['attributes']['accession'] = 'SRX3'
    data['extensions'] = {'insdc': {'version': '2.0', 'records': [foreign, wrong]}}
    assert not types(data)


def test_single_cell_rna_source_supplies_a_specific_type_for_its_own_library():
    data = study({'experiment': 'SRX1', 'library_strategy': 'RNA-Seq', 'library_name': 'mRNAs'},
                 {'experiment': 'SRX2', 'library_strategy': 'RNA-Seq',
                  'library_source': 'TRANSCRIPTOMIC SINGLE CELL'})
    assert types(data) == ['RNA-seq of coding RNA', 'RNA-seq of coding RNA from single cells']


def test_scoped_rna_assessment_agrees_with_single_cell_idf():
    data = study({'experiment': 'SRX1', 'library_strategy': 'RNA-Seq'})
    data['sample'][0].update(title='single-cell RNA sequencing', library_strategy='RNA-Seq')
    assert types(data) == ['RNA-seq of coding RNA from single cells']
    assert not any(d.curation.reason == 'ambiguous_experiment_type' for d in assess_curation(data, dataset_id='SRP1'))


def test_bulk_and_single_cell_sample_titles_apply_to_their_own_experiments():
    data = study({'experiment': 'SRX1', 'library_strategy': 'RNA-Seq', 'library_name': 'mRNAs'})
    sample = data['sample'][0]
    sample['title'] = 'bulk RNA sequencing'
    single = deepcopy(sample)
    single.update(iid='SRS2', title='single-cell RNA sequencing')
    single['sra_run'][0].update(experiment='SRX2', run='SRR2', library_name='library 2')
    data['sample'].append(single)
    assert types(data) == ['RNA-seq of coding RNA', 'RNA-seq of coding RNA from single cells']
    assert not any(d.curation.reason == 'ambiguous_experiment_type' for d in assess_curation(data, dataset_id='SRP1'))


def test_legacy_descriptor_can_supply_the_library_strategy():
    data = study({'experiment': 'SRX1'})
    record = old_record('SRX1', 'example_mRNAs')
    record['metadata']['children'][0]['children'][0]['children'].append({'tag': 'LIBRARY_STRATEGY', 'text': 'RNA-Seq'})
    data['extensions'] = {'insdc': {'version': '2.0', 'records': [record]}}
    assert types(data) == ['RNA-seq of coding RNA']
    data['sample'][0]['sra_run'][0]['library_strategy'] = 'WGS'
    assert not types(data)
    assert any(d.curation.reason == 'ambiguous_experiment_type' for d in assess_curation(data, dataset_id='SRP1'))


def test_array_expression_declaration_supplies_array_type():
    data = study()
    data['series']['type'] = [{'value': 'Expression profiling by array'}]
    assert types(data) == ['transcription profiling by array']
