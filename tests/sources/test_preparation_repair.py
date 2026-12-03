# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
from copy import deepcopy
from unittest.mock import Mock
import pytest
from meta_standards_converter.converters.unified.repair import requests_for, apply_operation

ISSUE = {'reason':'provider_transport_failure','operation':'run_inventory',
         'error':{'provider':'sra','retry_category':'retryable','correlation_id':'failure'}}
RECORD = {'operation':'run_lookup','dataset':'GSE1','entity_id':'GSM1','identifier_kind':'accession',
          'identifier':'SRX1','status':'failed','correlation_id':'failure'}
def source():
    return {'series':{'iid':'GSE1'},'sample':[{'iid':'GSM1','sra_accession':['SRX1']}]}
def test_scoped_repair_requires_retryable_cause_and_exact_owner():
    package=source()
    outcome={'preparation':[RECORD],'diagnostics':[{'code':'source_partial','provider_issue':ISSUE}]}
    requests = requests_for([package],outcome)
    assert len(requests)==1 and requests[0]['sample']=='GSM1'
    assert not requests_for([{'series':{'iid':'GSE2'}}],outcome)
    assert not requests_for([package],{**outcome,'diagnostics':[]})
    assert not requests_for([package],{**outcome,'preparation':[{**RECORD,'entity_id':'other'}]})
    permanent=deepcopy(outcome)
    permanent['diagnostics'][0]['provider_issue']['error']['retry_category']='terminal'
    assert not requests_for([package],permanent)
def test_publication_and_family_requests_require_a_matching_source_field():
    from meta_standards_converter.miniml import MINiMLCodec
    p=source()
    p.update(miniml_schema_version='3.0',source={'format':'GEO MINiML'},platform=[],database=[],contributor=[],organization=[])
    p['series'].update(pubmed_id=['42'],accession=[{'value':'GSE1'}],relation=[{'type':'SubSeries of','target':'GSE2'}])
    pub={'operation':'publication_lookup','dataset':'GSE1','identifier_kind':'pubmed_id','identifier':'42','status':'failed','correlation_id':'pub'}
    family={'operation':'study_expansion','dataset':'GSE1','provider':'geo','target':'GSE2','status':'failed',
            'recovery':{'correlation_id':'family'}}
    diags=[]
    for correlation,provider in [('pub','pubmed'),('family','geo')]:
        diags.append({'code':'source_partial','provider_issue':{'error':{'retry_category':'retryable',
                                                                       'correlation_id':correlation,'provider':provider}}})
    requests=requests_for([p],{'preparation':[pub,family],'diagnostics':diags})
    assert [r['operation'] for r in requests]==['publication_lookup','study_expansion']
    packages=[p]
    apply_operation(packages,requests[0],{'publication':{'pubmed_id':'42','title':'Study title'}})
    assert p['series']['pubmed_publication']==[{'pubmed_id':'42','title':'Study title'}]
    child=deepcopy(p)
    child['series']={'iid':'GSE2','accession':[{'value':'GSE2'}]}
    apply_operation(packages,requests[1],{'packages':[child]})
    assert [item['series']['iid'] for item in packages]==['GSE1','GSE2']
    assert not requests_for([p],{'preparation':[{**pub,'identifier':'99'},{**family,'target':'GSE3'}],'diagnostics':diags})


def test_wrong_run_is_rejected_without_modifying_saved_package():
    p=source()
    request={'operation':'run_lookup','identifier':'SRX1','dataset':'GSE1','sample':'GSM1','kind':'accession'}
    with pytest.raises(ValueError):
        apply_operation([p],request,{'runs':[{'experiment':'SRX2','run':'SRR2'}]})
    assert p==source()
