# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
from meta_standards_converter.metadata.collection_evidence import assess


def test_family_shared_package_index_and_exact_sample_ownership():
    def package(series, sample, files):
        return {"series":{"iid":series}, "sample":[{"iid":sample, "sra_accession":["SRX1"],
            "sra_run":[dict(run="SRR1", experiment="SRX1", library_strategy="RNA-Seq", library_source="TRANSCRIPTOMIC",
                            library_selection="cDNA", library_layout="SINGLE", instrument_model="Illumina", fastq_files=files)]}]}
    rows=[{"operation":"run_lookup","dataset":s,"entity_id":g,"identifier":"SRX1","package_index":0,
           "status":"incomplete","returned_runs":["SRR1"]} for s,g in [("GSE1","GSM11"),("GSE2","GSM22")]]
    outcome=dict(execution="succeeded", validation="valid", completeness="complete", preparation=rows)
    result=assess([package("GSE2","GSM22",[]),package("GSE1","GSM11",[{"uri":"ftp://provider/run.fastq"}])],outcome)
    assert result["state"]=="repairable"
    assert [(g["dataset"],g["sample"],g["missing"]) for g in result["gaps"]]==[("GSE2","GSM22",["fastq_files"])]
    wrong = package("GSE2","GSM22",[{}])
    wrong["sample"][0]["sra_run"][0]["experiment"]="SRX2"
    result = assess([wrong], {**outcome,"preparation":[rows[1]]})
    assert result["state"]=="unresolved"
    assert {g["reason"] for g in result["gaps"]}=={"conflicting_run_owner","run_inventory"}


def test_missing_receipt_or_missing_source_field_is_never_complete():
    package={"series":{"iid":"GSE115098","pubmed_id":["31167971"]}}
    result=assess([package], dict(execution="succeeded",validation="valid",completeness="complete",preparation=[]))
    assert result["state"]!="complete" and result["gaps"][0]["identifier"]=="31167971"
