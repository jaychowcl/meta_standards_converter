# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
from meta_standards_converter.metadata.curation import _Assessment
import pytest


def path(scan, experiment, owner="GSM1"):
    return {"steps": [{"kind": "sample", "sample_ref": owner},
                      {"kind": "assay", "name": experiment},
                      {"kind": "scan", "name": scan}]}


def assessment(paths, runs=()):
    sample = {"iid": "GSM1", "sra_run": list(runs)}
    data = {"series": {"iid": "GSE1", "assay_paths": paths}, "sample": [sample]}
    return _Assessment(data, "GSE1", "geo", 0, []), sample


def test_index_is_reused_and_preserves_path_order():
    paths = [path("SRR1", "SRX1"), path("SRR1", "SRX2"), path("SRR1", "SRX1"),
             path("SRR1", "SRX1", owner="GSM2")]
    audit, sample = assessment(paths)
    class Unscannable(list):
        def __iter__(self):
            raise AssertionError("scanned every path in the sample again")
    audit.paths["GSM1"] = Unscannable(audit.paths["GSM1"])
    for _ in range(2):
        assert audit.scoped_steps(sample, {"run": "SRR1", "experiment": "SRX1"}) == (
            paths[0]["steps"] + paths[2]["steps"])
        assert audit.scoped_steps(sample, {"run": "SRR9"}) == []


def linked(uri):
    p = path("GSM1_r1", "GSM1_x1")
    p["steps"][1]["comments"] = [{"name": "ENA_EXPERIMENT", "value": "SRX1"}]
    p["steps"][2]["comments"] = [{"name": "FASTQ_URI", "value": uri}]
    return p


def native():
    return {"run": "SRR1", "experiment": "SRX1", "scan_name": "GSM1_r1",
            "fastq_files": [{"uri": "ftp://x/1", "md5": "a"}, {"uri": "ftp://x/2"}]}


def test_alias_with_confirmed_experiment_retains_both_mate_paths():
    run = native()
    paths = [linked("ftp://x/2"), linked("ftp://x/1")]
    audit, sample = assessment(paths, [run])
    assert audit.scoped_steps(sample, run) == paths[0]["steps"] + paths[1]["steps"]


@pytest.mark.parametrize("conflict", ["alias", "file", "experiment", "run", "md5", "owners"])
def test_conflicting_evidence_keeps_path_unbound(conflict):
    run, p = native(), linked("ftp://x/1")
    runs = [run]
    if conflict == "alias":
        runs.append(dict(run, run="SRR2"))
    if conflict == "file":
        p["steps"][2]["comments"][0]["value"] = "ftp://x/3"
    if conflict == "experiment":
        p["steps"][1]["name"] = "SRX2"
    if conflict == "run":
        p["steps"][2]["comments"].append({"name": "ENA_RUN", "value": "SRR2"})
    if conflict == "md5":
        p["steps"][2]["comments"].append({"name": "MD5", "value": "b"})
    if conflict == "owners":
        p["steps"][2]["sample_ref"] = "GSM2"
    audit, sample = assessment([p], runs)
    assert audit.scoped_steps(sample, run) == []


def test_explicit_run_comment_binds_and_proven_run_has_no_missing_run_warning():
    run, p = native(), linked("ftp://x/1")
    p["steps"][2]["name"] = "other"
    p["steps"][2]["comments"].append({"name": "ENA_RUN", "value": "SRR1"})
    p["steps"][1]["technology_type"] = {"value": "high throughput sequencing"}
    audit, sample = assessment([p], [run])
    assert audit.scoped_steps(sample, run) == p["steps"]
    audit.assays(sample, {}, "/sample/0", "/sample/0/channel/0", "GSM1", p["steps"])
    assert all(d.curation.field != "run.identifier" for d in audit.result)


def test_multiple_channels_share_resolved_run_groups():
    from unittest.mock import patch
    run = native()
    audit, sample = assessment([linked('ftp://x/1')], [run])
    sample['channel'] = [{},{}]
    with patch.object(audit,'scoped_steps',wraps=audit.scoped_steps) as lookup:
        audit.sample(sample,0)
    assert len([c for c in lookup.call_args_list if len(c.args)==2]) == 1
