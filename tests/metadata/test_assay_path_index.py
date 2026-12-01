from meta_standards_converter.metadata.curation import _Assessment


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
