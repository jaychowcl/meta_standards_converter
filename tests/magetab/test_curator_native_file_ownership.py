# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Curator rendering of explicitly study-owned and run-owned archive files."""
from copy import deepcopy
import pytest

from meta_standards_converter.converters import Converter, PreparationPolicy
from tests.support.archive import records
from tests.support.conversion import converted


OFF = PreparationPolicy(enrichment="off", expand_studies=False)


def render(source, kind, view="curator"):
    return converted(Converter(), source, in_type=kind, out_type="magetab",
                     output_options={"magetab_view": view}, preparation=OFF)[0]


def test_geo_series_file_occurrences_and_types_keep_their_owners(tmp_path):
    source = tmp_path / "family.xml"
    source.write_text("""<MINiML version="0.5.0">
      <Platform iid="GPL1"><Accession database="GEO">GPL1</Accession><Technology>in situ oligonucleotide</Technology></Platform>
      <Sample iid="GSM1"><Accession database="GEO">GSM1</Accession><Type>RNA</Type><Channel position="1"><Organism>Mus musculus</Organism></Channel>
        <Platform-Ref ref="GPL1"/><Supplementary-Data type="H5AD">ftp://files/shared.h5ad</Supplementary-Data></Sample>
      <Sample iid="GSM2"><Accession database="GEO">GSM2</Accession><Type>RNA</Type><Channel position="1"><Organism>Mus musculus</Organism></Channel>
        <Platform-Ref ref="GPL1"/><Supplementary-Data type="H5AD">ftp://files/second.h5ad</Supplementary-Data></Sample>
      <Series iid="GSE1"><Accession database="GEO">GSE1</Accession><Title>Study</Title>
        <Sample-Ref ref="GSM1"/><Sample-Ref ref="GSM2"/>
        <Supplementary-Data type="BW">  ftp://files/pooled.bw  </Supplementary-Data>
        <Supplementary-Data type="H5AD">ftp://files/shared.h5ad</Supplementary-Data>
        <Supplementary-Data type="unknown-format">ftp://files/panel.xyz</Supplementary-Data>
        <Supplementary-Data type="BW">ftp://files/pooled.bw</Supplementary-Data>
        <Supplementary-Data type="TXT">NONE</Supplementary-Data></Series>
    </MINiML>""")
    package = converted(Converter(), source, in_type="geo_xml", out_type="json", preparation=OFF)[0].to_mapping()
    original = deepcopy(package)
    document = render(source, "geo_xml")
    assert document == render(package, "miniml")
    assert package == original
    rows = {r[0]: r[1:] for r in document}
    assert rows.get("Comment[Study supplementary file]") == [
        "ftp://files/pooled.bw", "ftp://files/shared.h5ad", "ftp://files/panel.xyz", "ftp://files/pooled.bw"]
    assert rows["Comment[Study supplementary file type]"] == ["BW", "H5AD", "unknown-format", "BW"]
    header, *data = rows["SDRF File"][0]
    names = {r[header.index("Source Name")]: [v for label, v in zip(header, r)
                                             if label == "Derived Array Data Matrix File" and v]
             for r in data}
    assert names == {"GSM1": ["ftp://files/shared.h5ad"], "GSM2": ["ftp://files/second.h5ad"]}
    assert "Comment[Study supplementary file]" not in {r[0] for r in render(package, "miniml", "detailed")}


def test_ena_submitted_filenames_belong_to_runs_independently_of_archive_mates():
    source = records()
    names = {"ERR11": ["odd_R2.fq.gz", "shared_R1.fq.gz"],
             "ERR12": ["shared_R1.fq.gz", "different_R2.fq.gz"], "ERR13": []}
    owners = {"ERR11": "SAMEA1", "ERR12": "SAMEA1", "ERR13": "SAMEA3"}
    indexed = []
    for run, submitted in names.items():
        number = run.removeprefix("ERR")
        indexed.append({"study_accession": "PRJEB1", "secondary_study_accession": "ERP1",
                        "sample_accession": owners[run], "experiment_accession": "ERX" + number,
                        "run_accession": run, "library_strategy": "RNA-Seq", "library_layout": "PAIRED",
                        "fastq_ftp": ";".join(f"ftp.example.org/{run}/{run}_{i}.fastq.gz" for i in (1, 2)),
                        "submitted_ftp": ";".join(f"ftp.example.org/original/{run}/{n}" for n in submitted),
                        "submitted_format": ";".join("FASTQ" for n in submitted)})
    indexed[1]["submitted_file_role"] = "custom;custom"
    source.indexed = {"read_run": indexed, "read_experiment": deepcopy(indexed),
                      "sample": [deepcopy(indexed[0]), deepcopy(indexed[2])]}
    package = converted(Converter(), source, in_type="ena_records", out_type="json", preparation=OFF)[0].to_mapping()
    document = render(source, "ena_records")
    assert document == render(package, "miniml")
    header, *rows = next(r[1] for r in document if r[0] == "SDRF File")
    columns = [i for i, h in enumerate(header) if h == "Comment[SUBMITTED_FILE_NAME]"]
    assert columns
    for run, expected in names.items():
        group = [row for row in rows if row[header.index("Comment[ENA_RUN]")] == run]
        assert len(group) == 2
        assert {row[header.index("Source Name")] for row in group} == {owners[run]}
        for row in group:
            assert sorted(row[i] for i in columns if row[i]) == sorted(expected)
    for i, h in enumerate(header):
        if h in {"Comment[SUBMITTED_FILE_READ_INDEX]", "Comment[SUBMITTED_FILE_READ_ROLE]"}:
            assert all(not row[i] for row in rows)


def test_ena_ambiguous_or_unbound_scan_does_not_acquire_submitted_names():
    from meta_standards_converter.magetab.native_files import _ena_submitted_names

    sample = {"iid": "S1", "sra_run": [{"run": "ERR11", "experiment": "ERX1", "files": [
        {"filename": "same.fq", "uri": "ftp://example/a/same.fq", "role": "SUBMISSION_FILE"},
        {"filename": "same.fq", "uri": "ftp://example/b/same.fq", "role": "SUBMISSION_FILE"}]}]}
    def path(scan, owner="S1", experiment="ERX1", comments=()):
        return {"steps": [{"kind": "source", "sample_ref": owner}, {"kind": "assay", "name": experiment},
                          {"kind": "scan", "name": scan, "comments": list(comments)}]}
    paths = [path("ERR11"), path("alias", comments=[{"name": "ENA_RUN", "value": "ERR11"}]),
             path("notes about ERR11"), path("ERR11", owner="S2"), path("ERR11", experiment="ERX2"),
             path("ERR11", comments=[{"name": "ENA_RUN", "value": "ERR99"}])]
    data = {"sample": [sample], "series": {"assay_paths": paths}}
    _ena_submitted_names(data)
    for i, p in enumerate(paths):
        attrs = p["steps"][-1]["comments"]
        assert [c["value"] for c in attrs if c["name"] == "SUBMITTED_FILE_NAME"] == (["same.fq"] * 2 if i < 2 else [])
        assert not any(c["name"].endswith("READ_INDEX") and c["value"] for c in attrs)


def test_submitted_ftp_provenance_with_other_source_role_or_missing_filename():
    from meta_standards_converter.miniml.insdc_support import files_from_ena

    values = files_from_ena({"submitted_ftp": "host/original/data%20one.fq;",
                             "submitted_file_role": "custom;custom", "submitted_md5": ";abcd"})
    assert values[0]["filename"] == "data one.fq" and values[0]["source_field"] == "submitted_ftp"
    assert values[0]["role"] == "custom"
    assert "filename" not in values[1] and "source_field" not in values[1]


def test_older_ena_run_with_only_a_submitted_name_preserves_it():
    from tests.support.archive import package

    data = package(layout="PAIRED")
    data["source"]["format"] = "ENA"
    data["sample"][0]["sra_run"][0]["submitted_file_name"] = "unassigned.fq.gz"
    doc = render(data, "miniml")
    header, *rows = next(r[1] for r in doc if r[0] == "SDRF File")
    assert "Comment[SUBMITTED_FILE_NAME]" in header
    assert {row[header.index("Comment[SUBMITTED_FILE_NAME]")] for row in rows} == {"unassigned.fq.gz"}
    assert not any(h == "Comment[SUBMITTED_FILE_READ_INDEX]" for h in header)


def test_ena_saved_run_merges_submitted_evidence_from_both_file_lists():
    from tests.support.archive import package

    data = package(layout="PAIRED")
    data["source"]["format"] = "ENA"
    run = data["sample"][0]["sra_run"][0]
    shared = {"filename": "both.fq", "uri": "ftp://submit/both.fq", "role": "SUBMISSION_FILE"}
    extra = {"filename": "second.fq", "uri": "ftp://submit/second.fq", "role": "SUBMISSION_FILE"}
    run["files"] = [deepcopy(shared)]
    run["fastq_files"] = [deepcopy(shared), extra]
    doc = render(data, "miniml")
    header, *rows = next(r[1] for r in doc if r[0] == "SDRF File")
    positions = [i for i, h in enumerate(header) if h == "Comment[SUBMITTED_FILE_NAME]"]
    assert [[r[i] for i in positions] for r in rows] == [["both.fq", "second.fq"]] * len(rows)


def test_submitted_and_archive_uris_with_the_same_basename_remain_distinct():
    from tests.support.magetab import parse

    fields = ["Source Name", "Assay Name", "Scan Name", "Comment[FASTQ_URI]",
              "Comment[SUBMITTED_FILE_NAME]", "Comment[SUBMITTED_FILE_URI]"]
    row = ["s1", "a1", "ERR11", "ftp://archive/shared.fq", "shared.fq", "ftp://submission/shared.fq"]
    package = parse(fields, [row])
    document = render(package.to_mapping(), "miniml")
    header, observed = next(r[1] for r in document if r[0] == "SDRF File")
    assert "Comment[SUBMITTED_FILE_NAME]" in header
    assert observed[header.index("Comment[SUBMITTED_FILE_NAME]")] == "shared.fq"


@pytest.mark.parametrize("sample_files", [[], ["shared.fastq.gz", "local.fastq.gz"]])
def test_geo_series_fastqs_do_not_create_extra_sample_rows(sample_files):
    from meta_standards_converter.magetab.constructor import AEConstructor
    from meta_standards_converter.metadata.workflows import prepare_workflows
    from tests.support.conversion import package

    data = package()
    data["source"]["format"] = "GEO"
    data["sample"][0]["raw_data"] = [{"type": "FASTQ", "value": "ftp://reads/" + name} for name in sample_files]
    def project():
        stored = prepare_workflows(data, platform_handler="bulk_sequencing")
        doc = AEConstructor().miniml2magetab(stored, platform_handler="bulk_sequencing", magetab_view="curator")
        return next(r[1] for r in doc if r[0] == "SDRF File")
    sample_only = project()
    data["series"]["supplementary_data"] = [{"type": "FASTQ", "value": "ftp://reads/" + name}
                                           for name in ("shared.fastq.gz", "study.fastq.gz")]
    assert project() == sample_only


def test_geo_existing_study_file_and_untyped_series_file_keep_empty_type_positions():
    from tests.support.archive import package

    data = package(provider="GEO")
    data["series"]["comments"] = [{"name": "Study supplementary file", "value": "ftp://old/existing"}]
    data["series"]["supplementary_data"] = [
        {"value": "ftp://new/untyped"}, {"value": "ftp://new/track", "type": "BW"}, {"value": " NONE "}]
    rows = {r[0]: r[1:] for r in render(data, "miniml")}
    assert rows["Comment[Study supplementary file]"] == ["ftp://old/existing", "ftp://new/untyped", "ftp://new/track"]
    assert rows["Comment[Study supplementary file type]"] == ["", "", "BW"]
