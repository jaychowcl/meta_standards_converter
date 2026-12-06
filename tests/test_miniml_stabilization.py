# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
from __future__ import annotations

import hashlib

import pytest

from meta_standards_converter.magetab.constructor import AEConstructor
from meta_standards_converter.magetab.parser import AEParser
from meta_standards_converter.miniml import (
    AssayNode,
    MINiMLCodec,
    MINiMLModelError,
    MINiMLPackage,
    NamedValue,
    Series,
    SourceDocument,
    SourceInfo,
)
from tests.support.ae import IDF, resolved_input
from tests.support.geo import miniml_body
from meta_standards_converter.miniml.geo_parser import GEOParser


def _parse_sdrf(header: list[str], row: list[str]):
    text = "\n".join(("\t".join(header), "\t".join(row))) + "\n"
    return AEParser().parse(resolved_input(idf=IDF, sdrfs=[text]))


def _render_sdrf(package):
    rows = AEConstructor().miniml2magetab(package)
    return next(row[1] for row in rows if row and row[0] == "SDRF File")


def test_schema_and_model_accept_the_same_supported_series_and_assay_fields():
    payload = {
        "miniml_schema_version": "3.0",
        "source": {"format": "MAGE-TAB"},
        "database": [], "organization": [], "contributor": [], "platform": [], "sample": [],
        "series": {
            "iid": "E-TEST-1",
            "contributor_ref": [{"ref": "external-person"}],
            "assay_paths": [{"steps": [{"kind": "derived_array_data_file", "name": "result.txt"}]}],
        },
    }
    canonical = MINiMLPackage.from_mapping(payload).to_mapping()
    decoded = MINiMLCodec().decode(canonical)
    assert decoded.package.to_mapping() == canonical
    assert [issue.code for issue in decoded.diagnostics] == ["unresolved_reference"]


def test_strict_codec_revalidates_public_dataclass_construction():
    invalid = MINiMLPackage(series=Series(), source=SourceInfo("test"))
    with pytest.raises(MINiMLModelError):
        MINiMLCodec().decode(invalid, strict=True)
    with pytest.raises(MINiMLModelError):
        MINiMLCodec().encode(invalid)
    with pytest.raises(MINiMLModelError):
        AssayNode("bogus", "")
    with pytest.raises(MINiMLModelError):
        NamedValue("", "value")
    with pytest.raises(MINiMLModelError):
        SourceDocument("idf", "study.idf.txt", sha256="not-a-digest")
    with pytest.raises(MINiMLModelError):
        SourceInfo("")


def test_blank_and_external_protocol_references_are_compatible():
    blank = _parse_sdrf(["Source Name", "Protocol REF", "Sample Name"], ["s1", "", "x1"])
    assert [step["kind"] for step in blank["series"]["assay_paths"][0]["steps"]] == ["source", "sample"]

    from meta_standards_converter.magetab.validation import MAGETabValidationError
    with pytest.raises(MAGETabValidationError) as external:
        _parse_sdrf(["Source Name", "Protocol REF", "Sample Name"], ["s1", "EXTERNAL:P1", "x1"])
    assert external.value.detail['row'] == 2 and external.value.detail['column'] == 2
    assert 'EXTERNAL:P1' in external.value.detail['reason']


def test_repeated_sample_layers_remain_an_ordered_assay_path():
    package = _parse_sdrf(
        ["Source Name", "Sample Name", "Protocol REF", "Sample Name"],
        ["s1", "parent", "P-collect", "child"],
    )
    steps = package["series"]["assay_paths"][0]["steps"]
    assert [(step["kind"], step.get("name")) for step in steps] == [
        ("source", "s1"), ("sample", "parent"),
        ("protocol_application", None), ("sample", "child"),
    ]


def test_protocol_application_metadata_and_ontology_companions_round_trip():
    package = _parse_sdrf(
        [
            "Source Name", "Protocol REF", "Performer", "Date", "Parameter Value[temp]",
            "Unit[temperature unit]", "Term Source REF", "Term Accession Number",
            "Comment[note]", "Assay Name", "Technology Type", "Term Source REF",
            "Term Accession Number",
        ],
        [
            "s1", "P-collect", "Jane Doe", "2025-01-02", "37", "degree Celsius", "UO",
            "UO:0000027", "critical", "a1", "RNA sequencing", "EFO", "EFO:0002770",
        ],
    )
    steps = package["series"]["assay_paths"][0]["steps"]
    application = next(step for step in steps if step["kind"] == "protocol_application")
    assert application["performer"] == "Jane Doe"
    assert application["date"] == "2025-01-02"
    assert application["parameter_values"][0]["unit_type"] == "temperature unit"
    assert application["parameter_values"][0]["unit"]["comments"] == [{"name": "note", "value": "critical"}]
    assert not application["parameter_values"][0].get("comments")
    assay = next(step for step in steps if step["kind"] == "assay")
    assert assay["technology_type"]["term_accession_number"] == "EFO:0002770"
    rendered = _render_sdrf(package)
    assert rendered[0] == [
        "Source Name", "Protocol REF", "Performer", "Date", "Parameter Value[temp]",
        "Unit[temperature unit]", "Term Source REF", "Term Accession Number",
        "Comment[note]", "Assay Name", "Technology Type", "Term Source REF",
        "Term Accession Number",
    ]


def test_factor_qualifier_and_idf_semantics_are_typed():
    idf = IDF.replace(
        "Experimental Design\tRNA-seq\n",
        "Experimental Design\tRNA-seq\n"
        "Experimental Design Term Source REF\tEFO\n"
        "Experimental Design Term Accession Number\tEFO:0002768\n"
        "Experimental Factor Term Source REF\tEFO\n"
        "Experimental Factor Term Accession Number\tEFO:0000408\n"
        "Person Roles\tinvestigator\nPerson Roles Term Source Ref\tEFO\n"
        "Person Roles Term Accession Number\tEFO:0000001\nComment[Goal]\tTest mechanism\nDate of Experiment\t2024-01-02\n",
    )
    text = "Source Name\tFactor Value[age] (time)\tSample Name\ns1\t5\tx1\n"
    package = AEParser().parse(resolved_input(idf=idf, sdrfs=[text]))
    assert package.series.types[0].term_accession_number == "EFO:0002768"
    assert package.contributors[0].roles[0].value == "investigator"
    assert package.series.variables[0].type.term_accession_number == "EFO:0000408"
    assert next(item.value for item in package.series.comments if item.name == "Goal") == "Test mechanism"
    assert package.series.experiment_date == "2024-01-02"
    factor = next(step for step in package["series"]["assay_paths"][0]["steps"] if step["kind"] == "source")["factor_values"][0]
    assert factor["name"] == "age" and factor["qualifier"] == "time"


def test_multiple_documents_render_without_cross_document_reordering():
    paths = [
        {"document": "a.sdrf", "steps": [{"kind": "source", "name": "s1"}, {"kind": "protocol_application", "protocol_ref": "P"}, {"kind": "sample", "name": "x1"}]},
        {"document": "b.sdrf", "steps": [{"kind": "source", "name": "s2"}, {"kind": "sample", "name": "x2"}, {"kind": "protocol_application", "protocol_ref": "P"}, {"kind": "assay", "name": "a2"}]},
    ]
    from meta_standards_converter.magetab.semantics import render_miniml_assay_documents
    documents = render_miniml_assay_documents(paths)
    assert documents["a.sdrf"][0] == ["Source Name", "Protocol REF", "Sample Name"]
    assert documents["b.sdrf"][0] == ["Source Name", "Sample Name", "Protocol REF", "Assay Name"]


def test_xsd_positions_are_applied_before_lean_v2_serialization():
    xml = miniml_body('''
      <Sample iid="GSM1"><Channel position="2"><Source>second</Source></Channel><Channel position="1"><Source>first</Source></Channel></Sample>
      <Series iid="GSE1"><Contributor position="2"><Person><First>B</First><Last>Two</Last></Person></Contributor><Contributor position="1"><Person><First>A</First><Last>One</Last></Person></Contributor><Sample-Ref ref="GSM1"/></Series>
    ''')
    package = GEOParser().parse(xml)[0]
    assert [channel.source.value for channel in package.samples[0].channels] == ["first", "second"]
    assert [item.person.first for item in package.series.contributors] == ["A", "B"]
    assert "position" not in package.to_mapping()["sample"][0]["channel"][0]


def test_position_sort_uses_captured_indexes_instead_of_quadratic_equality_scans():
    from meta_standards_converter.miniml.migration import MINiMLV1Migrator

    class CountingMapping(dict):
        comparisons = 0

        def __eq__(self, other):
            type(self).comparisons += 1
            return super().__eq__(other)

    values = [CountingMapping(value=index) for index in range(100)]

    result = MINiMLV1Migrator._sort_positioned(values)

    assert [item["value"] for item in result] == list(range(100))
    assert CountingMapping.comparisons < 200


def test_ae_source_documents_keep_resolved_origins():
    source = resolved_input()
    package = AEParser().parse(source)
    documents = {item.name: item for item in package.source.documents}
    assert documents["study.idf.txt"].uri == "memory:idf"
    assert documents["study.idf.txt"].kind == "idf"
    assert documents["study.idf.txt"].media_type == "text/tab-separated-values"
    assert documents["study.idf.txt"].sha256 == hashlib.sha256(source.idf.text.encode("utf-8")).hexdigest()
    assert documents["study1.sdrf.txt"].uri == "memory:sdrf:1"
    assert documents["study1.sdrf.txt"].kind == "sdrf"
    assert documents["study1.sdrf.txt"].media_type == "text/tab-separated-values"
    assert documents["study1.sdrf.txt"].sha256 == hashlib.sha256(source.sdrfs[0].text.encode("utf-8")).hexdigest()


def test_protocol_contact_remains_distinct_from_application_performer():
    idf = IDF.replace(
        "Protocol Description\tCollect samples\tExtract material\n",
        "Protocol Description\tCollect samples\tExtract material\n"
        "Protocol Contact\tAlice Contact\tBob Contact\n",
    )
    text = "Source Name\tProtocol REF\tPerformer\tSample Name\ns1\tP-collect\tPat Performer\tx1\n"
    package = AEParser().parse(resolved_input(idf=idf, sdrfs=[text]))
    protocol = next(item for item in package.series.protocols if item.name == "P-collect")
    application = next(
        step for step in package.series.assay_paths[0].steps
        if getattr(step, "kind", None) == "protocol_application"
    )
    assert protocol.contacts == ("Alice Contact",)
    assert protocol.performers == ()
    assert application.performer == "Pat Performer"
    idf_rows = AEConstructor().miniml2magetab(package)
    assert next(row for row in idf_rows if row[0] == "Protocol Contact")[1] == "Alice Contact"
