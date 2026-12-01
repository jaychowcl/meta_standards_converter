# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
from copy import deepcopy

import pytest
from meta_standards_converter.converters import Converter, PreparationPolicy
from meta_standards_converter.miniml import MINiMLCodec
from tests.support.conversion import package


class Source:
    def __init__(self, records):
        self.records, self.calls = records, []

    def load(self, accession, **options):
        self.calls.append(accession)
        return [MINiMLCodec().decode(deepcopy(self.records[accession])).package]


def screen(records):
    source = Source(records)
    converter = Converter(services={"geo_source": source})
    decision, prepared = converter.screen_sample_taxon("GSE1", 9606)
    return decision, prepared, source


def test_mouse_parent_cannot_hide_human_child_and_raw_source_is_reused():
    parent, child = package(), package("GSE2", "GSM2")
    parent["series"]["relation"] = [{"type": "SuperSeries of", "target": "GSE2"}]
    child["sample"][0]["channel"][0]["organism"] = [{"value": "Homo sapiens", "taxid": "9606"}]
    decision, converter, source = screen({"GSE1": parent, "GSE2": child})
    assert decision["disposition"] == "continue"
    assert set(decision["members"]) == {"GSE1", "GSE2"}
    outcome = converter.convert("GSE1", out_type="json",
                                preparation=PreparationPolicy(enrichment="off", expand_studies=True))
    assert outcome.items[0].validation == "valid"
    assert source.calls == ["GSE1", "GSE2"]


@pytest.mark.parametrize("case,excluded", [("mouse", True), ("blank", False), ("mixed", False),
    ("conflict", False), ("incomplete", False), ("unknown_child", False), ("plant", False)])
def test_only_fully_profiled_animal_studies_are_excluded(case, excluded):
    data = package()
    ch = data["sample"][0]["channel"][0]
    if case == "blank":
        data["sample"][0]["channel"].append({})
    if case == "mixed":
        ch["organism"].append({"value": "Homo sapiens"})
    if case == "conflict":
        ch["organism"] = [{"value": "Homo sapiens", "taxid": "10090"}]
    if case == "incomplete":
        data["series"]["sample_ref"] = [{"ref":"GSM1"}, {"ref":"GSM2"}]
    if case == "unknown_child":
        data["series"]["relation"] = [{"type":"SuperSeries of", "target":"GSE2"}]
    if case == "plant":
        ch["organism"] = [{"value":"Arabidopsis thaliana","taxid":"3702"}]
    decision, _, _ = screen({"GSE1":data})
    assert (decision["disposition"] == "excluded") == excluded
    assert len(decision["source_sha256"]) == 64


@pytest.mark.parametrize("second,excluded", [("Mus musculus",True), ("Homo sapiens",False), ("",False)])
def test_sdrf_checks_every_row_and_reuses_original_document(second,excluded):
    from unittest.mock import Mock
    from meta_standards_converter.sources.magetab import MAGETabInput, TextResource
    from meta_standards_converter.sources.metadata import MAGETabMetadataSource
    resource = lambda name, text: TextResource(name=name, text=text, origin="file")
    sdrf = "Source Name\tCharacteristics[organism]\tAssay Name\na\tMus musculus\tx\nb\t"+second+"\ty\n"
    idf = "Investigation Title\tstudy\nComment[ArrayExpressAccession]\tE-MTAB-1\n"
    source = MAGETabMetadataSource(fetcher=Mock())
    source.fetcher.resolve.return_value = MAGETabInput(source="E-MTAB-1", source_kind="accession", idf=resource("i.idf.txt",idf),sdrfs=(resource("s.sdrf.txt",sdrf),))
    c = Converter(services={"ae_source":source})
    decision, prepared = c.screen_sample_taxon("E-MTAB-1",9606)
    assert (decision["disposition"] == "excluded") == excluded
    prepared.services["ae_source"].load("E-MTAB-1")
    assert source.fetcher.resolve.call_count == 1
