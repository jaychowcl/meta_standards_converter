# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""The production distribution has no expression package to import."""
import sys
from pathlib import Path


def test_metadata_distribution_exports_and_reports_errors(tmp_path, monkeypatch):
    from meta_standards_converter.converters import Converter, PreparationPolicy
    for name in ("expression", "expression.components", "expression.readers", "metadata.projection.anndata"):
        monkeypatch.setitem(sys.modules, "meta_standards_converter." + name, None)
    source = Path(__file__).resolve().parents[2] / "tests/fixtures/studies/GSE100/inputs/geo.xml"
    policy = PreparationPolicy(enrichment="off", expand_studies=False)
    for target in ("json", "magetab", "tsv", "csv"):
        result = Converter().convert(source, out_type=target, outdir=tmp_path/target, preparation=policy)
        assert result.status == "complete" and result.items[0].artifacts, target
    assert Converter().convert(Path("missing.xml"), out_type="json").items[0].diagnostics


def test_metadata_cli_discovery_and_nested_manifest(capsys):
    import pytest
    from meta_standards_converter.cli.convert import main
    from meta_standards_converter.converters import Converter
    main(["--list-output-types"], metadata_only=True)
    assert set(capsys.readouterr().out.split()) == {"csv", "json", "magetab", "tsv"}
    with pytest.raises(SystemExit):
        main(["--help"], metadata_only=True)
    assert "--pipeline" not in capsys.readouterr().out
    with pytest.raises(ValueError, match="metadata"):
        Converter(metadata_only=True).convert(None, out_type="csv", input_manifest={
            "schema_version": "2.0", "inputs": [{"id": "reads", "sources": ["reads.fq"], "in_type": "fastq"}]})
