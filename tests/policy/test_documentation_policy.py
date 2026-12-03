# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
import importlib
import ast
import re
import shlex
import subprocess
import unittest
from pathlib import Path
from urllib.parse import urljoin
from xml.etree import ElementTree
from zipfile import ZipFile

import pytest

from meta_standards_converter.magetab.constructor import PLATFORM_HANDLER_KEYS

import tomllib


ROOT = Path(__file__).resolve().parents[2]
INDEX = ROOT / "docs" / "index.md"
CODEBASE = ROOT / "docs" / "codebase.md"
README = ROOT / "README.md"
CURATORS = ROOT / "docs" / "curators-guide.md"
CURATOR_REFERENCE = ROOT / "docs" / "curators-reference.md"
PYPROJECT = ROOT / "pyproject.toml"

AUTHOR_TEXT = (
    "Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026\n"
    "https://github.com/jaychowcl\n"
    "https://saezlab.org\n"
    "https://www.ebi.ac.uk/about/teams/functional-genomics/"
)
PYTHON_AUTHOR_HEADER = "\n".join(
    [
        "# =============================================================================",
        "# Authors",
        "#",
        *[f"# {line}" for line in AUTHOR_TEXT.splitlines()],
        "# =============================================================================",
        "",
    ]
)
HASH_AUTHOR_HEADER = PYTHON_AUTHOR_HEADER
HTML_AUTHOR_HEADER = "\n".join(
    [
        "<!--",
        "Authors",
        "",
        *AUTHOR_TEXT.splitlines(),
        "-->",
        "",
    ]
)
README_AUTHORS_LINE = (
    "Created by [jaychowcl](https://github.com/jaychowcl) @ "
    "[Saez-Rodriguez Group](https://saezlab.org) & "
    "[EMBL-EBI Functional Genomics Team]"
    "(https://www.ebi.ac.uk/about/teams/functional-genomics/) on May 2026"
)
README_LOGO = (
    '<img width="250" height="250" alt="image" '
    'src="https://github.com/user-attachments/assets/'
    '51b52963-19de-4f67-8977-072b409dae19" />'
)
CANONICAL_CODEBASE_ANCHORS = (
    "architecture",
    "system-context-and-boundaries",
    "architectural-decisions",
    "design-invariants-and-expectations",
    "component-relationships-and-data-flow",
    "entrypoints-and-interfaces",
    "orchestrators-and-core-types",
    "public-api-reference",
    "principal-workflows",
    "extension-and-change-guidance",
)
LEGACY_CODEBASE_ANCHORS = (
    "project-purpose-and-layout",
    "runtime-behavior",
    "end-to-end-geo2ae-flow",
    "end-to-end-json2ae-flow",
    "end-to-end-ae2json-flow",
    "json2h5ad-flow",
    "json2tabular-flow",
    "rootless-json2h5ad-runtime",
    "public-api-and-callable-reference",
    "maintenance-notes",
    "test-plan",
)
CLI_COMMANDS = (
    "msc-convert",
    "geo2ae",
    "geo2json",
    "json2ae",
    "ae2json",
    "json2h5ad",
    "json2tsv",
    "json2obs",
    "miniml-migrate",
)
PRINCIPAL_WORKFLOW_ANCHORS = (
    "workflow-geo2ae",
    "workflow-geo2json",
    "workflow-json2ae",
    "workflow-ae2json",
    "workflow-json2h5ad",
    "workflow-json2tsv",
    "workflow-json2obs",
    "workflow-miniml-migrate",
)
FORMAL_EXPORT_ANCHORS = (
    "api-asset",
    "api-anndata-metadata-projection",
    "api-anndata-metadata-projector",
    "api-metadata-projection-context",
    "api-json-data-output-orchestrator",
    "api-anndata-metadata-export-result",
    "api-anndata-metadata-batch-result",
    "api-json2h5ad-converter",
    "api-json2tsv-converter",
    "api-source-planner",
    "api-msc-metadata-projector",
    "api-tabular-conversion-result",
    "api-tabular-metadata-context",
    "api-tabular-metadata-projection",
    "api-tabular-metadata-projector",
)


class DocsIndexTests(unittest.TestCase):
    def test_codebase_has_substantive_canonical_sections(self):
        codebase_text = CODEBASE.read_text(encoding="utf-8")

        for index, anchor in enumerate(CANONICAL_CODEBASE_ANCHORS):
            start = codebase_text.index(f'<a id="{anchor}"></a>')
            if index + 1 < len(CANONICAL_CODEBASE_ANCHORS):
                end = codebase_text.index(
                    f'<a id="{CANONICAL_CODEBASE_ANCHORS[index + 1]}"></a>',
                    start,
                )
            else:
                end = len(codebase_text)
            section = codebase_text[start:end]
            self.assertRegex(section, rf'<a id="{anchor}"></a>\n## ')
            prose = re.sub(r"<[^>]+>|[#`*|:_-]", " ", section)
            self.assertGreater(len(prose.split()), 20, anchor)

    def test_index_routes_canonical_sections_with_purpose_and_keywords(self):
        index_text = INDEX.read_text(encoding="utf-8")

        for anchor in CANONICAL_CODEBASE_ANCHORS:
            route = re.search(
                rf"- id: {re.escape(anchor)}\n"
                rf"  title: .+\n"
                rf"  anchor: {re.escape(anchor)}\n"
                rf"  purpose: .+\n"
                rf"  keywords: .+",
                index_text,
            )
            self.assertIsNotNone(route, anchor)

    def test_legacy_codebase_anchors_are_preserved(self):
        codebase_text = CODEBASE.read_text(encoding="utf-8")

        for anchor in LEGACY_CODEBASE_ANCHORS:
            self.assertIn(f'<a id="{anchor}"></a>', codebase_text, anchor)

    def test_architectural_decisions_are_evidence_safe(self):
        codebase_text = CODEBASE.read_text(encoding="utf-8")
        start = codebase_text.index('<a id="architectural-decisions"></a>')
        end = codebase_text.index('<a id="design-invariants-and-expectations"></a>')
        section = codebase_text[start:end]
        records = re.findall(
            r"^### AD-\d{3}: .+?(?=^### AD-|\Z)",
            section,
            re.MULTILINE | re.DOTALL,
        )

        self.assertTrue(records)
        for record in records:
            status = re.search(r"\*\*Status:\*\* (Documented|Observed)", record)
            self.assertIsNotNone(status, record)
            self.assertRegex(record, r"\*\*Decision:\*\* .+")
            self.assertRegex(record, r"\*\*Rationale:\*\* .+")
            self.assertRegex(record, r"\*\*Consequences:\*\* .+")
            self.assertRegex(record, r"\*\*Affected components:\*\* .+")
            self.assertRegex(record, r"\*\*Evidence:\*\* .+")
            if status.group(1) == "Observed":
                self.assertIn("**Rationale:** Not documented.", record)

    def test_public_api_reference_covers_formal_exports_and_public_symbols(self):
        codebase_text = CODEBASE.read_text(encoding="utf-8")
        exports = importlib.import_module("meta_standards_converter.converters").__all__

        for symbol in exports:
            self.assertRegex(codebase_text, rf"`(?:[^`]*\.)?{re.escape(symbol)}`")

        self.assertTrue(
            {"Converter", "PreparationPolicy", "RuntimeOptions", "JSON2H5ADConverter", "JSON2OBSConverter"} <= set(exports)
        )

        source_root = ROOT / "src" / "meta_standards_converter"
        public_symbols = set()
        for source_path in source_root.rglob("*.py"):
            if "__pycache__" in source_path.parts:
                continue
            module = ".".join(source_path.relative_to(ROOT / "src").with_suffix("").parts)
            tree = ast.parse(source_path.read_text(encoding="utf-8"))
            for node in tree.body:
                if isinstance(node, (ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
                    if not node.name.startswith("_"):
                        public_symbols.add(f"{module}.{node.name}")

        self.assertTrue(public_symbols)
        for qualified_name in sorted(public_symbols):
            self.assertIn(f"`{qualified_name}`", codebase_text, qualified_name)

    def test_formal_exports_have_stable_source_linked_contracts(self):
        codebase_text = CODEBASE.read_text(encoding="utf-8")

        for anchor in FORMAL_EXPORT_ANCHORS:
            self.assertIn(f'<a id="{anchor}"></a>', codebase_text, anchor)
        for contract_field in (
            "**Signature:**",
            "**Inputs:**",
            "**Outputs:**",
            "**Failures:**",
            "**Side effects:**",
            "**Support:**",
            "**Source:**",
        ):
            self.assertGreaterEqual(
                codebase_text.count(contract_field),
                len(FORMAL_EXPORT_ANCHORS),
                contract_field,
            )

    def test_corrects_protocol_and_tabular_result_contracts(self):
        codebase_text = CODEBASE.read_text(encoding="utf-8")

        self.assertNotIn("Runtime-checkable protocol", codebase_text)
        self.assertIn(
            "`TabularMetadataProjection(values, columns=(), warnings=(), errors=())`",
            codebase_text,
        )
        self.assertIn(
            "`TabularConversionResult(row_count, columns, dataset_ids, "
            "warnings=(), errors=(), output_path=None)`",
            codebase_text,
        )
        self.assertIn(
            "`partial` is `True` exactly when `errors` is non-empty",
            codebase_text,
        )

    def test_h5ad_contract_distinguishes_single_and_batch_results(self):
        codebase_text = CODEBASE.read_text(encoding="utf-8")
        h5ad = codebase_text[
            codebase_text.index('<a id="workflow-json2h5ad"></a>') :
            codebase_text.index('<a id="workflow-json2tsv"></a>')
        ]

        self.assertIn("ordinary parsed MINiML JSON", h5ad)
        self.assertIn("canonical Atlas v1 document", h5ad)
        self.assertIn("one group", h5ad)
        self.assertIn("`ConversionResult`", h5ad)
        self.assertIn("multiple groups", h5ad)
        self.assertIn("`BatchConversionResult`", h5ad)
        self.assertIn("child directory", h5ad)
        self.assertIn("per-group exceptions", h5ad)

    def test_principal_workflows_are_stably_routed_and_contract_complete(self):
        codebase_text = CODEBASE.read_text(encoding="utf-8")
        index_text = INDEX.read_text(encoding="utf-8")

        for index, anchor in enumerate(PRINCIPAL_WORKFLOW_ANCHORS):
            start = codebase_text.index(f'<a id="{anchor}"></a>')
            end = (
                codebase_text.index(
                    f'<a id="{PRINCIPAL_WORKFLOW_ANCHORS[index + 1]}"></a>',
                    start,
                )
                if index + 1 < len(PRINCIPAL_WORKFLOW_ANCHORS)
                else codebase_text.index(
                    '<a id="extension-and-change-guidance"></a>', start
                )
            )
            section = codebase_text[start:end]
            self.assertIn("```text", section, anchor)
            self.assertIn("1.", section, anchor)
            self.assertIn("Pseudocode:", section, anchor)
            self.assertIn("**Evidence:**", section, anchor)
            self.assertRegex(
                index_text,
                rf"- id: {anchor}\n"
                rf"  title: .+\n"
                rf"  anchor: {anchor}\n"
                rf"  purpose: .+\n"
                rf"  keywords: .+\n"
                rf"  link: \[Open section\]\(codebase\.md#{anchor}\)",
            )

    def test_index_uses_header_references_not_line_ranges(self):
        index_text = INDEX.read_text()

        self.assertNotIn("lines:", index_text)
        self.assertNotIn("line range", index_text.lower())
        self.assertNotIn("sed -n '<start>,<end>p'", index_text)

    def test_every_index_anchor_exists_and_points_to_a_header(self):
        index_text = INDEX.read_text()
        anchors = re.findall(r"^\s+anchor:\s+([a-z0-9-]+)\s*$", index_text, re.MULTILINE)
        codebase_lines = CODEBASE.read_text().splitlines()

        self.assertTrue(anchors)

        for anchor in anchors:
            anchor_line = f'<a id="{anchor}"></a>'
            self.assertIn(anchor_line, codebase_lines)
            line_index = codebase_lines.index(anchor_line)
            self.assertLess(line_index + 1, len(codebase_lines))
            self.assertRegex(codebase_lines[line_index + 1], r"^#{2,6} ", anchor)

    def test_readme_is_a_short_guide_with_current_reference_routes(self):
        text = README.read_text(encoding="utf-8")
        self.assertLessEqual(len(text.splitlines()), 80)
        for anchor in ("unified-cli", "unified-converter"):
            self.assertIn(f"docs/codebase.md#{anchor}", text)
        self.assertIn("docs/curators-guide.md", text)
        for removed in ("## Testing", "## Guide", "```python", "docker run", "geo2ae"):
            self.assertNotIn(removed, text)

    def test_exported_package_names_and_current_workflows_have_routes(self):
        text = CODEBASE.read_text(encoding="utf-8")
        for package in ("converters", "sources", "expression", "miniml", "magetab", "metadata", "metadata.projection", "atlas_v1"):
            module = importlib.import_module(f"meta_standards_converter.{package}")
            for name in getattr(module, "__all__", ()):
                self.assertIn(f"`meta_standards_converter.{package}.{name}`", text)
        self.assertIn('<a id="workflow-miniml-migrate"></a>', text)
        self.assertIn("codebase.md#workflow-miniml-migrate", INDEX.read_text())
        self.assertNotIn("twenty-four formal exports", text)
        self.assertNotIn("seven-command toolkit", text)

    def test_documentation_local_links_and_unique_anchors(self):
        def document_anchors(text):
            explicit = re.findall(r'<a id="([^"]+)"', text)
            self.assertEqual(len(explicit), len(set(explicit)), "Duplicate explicit anchor")
            anchors = set(explicit)
            seen = {}
            prose = re.sub(r"```.*?```", "", text, flags=re.S)
            for heading in re.findall(r"^#{1,6} (.+)$", prose, re.M):
                slug = re.sub(r"[^\w -]", "", heading.lower()).replace(" ", "-")
                ordinal = seen.get(slug, 0)
                seen[slug] = ordinal + 1
                anchors.add(slug + (f"-{ordinal}" if ordinal else ""))
            return anchors

        for document in (README, INDEX, CODEBASE, CURATORS, CURATOR_REFERENCE):
            text = document.read_text(encoding="utf-8")
            document_anchors(text)
            prose = re.sub(r"```.*?```", "", text, flags=re.S)
            for target in re.findall(r"\[[^\]\n]*\]\(([^)\s]+)\)", prose):
                if target.startswith(("https:", "http:", "mailto:")):
                    continue
                relative, _, fragment = target.partition("#")
                destination = (document.parent / relative).resolve() if relative else document
                self.assertTrue(destination.exists(), (document, target))
                if fragment and destination.suffix == ".md":
                    self.assertIn(fragment, document_anchors(destination.read_text()), (document, target))
                elif fragment and re.fullmatch(r"L\d+(?:-L\d+)?", fragment):
                    line = int(fragment.split("-")[0][1:])
                    self.assertLessEqual(line, len(destination.read_text().splitlines()), target)

    def test_readme_contains_requested_sections_in_order(self):
        readme_text = README.read_text(encoding="utf-8")
        expected_headings = [
            "# meta_standards_converter",
            "## Installation",
            "## Quickstart",
            "## Docs",
            "## Authors",
        ]

        lines = readme_text.splitlines()
        self.assertTrue(
            readme_text.startswith(f"{README_LOGO}\n\n# meta_standards_converter\n"),
            "README must preserve the historical logo before the H1",
        )
        positions = []
        for heading in expected_headings:
            self.assertIn(heading, lines)
            positions.append(lines.index(heading))

        self.assertEqual(sorted(positions), positions)
        self.assertNotIn("## Configuration", lines)

    def test_docs_record_current_contracts_and_link_historical_acceptance(self):
        readme_text = README.read_text(encoding="utf-8")
        codebase_text = CODEBASE.read_text(encoding="utf-8")
        index_text = INDEX.read_text(encoding="utf-8")
        report = ROOT / "docs" / "rootless-acceptance-2026-07-31.md"

        self.assertTrue(report.is_file())
        report_text = report.read_text(encoding="utf-8")
        self.assertIn("Atlas document schema 1.0", codebase_text)
        self.assertIn("H5AD metadata schema 2.0", codebase_text)
        self.assertIn("docs/rootless-acceptance-2026-07-31.md", codebase_text)
        self.assertIn('<a id="h5ad-metadata-schema-v1"></a>', codebase_text)
        self.assertIn('<a id="h5ad-metadata-schema-v3"></a>', codebase_text)
        self.assertIn("#h5ad-metadata-schema-v1", index_text)
        for evidence in ("rnaseq 3.26.0", "scrnaseq 4.2.0", "non-partial H5AD"):
            self.assertIn(evidence, report_text)
        for stale in ("Harmonized v2 datasets", "legacy v1 envelopes"):
            self.assertNotIn(stale, codebase_text)

    def test_raw_magetab_roundtrip_module_is_retired_from_miniml_v2(self):
        codebase_text = CODEBASE.read_text(encoding="utf-8")

        self.assertFalse(
            (ROOT / "src/meta_standards_converter/ae_handlers/ae_roundtrip.py").exists()
        )
        self.assertIn("Raw-table round-trip helpers are retired", codebase_text)
        for symbol in (
            "ae_roundtrip.semantic_sha256",
            "ae_roundtrip.model_sha256",
            "ae_roundtrip.build_roundtrip",
            "ae_roundtrip.unchanged_magetab",
            "ae_roundtrip.restore_extensions",
        ):
            self.assertNotIn(symbol, codebase_text)

    def test_codebase_configuration_documents_platform_handler_hierarchy(self):
        readme_text = CODEBASE.read_text(encoding="utf-8")
        match = re.search(
            r"^#### Platform handlers\s*$\n(?P<section>.*?)(?=^#### |^### |\Z)",
            readme_text,
            re.MULTILINE | re.DOTALL,
        )

        self.assertIsNotNone(match)
        section = match.group("section")
        self.assertIn("```mermaid", section)
        self.assertIn("--list-platform-handlers", section)
        for handler_key in PLATFORM_HANDLER_KEYS:
            self.assertIn(handler_key, section)

    def test_curator_guide_routes_and_implemented_commands(self):
        from meta_standards_converter.cli.convert import _parser
        from meta_standards_converter.converters.unified.discovery import detect
        from meta_standards_converter.converters.unified.options import RUNTIME_DEFAULTS

        guide = CURATORS.read_text(encoding="utf-8")
        self.assertTrue(guide.startswith(HTML_AUTHOR_HEADER))
        for document in (README, INDEX, CODEBASE):
            routes = document.read_text(encoding="utf-8")
            for target in ("curators-guide.md", "curators-guide.docx", "curators-reference.md"):
                self.assertIn(target, routes)
        pointer = CODEBASE.read_text().split('<a id="unified-cli-guide"></a>', 1)[1].split('<a id=', 1)[0]
        self.assertIn("curators-guide.md", pointer)
        self.assertNotIn("msc-convert GSE", pointer)
        for bookmark in (
            "guide-to-meta_standards_converter", "installation", "update-an-existing-installation", "converting-to-mage-tab",
            "main-options", "enrichment-presets", "magetab-curator-view", "choosing-the-sdrf-view",
            "curation-warnings", "finding-metadata-that-needs-curation", "forcing-a-platform",
            "additional-options", "reading-conversion-results",
        ):
            self.assertIn(f'<a id="{bookmark}"></a>', guide)
        self.assertIn('pip install "git+https://github.com/jaychowcl/meta_standards_converter.git"', guide)
        install, update_heading, remaining = guide.partition("## Update an existing installation\n")
        self.assertTrue(update_heading, "Missing upgrade section in the curator guide")
        update, convert_heading, _ = remaining.partition("## Convert a study\n")
        self.assertTrue(convert_heading, "The upgrade steps should come before 'Convert a study'")
        self.assertIn("conda create -n msconverter -c conda-forge python=3.12 pip git\n", install)
        self.assertIn(
            'conda activate msconverter\n'
            'python -m pip install --force-reinstall '
            '"git+https://github.com/jaychowcl/meta_standards_converter.git@main"\n',
            update,
        )
        self.assertIn("curators-reference.md", guide)
        self.assertIn("the files it saved", guide)
        self.assertIn("technical details at the end", guide)
        self.assertIn("Technical details for support", CURATOR_REFERENCE.read_text())
        commands = re.findall(r"^msc-convert .+$", guide, re.M)
        self.assertEqual(len(commands), 1)
        args = _parser().parse_args(shlex.split(commands[0])[1:])
        self.assertEqual(args.inputs, ["SRP224376"])
        self.assertFalse(hasattr(args, "in_type"))
        self.assertEqual((args.out_type, args.magetab_view, args.outdir, args.verbose),
                         ("magetab", "curator", "magetabs", 1))
        for accession, kind in {
            "GSE12345": "geo_accession", "E-MTAB-16245": "ae_accession", "SRP224376": "sra_accession",
            "ERP185477": "ena_accession", "DRP123456": "ena_accession",
        }.items():
            self.assertEqual(detect(accession, RUNTIME_DEFAULTS, 4096), kind)

    def test_curator_reference_examples(self):
        from meta_standards_converter.cli.convert import _parser
        from meta_standards_converter.converters.unified.discovery import ALIASES, KINDS

        text = CURATOR_REFERENCE.read_text(encoding="utf-8")
        parser = _parser()
        for flag in re.findall(r"`(--[a-z][a-z-]*)\b", text):
            self.assertIn(flag, parser._option_string_actions)
        examples = [parser.parse_args(shlex.split(cmd)[1:])
                    for cmd in re.findall(r"^(msc-convert .+)$", text, re.M)]
        archive_examples = {}
        for args in examples:
            if getattr(args, "in_type", None) in {"geo", "ae_accession", "sra", "ena"}:
                self.assertEqual((args.out_type, args.outdir), ("magetab", "magetabs"))
                kind = ALIASES.get(args.in_type, args.in_type)
                self.assertIn(kind, KINDS)
                archive_examples[args.inputs[0]] = kind
        self.assertEqual(archive_examples, {
            "GSE12345": "geo_accession", "E-MTAB-12345": "ae_accession", "SRP123456": "sra_accession",
            "ERP123456": "ena_accession", "DRP123456": "ena_accession",
        })
        self.assertTrue(any(args.list_platform_handlers for args in examples))
        forced, = [args for args in examples if getattr(args, "platform_handler", None)]
        self.assertFalse(hasattr(forced, "in_type"))
        self.assertEqual((forced.out_type, forced.outdir), ("magetab", "magetabs"))
        self.assertIn(forced.platform_handler, PLATFORM_HANDLER_KEYS)
        listed = re.findall(r"^- `([^`]+)`$", text, re.M)
        self.assertEqual(set(listed), set(PLATFORM_HANDLER_KEYS))
        local, = [args for args in examples if getattr(args, "sdrf_sources", None)]
        self.assertEqual((local.inputs, local.in_type, local.sdrf_sources, local.out_type, local.outdir),
                         (["study.idf.txt"], "magetab", ["study.sdrf.txt"], "magetab", "recovered"))
        logged, = [args for args in examples if args.log_file]
        self.assertTrue(logged.quiet)
        self.assertEqual((logged.log_format, logged.log_file_level, logged.out_type), ("jsonl", "DEBUG", "json"))
        self.assertIn("codebase.md#unified-cli", text)

    def test_word_handout_matches_markdown_text_and_links(self):
        guide = CURATORS.read_text(encoding="utf-8")
        visible = re.sub(r'<!--.*?-->|<a id="[^"]+"></a>', '', guide, flags=re.S)
        links = re.findall(r'\[([^\]]+)\]\(([^)]+)\)', visible)
        credits = {"jaychowcl", "Saez-Rodriguez Group", "EMBL-EBI Functional Genomics Team"}
        self.assertTrue(credits.issubset(dict(links)))
        self.assertIn("May 2026", visible)
        visible = re.sub(r'\[([^\]]+)\]\([^)]+\)', r'\1', visible)
        visible = re.sub(r'^```.*$|^#{1,6} |^- ', '', visible, flags=re.M)
        visible = visible.replace('**', '').replace('`', '')

        ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main",
              "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
        with ZipFile(CURATORS.with_suffix(".docx")) as archive:
            document = ElementTree.fromstring(archive.read("word/document.xml"))
            relationships = ElementTree.fromstring(archive.read("word/_rels/document.xml.rels"))
        paragraphs = [
            "".join(t.text or "" for t in p.findall(".//w:t", ns))
            for p in document.findall(".//w:body//w:p", ns)
        ]
        self.assertEqual(" ".join(paragraphs).split(), visible.split())
        targets = {rel.get("Id"): rel.get("Target") for rel in relationships if rel.get("TargetMode") == "External"}
        actual = []
        for link in document.findall(".//w:hyperlink", ns):
            label = "".join(t.text or "" for t in link.findall(".//w:t", ns))
            actual.append((label, targets[link.get(f"{{{ns['r']}}}id")]))
        online_docs = "https://github.com/jaychowcl/meta_standards_converter/blob/main/docs/"
        self.assertEqual(actual, [(label, urljoin(online_docs, path)) for label, path in links])

    def test_codebase_cli_reference_documents_every_parser_argument(self):
        readme_text = CODEBASE.read_text(encoding="utf-8")
        modules = {
            command: importlib.import_module(f"meta_standards_converter.cli.{('convert' if command == 'msc-convert' else command.replace('-', '_'))}")
            for command in CLI_COMMANDS
        }

        for command, module in modules.items():
            match = re.search(
                rf"^#{{3,4}} `{command}`\s*$\n(?P<section>.*?)(?=^#### |^### |\Z)",
                readme_text,
                re.MULTILINE | re.DOTALL,
            )
            self.assertIsNotNone(match, command)
            section = match.group("section")
            if command in {"geo2json", "geo2ae", "ae2json", "json2ae"}:
                self.assertIn("#unified-cli", section)
                section = readme_text.split('#### `msc-convert`', 1)[1].split('<a id=', 1)[0]
                parser = modules["msc-convert"]._parser()
            else:
                parser = module._parser()
            for action in parser._actions:
                if action.option_strings:
                    for option in action.option_strings:
                        self.assertIn(f"`{option}`", section, f"{command}: {option}")
                else:
                    self.assertIn(f"`{action.dest}`", section, f"{command}: {action.dest}")

    def test_unified_api_reference_covers_all_option_keys_and_defaults(self):
        import inspect
        from meta_standards_converter.converters import Converter
        from meta_standards_converter.converters.unified.options import INPUT, OUTPUT, RUNTIME_DEFAULTS
        from dataclasses import fields
        from meta_standards_converter.converters import PreparationPolicy, RuntimeOptions

        text = CODEBASE.read_text()
        reference = text.split('<a id="unified-converter"></a>', 1)[1].split('<a id="unified-results"></a>', 1)[0]
        keys = set().union(*INPUT.values(), *OUTPUT.values(), RUNTIME_DEFAULTS, {f.name for f in fields(PreparationPolicy)})
        keys.update(("outfile", "input_manifest"))
        for key in keys:
            self.assertRegex(reference, rf"`{re.escape(key)}(?:`|=)", key)
        parameters = inspect.signature(Converter.convert).parameters
        self.assertEqual(parameters["in_type"].default, "auto")
        self.assertIsNone(parameters["preparation"].default)
        self.assertEqual(PreparationPolicy().enrichment, "standard")
        self.assertTrue(PreparationPolicy().expand_studies)
        for argument in ("input", "in_type", "out_type", "outdir", "preparation", "runtime"):
            self.assertIn(argument, parameters)
        for document in (README, CURATOR_REFERENCE):
            content = document.read_text()
            self.assertIn("standard", content)
            self.assertIn("--no-expand-studies", content)
            self.assertIn("current directory", content)

    def test_readme_links_to_docs(self):
        readme_text = README.read_text(encoding="utf-8")

        self.assertIn("[Codebase docs](docs/codebase.md)", readme_text)
        self.assertIn("[Docs index](docs/index.md)", readme_text)

    def test_codebase_documents_all_conversion_workflows(self):
        readme_text = CODEBASE.read_text(encoding="utf-8")

        for command in CLI_COMMANDS:
            self.assertIn(f"`{command}`", readme_text)

    def test_docs_define_implemented_msc_miniml_v3_core(self):
        codebase_text = CODEBASE.read_text(encoding="utf-8")
        index_text = INDEX.read_text(encoding="utf-8")
        anchor = "proposed-enriched-miniml-core"

        self.assertIn(f'<a id="{anchor}"></a>', codebase_text)
        self.assertIn(f"codebase.md#{anchor}", index_text)
        for phrase in (
            "MSC MINiML 3.0",
            "MINiMLV1Migrator",
            "v3-only",
            "protocols",
            "assay paths",
            "hz_<field>",
            "semantic",
        ):
            self.assertIn(phrase, codebase_text)
        self.assertIn("v2", codebase_text)

    def test_codebase_documents_all_console_scripts(self):
        readme_text = CODEBASE.read_text(encoding="utf-8")
        with PYPROJECT.open("rb") as handle:
            pyproject = tomllib.load(handle)

        for script_name in pyproject["project"]["scripts"]:
            self.assertIn(f"`{script_name}`", readme_text)

    @pytest.mark.fake_process
    def test_tracked_commentable_files_have_canonical_author_headers(self):
        tracked_files = subprocess.check_output(
            ["git", "ls-files"],
            cwd=ROOT,
            text=True,
        ).splitlines()
        external_or_noncommentable = {
            "docker/meta-standards-converter-metadata.tar",
            "LICENSE",
            "docs/MAGE-TABv1.1_2011_07_28.pdf",
            "docs/curators-guide.docx",
            "docs/MINiML.xsd",
            "tests/GSE328265_family.xml",
            "tests/fixtures/contracts/atlas-document-v1.json",
            "tests/fixtures/arrayexpress/E-MTAB-6486.idf.txt",
            "tests/fixtures/arrayexpress/E-MTAB-6486.sdrf.txt",
        }
        hash_comment_files = {
            ".gitattributes",
            ".dockerignore",
            ".gitignore",
            "Dockerfile",
            "compose.yaml",
            "pyproject.toml",
            "requirements.txt",
            "packaging/production/build.lock",
            "packaging/production/requirements.lock",
        }
        provider_reference_prefixes = ("docs/sra/", "docs/ena/")

        for tracked_file in tracked_files:
            if tracked_file in external_or_noncommentable or tracked_file == "README.md":
                continue
            if (
                tracked_file.startswith(provider_reference_prefixes)
                and not tracked_file.endswith(".md")
            ):
                continue

            if tracked_file.startswith("tests/fixtures/") and Path(tracked_file).suffix in {".json", ".xml", ".txt", ".tsv", ".csv"}:
                continue  # Source evidence and exact output fixtures must not gain comment headers.
            if tracked_file.startswith("tests/fixtures/recorded_provider/") and tracked_file.endswith(".body"):
                continue  # Captured HTTP bytes are hash-verified evidence, not authored source.

            path = ROOT / tracked_file
            text = path.read_text(encoding="utf-8")
            if tracked_file.endswith(".py") or tracked_file in hash_comment_files:
                self.assertTrue(text.startswith(HASH_AUTHOR_HEADER), tracked_file)
            elif tracked_file.endswith(".sh"):
                self.assertTrue(
                    text.startswith("#!/usr/bin/env bash\n" + HASH_AUTHOR_HEADER),
                    tracked_file,
                )
            elif tracked_file.endswith(".md"):
                self.assertTrue(text.startswith(HTML_AUTHOR_HEADER), tracked_file)
            else:
                self.fail(f"Unhandled tracked file for author header policy: {tracked_file}")

    def test_readme_authors_section_uses_linked_author_line(self):
        readme_text = README.read_text(encoding="utf-8")

        self.assertFalse(readme_text.startswith("<!--\nAuthors"))
        self.assertIn(f"## Authors\n\n{README_AUTHORS_LINE}", readme_text)


if __name__ == "__main__":
    unittest.main()
