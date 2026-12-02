# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
import os
import sys
import unittest
from unittest.mock import Mock


ROOT = os.path.dirname(os.path.dirname(os.path.dirname(__file__)))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

from meta_standards_converter.metadata.enrichment import MINiMLEnricher  # noqa: E402
from meta_standards_converter.metadata.ontology_mappings import Harmonizer  # noqa: E402
from meta_standards_converter.sources.pubmed import PubmedWebFetcher  # noqa: E402


class TestPubmedStatusHarmonizer(unittest.TestCase):
    def test_pubstatus2efo_maps_known_status(self):
        self.assertEqual(
            ["published", "EFO", "EFO_0001796"],
            Harmonizer().pubstatus2efo("ppublish"),
        )

    def test_pubstatus2efo_returns_empty_fields_for_blank_status(self):
        self.assertEqual([None, None, None], Harmonizer().pubstatus2efo(None))
        self.assertEqual([None, None, None], Harmonizer().pubstatus2efo(""))

    def test_pubstatus2efo_returns_original_label_for_unknown_status(self):
        self.assertEqual(
            ["collection", None, None],
            Harmonizer().pubstatus2efo("collection"),
        )

    def test_pubstatus2efo_returns_first_unknown_composite_status(self):
        self.assertEqual(
            ["collection", None, None],
            Harmonizer().pubstatus2efo("collection+pubmed"),
        )

    def test_pubstatus2efo_maps_first_known_composite_status(self):
        self.assertEqual(
            ["published", "EFO", "EFO_0001796"],
            Harmonizer().pubstatus2efo("ppublish+pubmed"),
        )


class TestPubmedWebFetcher(unittest.TestCase):
    def test_summary_requires_the_requested_publication_owner(self):
        from xml.etree import ElementTree as ET
        fetcher = PubmedWebFetcher(requester=Mock())
        xml = '<DocSum><Id>2</Id><Item Name="DOI">10.1000/other</Item></DocSum>'
        wanted = '<DocSum><Id>1</Id><Item Name="DOI">10.1000/one</Item></DocSum>'
        fetcher.fetch_pubmed_summary = Mock(return_value=ET.fromstring('<eSummaryResult>' + xml + wanted + '</eSummaryResult>'))
        self.assertEqual(fetcher.pubmed_summary('1')[0], '10.1000/one')
        for invalid in (xml, wanted + wanted, wanted.replace('<Id>1</Id>', '')):
            fetcher.fetch_pubmed_summary.return_value = ET.fromstring('<eSummaryResult>' + invalid + '</eSummaryResult>')
            with self.assertRaises(ValueError):
                fetcher.pubmed_summary('1')

    def test_pubmed_summary_parses_esummary_xml(self):
        xml = b"""<?xml version="1.0"?>
<eSummaryResult>
  <DocSum>
    <Id>12345</Id>
    <Item Name="DOI" Type="String">10.1000/example</Item>
    <Item Name="AuthorList" Type="List">
      <Item Name="Author" Type="String">Ada Lovelace</Item>
      <Item Name="Author" Type="String">Grace Hopper</Item>
    </Item>
    <Item Name="Title" Type="String">Example paper</Item>
    <Item Name="PubStatus" Type="String">ppublish</Item>
  </DocSum>
</eSummaryResult>
"""
        response = Mock(
            headers={"Content-Length": str(len(xml))},
            iter_content=Mock(return_value=iter([xml])),
        )
        response.raise_for_status = Mock()

        requester = Mock()
        requester.get.return_value = response

        summary = PubmedWebFetcher(requester=requester).pubmed_summary(pubmed_id="12345")

        requester.get.assert_called_once_with(
            "https://www.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
            params={
                "db": "pubmed",
                "id": "12345",
                "tool": "meta_standards_converter",
                "email": "jaychowcl@gmail.com",
            },
            stream=True,
        )
        response.raise_for_status.assert_called_once()
        self.assertEqual(
            (
                "10.1000/example",
                "Ada Lovelace, Grace Hopper",
                "Example paper",
                "published",
                "EFO",
                "EFO_0001796",
            ),
            summary,
        )

    def test_pubmed_summary_uses_original_unknown_pubstatus_label(self):
        xml = b"""<?xml version="1.0"?>
<eSummaryResult>
  <DocSum>
    <Id>12345</Id>
    <Item Name="Title" Type="String">Example paper</Item>
    <Item Name="PubStatus" Type="String">collection</Item>
  </DocSum>
</eSummaryResult>
"""
        response = Mock(
            headers={"Content-Length": str(len(xml))},
            iter_content=Mock(return_value=iter([xml])),
        )
        response.raise_for_status = Mock()

        requester = Mock()
        requester.get.return_value = response

        summary = PubmedWebFetcher(requester=requester).pubmed_summary(pubmed_id="12345")

        self.assertEqual(
            (
                None,
                None,
                "Example paper",
                "collection",
                None,
                None,
            ),
            summary,
        )

    def test_preparation_delegates_pubmed_lookup_to_fetcher(self):
        fetcher = Mock()
        fetcher.pubmed_summary.return_value = (
            "doi",
            "authors",
            "title",
            "published",
            "EFO",
            "EFO_0001796",
        )

        result = MINiMLEnricher(pubmed_fetcher=fetcher)._pubmed_publication("123")

        fetcher.pubmed_summary.assert_called_once_with(pubmed_id="123")
        self.assertEqual(fetcher.pubmed_summary.return_value, tuple(result[k] for k in ("doi", "author_list", "title", "status", "status_term_source_ref", "status_term_accession_number")))


if __name__ == "__main__":
    unittest.main()
