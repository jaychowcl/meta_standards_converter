# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
import xml.etree.ElementTree as ET
from unittest.mock import Mock
import pytest
from meta_standards_converter.sources.pubmed import PubmedWebFetcher


def test_article_lookup_uses_matching_pmid_and_explicit_publication_fields():
    xml = b'<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>31167971</PMID><Article><ArticleTitle>Kidney</ArticleTitle></Article></MedlineCitation><PubmedData><PublicationStatus>epublish</PublicationStatus><ArticleIdList><ArticleId IdType="doi">10.1172/jci.insight.128886</ArticleId></ArticleIdList></PubmedData></PubmedArticle></PubmedArticleSet>'
    client = PubmedWebFetcher(requester=Mock())
    client._article_xml = lambda pmid: xml
    record = client.article_fields("31167971")
    assert record["values"]["status"] == "published"
    assert "PubmedData/PublicationStatus" in record["paths"]["status"]
    assert len(record["source_sha256"]) == 64
    with pytest.raises(ValueError):
        client.article_fields("31167972")
