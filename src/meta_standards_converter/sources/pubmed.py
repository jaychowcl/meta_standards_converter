# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""
Fetches and parses PubMed summary metadata.
"""

from meta_standards_converter.provider_issues import provider_boundary
import xml.etree.ElementTree as ET

from meta_standards_converter.metadata.ontology_mappings import Harmonizer
from meta_standards_converter.helpers.request_helper import (
    NCBIApplicationIdentity,
    RateLimitedRequester,
    RequestSettings,
)
from meta_standards_converter.runtime_contracts import get_resource_profile
from meta_standards_converter.xml_safety import parse_xml, read_limited_response


class PubmedWebFetcher:

    def metrics(self):
        from meta_standards_converter.sources.contracts import request_metrics
        return request_metrics(self.requester)

    def __init__(
        self,
        requester=None,
        request_settings=None,
        ncbi_identity: NCBIApplicationIdentity | None = None,
        resource_profile: str = "standard",
        resource_overrides=None,
    ):
        self.resource_profile = get_resource_profile(
            resource_profile,
            overrides=resource_overrides,
        )
        self.ncbi_identity = ncbi_identity or NCBIApplicationIdentity()
        self.requester = requester or RateLimitedRequester(
            service="ncbi_eutils",
            settings=request_settings
            or RequestSettings.from_resource_profile(
                self.resource_profile,
            ),
        )

    @provider_boundary(provider='pubmed', operation='publication_retrieval')
    def fetch_pubmed_summary(self, pubmed_id: str) -> ET.Element:
        url = "https://www.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        response = self.requester.get(
            url,
            params={
                "db": "pubmed",
                "id": pubmed_id,
                **self.ncbi_identity.params(),
            },
            stream=True,
        )
        response.raise_for_status()
        content = read_limited_response(
            response,
            max_bytes=self.resource_profile.max_xml_bytes,
        )
        return parse_xml(content, max_bytes=self.resource_profile.max_xml_bytes)

    @provider_boundary(provider='pubmed', operation='publication_retrieval')
    def _article_xml(self, pmid):
        response = self.requester.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            params={"db": "pubmed", "id": pmid, "retmode": "xml", **self.ncbi_identity.params()}, stream=True)
        response.raise_for_status()
        return read_limited_response(response, max_bytes=self.resource_profile.max_xml_bytes)

    def article_fields(self, pmid):
        """Collect field locations from the exact PubMed article, retaining source identity."""
        import hashlib
        if not isinstance(pmid, str) or not pmid.isascii() or not pmid.isdecimal() or int(pmid) < 1:
            raise ValueError("Invalid PMID")
        raw = self._article_xml(pmid)
        root = parse_xml(raw, max_bytes=self.resource_profile.max_xml_bytes)
        articles = [a for a in root.findall("PubmedArticle") if a.findtext("MedlineCitation/PMID") == pmid]
        if len(articles) != 1:
            raise ValueError("PubMed article identity absent or ambiguous")
        article = articles[0]
        values, paths = {}, {}
        def save(key, value, path):
            if value:
                values[key], paths[key] = value, path
        path = "PubmedData/PublicationStatus"
        status = Harmonizer().pubstatus2efo(article.findtext(path))
        for key, value in zip(("status","status_term_source_ref","status_term_accession_number"), status):
            save(key,value,path)
        path = "PubmedData/ArticleIdList/ArticleId[@IdType='doi']"
        dois = {n.text.strip() for n in article.findall(path) if n.text and n.text.strip()}
        if len(dois) > 1:
            raise ValueError("Conflicting DOI records for PMID")
        save("doi", next(iter(dois),None), path)
        path = "MedlineCitation/Article/ArticleTitle"
        title = article.find(path)
        save("title", "".join(title.itertext()).strip() if title is not None else None, path)
        path = "MedlineCitation/Article/AuthorList/Author"
        authors = [a.findtext("CollectiveName") or " ".join(filter(None,(a.findtext("ForeName") or a.findtext("Initials"),
                    a.findtext("LastName"),a.findtext("Suffix")))) for a in article.findall(path)]
        save("author_list", ", ".join(filter(None,authors)),path)
        return {"provider":"pubmed","identifier":pmid,"values":values,"paths":paths,
                "source_sha256":hashlib.sha256(raw).hexdigest()}

    def pubmed_summary(self, pubmed_id: str) -> tuple:
        root = self.fetch_pubmed_summary(pubmed_id=pubmed_id)
        records = [doc for doc in root.iter('DocSum') if doc.findtext('Id') == str(pubmed_id)]
        if len(records) != 1:
            raise ValueError('PubMed did not return one summary for the requested PMID.')
        root = records[0]

        doi = root.findtext(".//Item[@Name='DOI']")
        author_string = ", ".join(
            author.text
            for author in root.findall(".//Item[@Name='AuthorList']/Item")
            if author.text
        ) or None
        title = root.findtext(".//Item[@Name='Title']")
        status, status_term_source_ref, status_term_accession_number = Harmonizer().pubstatus2efo(
            root.findtext(".//Item[@Name='PubStatus']")
        )

        return (
            doi,
            author_string,
            title,
            status,
            status_term_source_ref,
            status_term_accession_number,
        )
