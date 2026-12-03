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
import requests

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
        from .archive_support import bounded_body
        content = bounded_body(self.requester,url,
            {"db":"pubmed","id":pubmed_id,**self.ncbi_identity.params()},self.resource_profile.max_xml_bytes)
        return parse_xml(content, max_bytes=self.resource_profile.max_xml_bytes)

    @provider_boundary(provider='pubmed', operation='publication_retrieval')
    def _article_xml(self, pmid):
        from .archive_support import bounded_body
        return bounded_body(self.requester,"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            {"db":"pubmed","id":pmid,"retmode":"xml",**self.ncbi_identity.params()},self.resource_profile.max_xml_bytes)

    def _article_batch(self, ids):
        from .entrez_records import EntrezRecords
        from .archive_support import ArchiveHTTP
        profile = self.resource_profile.with_overrides({'max_xml_bytes':min(self.resource_profile.max_xml_bytes, 8 * 2**20)})
        http = ArchiveHTTP('ncbi_eutils', self.requester, profile)
        http.identity = self.ncbi_identity
        return EntrezRecords(http).xml('pubmed', ids)

    def article_fields_many(self, pmids):
        """Resolve each exact PMID independently. Missing or ambiguous entries remain due."""
        from .archive_support import chunks
        from .enrichment_batch import ResponseCache
        from hashlib import sha256
        import re
        ids = list(dict.fromkeys(pmids))
        if not all(isinstance(i, str) and re.fullmatch(r'[1-9]\d*', i) for i in ids):
            raise ValueError('Invalid PMID')
        cache = ResponseCache(self.resource_profile)
        result = {}
        missing = []
        for key in ids:
            saved = cache.get('pubmed-article-v1:'+key)
            if saved and saved.get('identifier')==key:
                result[key] = saved
            else:
                missing.append(key)
        for group in chunks(missing, 50):
            try:
                root = self._article_batch(group)
            except (ValueError, ET.ParseError):
                # The ordinary owner-specific path can still recover an oversized or damaged batch.
                continue
            except requests.HTTPError as error:
                if getattr(error.response,'status_code',None) in (400,413,414):
                    continue
                raise
            found = {}
            for article in root.findall('PubmedArticle'):
                key = article.findtext('MedlineCitation/PMID')
                if key in group:
                    found[key] = None if key in found else article
            fresh = {}
            for key in group:
                article = found.get(key)
                if article is not None:
                    try:
                        fresh[key] = self._article_fields(key,article,sha256(ET.tostring(article)).hexdigest())
                    except ValueError:
                        continue
            cache.put({'pubmed-article-v1:'+k:v for k,v in fresh.items()})
            result.update(fresh)
        return {k:result[k] for k in ids if k in result}

    def article_fields(self, pmid):
        """Collect field locations from the exact PubMed article, retaining source identity."""
        import hashlib
        if not isinstance(pmid, str) or not pmid.isascii() or not pmid.isdecimal() or int(pmid) < 1:
            raise ValueError("Invalid PMID")
        from .enrichment_batch import ResponseCache
        cached = ResponseCache(self.resource_profile).get('pubmed-article-v1:'+pmid)
        if cached and cached.get('identifier')==pmid:
            return cached
        raw = self._article_xml(pmid)
        root = parse_xml(raw, max_bytes=self.resource_profile.max_xml_bytes)
        articles = [a for a in root.findall("PubmedArticle") if a.findtext("MedlineCitation/PMID") == pmid]
        if len(articles) != 1:
            raise ValueError("PubMed article identity absent or ambiguous")
        return self._article_fields(pmid, articles[0], hashlib.sha256(raw).hexdigest())

    def _article_fields(self, pmid, article, digest):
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
                "source_sha256":digest}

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
