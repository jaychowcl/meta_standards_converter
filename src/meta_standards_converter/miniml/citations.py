# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Select entity-owned citations for export and curation from stored evidence."""
from collections import defaultdict
from collections.abc import Mapping
from dataclasses import dataclass, replace

from .publication_identifiers import publication_identity, relation_owner
from ..sources.archive_publications import citation_identifier


IDF_FIELDS = {
    'PubMed ID': 'pubmed_id',
    'Publication DOI': 'doi',
    'Publication Author List': 'author_list',
    'Publication Title': 'title',
    'Publication Status': 'status',
    'Publication Status Term Source REF': 'status_term_source_ref',
    'Publication Status Term Accession Number': 'status_term_accession_number',
}
_STATUS = ('status', 'status_term_source_ref', 'status_term_accession_number')


def _identifier(value):
    for namespace in ('pubmed', 'doi', 'pmc'):
        parsed = citation_identifier(namespace, value)
        if parsed:
            return parsed
    return {}


@dataclass
class Citation:
    fields: dict
    path: str
    structured: bool = False
    owner: tuple | None = None
    issue: str | None = None
    eligible: bool = True

    @property
    def represented(self):
        return self.eligible and any(self.fields.get(k) for k in IDF_FIELDS.values())


def _occurrences(entity, details):
    for field in ('pubmed_publication', 'pubmed_id', 'citation', 'relation'):
        entries = entity.get(field, ())
        if not isinstance(entries, (list, tuple)):
            entries = [entries]
        for index, value in enumerate(entries):
            if not value:
                continue
            path = f'/{field}/{index}'
            if field == 'relation':
                relation_type = str(value.get('type') or '').strip().casefold()
                target = citation_identifier(relation_type, value.get('target'))
                if relation_type == 'literature cross-reference' or relation_type.endswith(' publication'):
                    target = _identifier(value.get('target'))
                paper = value.get('publication')
                nested = isinstance(paper, Mapping)
                fields = dict(paper) if nested else {}
                ids = publication_identity(fields)
                mismatch = any(ids[k] != v for k, v in publication_identity(target).items() if k in ids)
                for k, v in target.items():
                    if not fields.get(k):
                        fields[k] = v
                if fields:
                    yield Citation(fields, path + ('/publication' if nested else '/target'), nested,
                                   relation_owner(value), 'publication_conflict' if mismatch else None,
                                   eligible=bool(ids or target) and not mismatch)
            elif isinstance(value, Mapping):
                if any(value.get(k) for k in (*IDF_FIELDS.values(), 'pmcid')):
                    yield Citation(dict(value), path, structured=True)
            elif field == 'pubmed_id':
                paper = citation_identifier('pubmed', value)
                paper.update(zip(list(IDF_FIELDS.values())[1:], next(details, ())))
                yield Citation(paper, path)
            else:
                # Keep opaque source citations available to the completeness assessment.
                yield Citation(_identifier(value), path)


def publication_components(identities):
    """Group original occurrences by overlapping validated IDs, including transitive links."""
    parents = list(range(len(identities)))

    def root(i):
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    owners = {}
    for i, identifiers in enumerate(identities):
        for identifier in identifiers.items():
            if identifier in owners:
                parents[root(i)] = root(owners[identifier])
            else:
                owners[identifier] = i
    groups = defaultdict(list)
    for i in range(len(identities)):
        groups[root(i)].append(i)
    return list(groups.values())


def _complete(fields, other):
    # A status and its qualifiers describe one term. Never attach a qualifier
    # from a different status or join two independently supplied half-terms.
    left = {k for k in _STATUS[1:] if fields.get(k)}
    right = {k for k in _STATUS[1:] if other.get(k)}
    compatible_status = not (left and right and left.isdisjoint(right)) and all(
        not fields.get(k) or not other.get(k) or fields[k] == other[k] for k in _STATUS)
    for k, value in other.items():
        if value and not fields.get(k) and (k not in _STATUS or compatible_status):
            fields[k] = value


def select_citations(entity, details=()):
    """Return source-ordered citations and review findings without changing the package."""
    occurrences = list(_occurrences(entity, iter(details)))
    by_owner = defaultdict(list)
    selected = {}
    for i, citation in enumerate(occurrences):
        if citation.issue:
            selected[i] = citation
        else:
            by_owner[citation.owner].append(i)
    for indices in by_owner.values():
        identities = [publication_identity(occurrences[i].fields) for i in indices]
        for group in publication_components(identities):
            values = defaultdict(set)
            for member in group:
                for key, val in identities[member].items():
                    values[key].add(val)
            if any(len(variants) > 1 for variants in values.values()):
                # Preserve deposited papers. Ambiguous links neither supply
                # fields to those declarations nor become a new study paper.
                direct = set()
                declared_pmids = {identities[m].get('pubmed_id') for m in group
                                  if occurrences[indices[m]].path.startswith('/pubmed_publication/')}
                for member in group:
                    i = indices[member]
                    citation = occurrences[i]
                    ids = tuple(identities[member].items())
                    if ids in direct or (citation.path.startswith('/pubmed_id/')
                                         and identities[member].get('pubmed_id') in declared_pmids):
                        continue
                    is_direct = not citation.path.startswith('/relation/')
                    if is_direct:
                        direct.add(ids)
                    selected[i] = replace(citation, issue='publication_conflict', eligible=is_direct)
                continue
            i = indices[group[0]]
            sources = [occurrences[indices[m]] for m in group]
            fields = dict(sources[0].fields)
            for source in sources[1:]:
                _complete(fields, source.fields)
            # Locate missing qualifiers at the structured record that supplied
            # the status. A bare PMID still determines the column's position.
            structured = [s for s in sources if s.structured]
            anchor = next((s for s in structured if any(
                s.fields.get(k) and s.fields[k] == fields.get(k) for k in _STATUS[1:])),
                structured[0] if structured else sources[0])
            citation = replace(anchor, fields=fields)
            if not citation.represented and fields.get('pmcid'):
                citation = replace(citation, issue='publication_unrepresented')
            selected[i] = citation
    return [selected[i] for i in sorted(selected)]
