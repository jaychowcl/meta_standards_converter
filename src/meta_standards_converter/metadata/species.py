# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Conservative sample-level scope decisions on un-enriched archive metadata."""
from collections import deque
from copy import copy
import hashlib
import json
import re

from .session import PreparationSession
from ..converters.unified.families import recorded_neighbors
from ..sources.metadata import GEOMetadataSource, MAGETabMetadataSource


# Curated Metazoa identities. An unfamiliar taxon requires downstream review.
ANIMALS = {'homo sapiens': 9606, 'mus musculus': 10090, 'rattus norvegicus': 10116,
           'danio rerio': 7955, 'drosophila melanogaster': 7227, 'caenorhabditis elegans': 6239,
           'sus scrofa': 9823, 'macaca mulatta': 9544, 'bos taurus': 9913,
           'gallus gallus': 9031, 'oryctolagus cuniculus': 9986}


def fingerprint(value):
    digest = hashlib.sha256()
    for chunk in json.JSONEncoder(sort_keys=True, separators=(',', ':')).iterencode(value):
        digest.update(chunk.encode())
    return digest.hexdigest()


def animal(record):
    name = str(record.get('value') or '').strip().lower()
    taxon = ANIMALS.get(name)
    declared = str(record.get('taxid') or '').strip()
    if declared and (not declared.isdecimal() or int(declared) not in ANIMALS.values()
                     or name and taxon != int(declared)):
        return None
    term = str(record.get('term_accession_number') or '').strip()
    if term:
        match = re.fullmatch(r'(?:NCBITaxon[:_]|https?://purl.obolibrary.org/obo/NCBITaxon_)(\d+)', term, re.I)
        if not match or int(match[1]) != (taxon or (int(declared) if declared else None)):
            return None
    return taxon or (int(declared) if declared else None)


def package_evidence(data, required):
    series = data.get('series') or {}
    samples = data.get('sample') or []
    refs = [r.get('ref') for r in series.get('sample_ref', ())]
    ids = [row.get('iid') for row in samples]
    complete = bool(ids) and all(ids) and len(set(ids)) == len(ids) and (not refs or set(refs) == set(ids))
    taxa = set()
    for sample in samples:
        channels = sample.get('channel') or []
        complete = complete and bool(channels)
        for channel in channels:
            observed = {animal(o) for o in channel.get('organism') or ()}
            if not observed or None in observed:
                complete = False
            taxa.update(observed - {None})
    return {'samples': len(samples), 'taxa': sorted(taxa), 'complete': bool(complete),
            'excluded': bool(complete and len(taxa) == 1 and required not in taxa), 'source_sha256': fingerprint(data)}


def sdrf_evidence(source, parser):
    rows, taxa, complete = 0, set(), bool(source.sdrfs)
    for resource in source.sdrfs:
        table = parser._table(resource.text, resource.name, rectangular=True)
        labels = [label.strip().lower() for label in table[0]]
        organism = [i for i, label in enumerate(labels) if label == 'characteristics[organism]']
        owners = [i for i, label in enumerate(labels) if label in {'source name', 'sample name'}]
        for row in table[1:]:
            rows += 1
            values = {animal({'value': row[i]}) for i in organism}
            if not owners or not any(row[i].strip() for i in owners) or not values or None in values:
                complete = False
            taxa.update(values - {None})
    return {'rows': rows, 'complete': complete and rows > 0, 'taxa': sorted(taxa)}


class _ScreenSource:
    def __init__(self, source):
        self.source, self.cache, self.sdrfs = source, PreparationSession(), {}

    def load(self, accession, **options):
        if isinstance(self.source, MAGETabMetadataSource):
            def read():
                source = self.source.fetcher.resolve(accession, **options)
                self.sdrfs[accession] = sdrf_evidence(source, self.source.parser)
                return [self.source.parser.parse(source)]
            return self.cache.retrieve(('sdrf', accession, tuple(sorted((k, repr(v)) for k,v in options.items()))), read)
        return self.cache.load(self.source, accession, **options)

    def metrics(self):
        from ..sources.contracts import request_metrics
        return request_metrics(self.source)


def screen(converter, accession, required, profile):
    if type(required) is not int or required < 1:
        raise ValueError('required_sample_taxon must be a positive NCBI taxonomy ID')
    geo = bool(re.fullmatch(r'GSE\d+', accession))
    members, queue, complete, all_taxa = {}, deque([accession]), True, set()
    prepared = copy(converter)
    prepared.services = dict(converter.services)
    service = 'geo_source' if geo else 'ae_source'
    if not geo and not re.fullmatch(r'E-[A-Z]+-\d+', accession):
        queue.clear()
    if queue:
        source = converter.services.get(service)
        if source is None:
            source = (GEOMetadataSource if geo else MAGETabMetadataSource)(resource_profile=profile)
        cached = prepared.services[service] = _ScreenSource(source)
    while queue:
        study = queue.popleft()
        if study in members:
            continue
        try:
            packages = cached.load(study, **({'remove_empty': True} if geo else {}))
            evidence, links, identities = [], set(), set()
            for package in packages:
                data = package.to_mapping()
                series = data.get('series') or {}
                ids = {series.get('iid'), *(a.get('value') for a in series.get('accession', ()))}
                identities.update(ids)
                entry = package_evidence(data, required)
                evidence.append(entry)
                all_taxa.update(entry['taxa'])
                if geo:
                    neighbors = recorded_neighbors(package, 'geo')
                    links.update(neighbors)
                    for rel in series.get('relation', ()):
                        if str(rel.get('type', '')).lower() in {'subseries', 'superseries', 'subseries of', 'superseries of'}:
                            if not any(re.search(r'\b'+n+r'\b', str(rel.get('target','')), re.I) for n in neighbors):
                                complete = False
            members[study] = {'packages': evidence, 'links': sorted(links)}
            if not geo:
                rows = cached.sdrfs.get(study, {})
                members[study]['sdrf'] = rows
                complete = complete and rows.get('complete') and len(rows['taxa']) == 1 and required not in rows['taxa']
            complete = complete and study in identities and bool(evidence) and all(v['excluded'] for v in evidence)
            queue.extend(sorted(links - members.keys()))
        except Exception as exc:
            members[study] = {'unavailable': type(exc).__name__}
            complete = False
    return {'policy': 1, 'required_sample_taxon': required, 'members': members,
            'source_sha256': fingerprint(members),
            'disposition': 'excluded' if members and complete and len(all_taxa) == 1 else 'continue'}, prepared
