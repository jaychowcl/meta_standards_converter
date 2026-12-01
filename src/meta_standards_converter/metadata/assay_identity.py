# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Bind sample-owned assay paths using explicit archive evidence."""
import re
from collections import defaultdict

from .file_resolution import structural_uri


def native_index(samples):
    records, aliases = {}, defaultdict(set)
    for sample in samples:
        owner = sample.get('iid')
        for run in sample.get('sra_run') or ():
            accession = run.get('run')
            if accession:
                key = owner, accession
                records[key] = run if key not in records else None
                if run.get('scan_name'):
                    aliases[owner, run['scan_name']].add(accession)
    return records, aliases


def _file_agreement(steps, run):
    files = {structural_uri(f.get('uri')): f for f in run.get('fastq_files') or ()}
    for step in steps:
        current = None
        for c in step.get('comments', ()):
            key, value = c.get('name', '').upper(), str(c.get('value', '')).strip()
            if key == 'FASTQ_URI' and value:
                current = files.get(value)
                if current is None:
                    return False
            elif current is not None and value and key in {'MD5', 'FASTQ_MD5', 'FASTQ_BYTES'}:
                field = 'bytes' if key == 'FASTQ_BYTES' else 'md5'
                if current.get(field) not in (None, '') and str(current[field]).lower() != value.lower():
                    return False
    return True


def binding(owner, steps, records, aliases):
    scans, explicit, experiments, assay_names = set(), set(), set(), set()
    for step in steps:
        name = step.get('name')
        if step.get('kind') == 'scan':
            scans.add(name)
            if re.fullmatch(r'[SED]RR\d+', name or ''):
                explicit.add(name)
        if step.get('kind') == 'assay':
            assay_names.add(name)
            if re.fullmatch(r'[SED]RX\d+', name or ''):
                experiments.add(name)
        for comment in step.get('comments', ()):
            label, value = comment.get('name', '').upper(), comment.get('value')
            if label in {'SRA_RUN', 'ENA_RUN', 'RUN_ACCESSION'} and value:
                explicit.add(value)
            if label in {'SRA_EXPERIMENT', 'ENA_EXPERIMENT', 'EXPERIMENT_ACCESSION'} and value:
                experiments.add(value)
    candidates = set(explicit)
    for scan in scans:
        candidates.update(aliases.get((owner, scan), ()))
    if len(candidates) > 1 or len(experiments) > 1:
        return ()
    if not candidates:
        return ()
    accession, = candidates
    if (owner, accession) in records:
        native = records[owner, accession]
        if native is None or experiments and native.get('experiment') not in experiments:
            return ()
        if not explicit and not experiments or not _file_agreement(steps, native):
            return ()
    return ((accession, experiments or assay_names),)
