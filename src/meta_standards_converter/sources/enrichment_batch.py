# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Bounded retrieval of experiment packages and experiments' verified ENA file rows."""
from contextlib import closing
from concurrent.futures import ThreadPoolExecutor
from contextvars import copy_context
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import sqlite3
import time
from xml.etree import ElementTree as ET

import requests

from .archive_support import chunks, identifier
from ..helpers.request_helper import HostRequestCooldownDeferred
from ..metadata.retrieval_budget import _check_cancelled
from ..runtime_contracts import DiskBudgetError, require_disk_headroom
from ..provider_issues import speculative_lookup

BATCH_SIZE = 50
PROJECT_FIELDS = ('study_accession', 'secondary_study_accession', 'sample_accession',
                  'secondary_sample_accession', 'experiment_accession', 'run_accession',
                  'fastq_ftp', 'fastq_md5', 'fastq_bytes')
_FALLBACK = (ValueError, ET.ParseError, requests.RequestException, HostRequestCooldownDeferred)


def enabled():
    return os.environ.get('MSC_COLLECTION_BATCH') == '1'


class ResponseCache:
    """Optional disposable cache for strictly identified positive retrievals."""
    def __init__(self, profile):
        self.directory = os.environ.get('MSC_COLLECTION_CACHE')
        self.profile = profile

    def _open(self):
        root = Path(self.directory)
        root.mkdir(parents=True, exist_ok=True, mode=0o700)
        limit = min(256 * 2**20, self.profile.max_cache_bytes)
        db = sqlite3.connect(root / 'collection-v1.sqlite3', timeout=5)
        db.execute(f'PRAGMA max_page_count={max(1,limit // 4096)}')
        db.execute('CREATE TABLE IF NOT EXISTS responses (key TEXT PRIMARY KEY, expires REAL, digest TEXT, value BLOB)')
        return db

    def get(self, key):
        if not self.directory:
            return None
        try:
            with closing(self._open()) as db:
                row = db.execute('SELECT value,digest FROM responses WHERE key=? AND expires>?',
                                 (key,time.time())).fetchone()
            if row and sha256(row[0]).hexdigest() == row[1]:
                return json.loads(row[0])
        except (OSError, ValueError, sqlite3.Error):
            return None

    def put(self, records):
        if not self.directory or not records:
            return
        try:
            expires = time.time() + 6 * 3600
            rows = []
            for key, value in records.items():
                raw = json.dumps(value, separators=(',', ':'), sort_keys=True).encode()
                if len(raw) <= min(8 * 2**20,self.profile.max_cache_bytes):
                    rows.append((key,expires,sha256(raw).hexdigest(),raw))
            if not rows:
                return
            with closing(self._open()) as db, db:
                require_disk_headroom(self.directory,required_bytes=sum(len(r[3]) for r in rows),
                                      headroom_fraction=self.profile.disk_headroom_fraction)
                db.execute('DELETE FROM responses WHERE expires<=?', (time.time(),))
                db.executemany('INSERT OR REPLACE INTO responses VALUES(?,?,?,?)',rows)
        except (OSError, ValueError, DiskBudgetError, sqlite3.Error):
            return


def files_key(experiment, runs):
    return json.dumps(['owned-files-v2', experiment, sorted(set(runs))],separators=(',',':'))


class ExperimentBatch:
    """Keep at most two 50-experiment XML batches and one bounded project index."""
    def __init__(self, fetcher, accessions):
        self.fetcher = fetcher
        ids = dict.fromkeys(e for e in accessions if re.fullmatch(r'[SED]RX\d+', e))
        self.groups = list(chunks(list(ids), BATCH_SIZE))
        self.group_for = {e:i for i, group in enumerate(self.groups) for e in group}
        self.future = self.executor = None
        self.next_index = self.index = None
        self.packages = {}
        self.project, self.rows = None, {}
        self.pending_cache = {}
        self.file_proof = None
        self.cache = ResponseCache(fetcher.resource_profile)

    def __enter__(self):
        if (len(self.groups)>1 and os.environ.get('MSC_COLLECTION_IO_WORKERS')=='2'
                and os.environ.get('SCIENTIFIC_PROVIDER_SHARED_LIMITS')=='atlas'
                and self.fetcher.resource_profile.network_workers >= 2):
            self.executor = ThreadPoolExecutor(max_workers=1,thread_name_prefix='msc-next-xml')
        return self

    def __exit__(self, *error):
        if self.executor:
            self.executor.shutdown(wait=True,cancel_futures=True)
        self.cache.put(self.pending_cache)

    def _read(self, group):
        _check_cancelled()
        try:
            with speculative_lookup():
                return self.fetcher.experiment_packages(group)
        except _FALLBACK:
            # The individual route verifies omissions and observes any shared cooldown.
            return {}

    def _use(self, index):
        self.cache.put(self.pending_cache)
        self.pending_cache.clear()
        if self.future is not None:
            prepared = self.future.result()
            self.packages = prepared if index == self.next_index else self._read(self.groups[index])
            self.future = None
        else:
            self.packages = self._read(self.groups[index])
        self.index = index
        if self.executor and index+1 < len(self.groups):
            self.next_index = index+1
            self.future = self.executor.submit(copy_context().run,self._read,self.groups[index+1])

    def _project(self, project):
        if self.project != project:
            self.rows = {}
            self.project = project
            key = 'ena-project-v1:'+project
            rows = self.cache.get(key)
            if rows is None:
                try:
                    with speculative_lookup():
                        rows = self.fetcher.project_file_rows(project)
                except _FALLBACK:
                    rows = []
                if rows:
                    self.cache.put({key:rows})
            for row in rows:
                if not isinstance(row,dict) or project not in (row.get('study_accession'),row.get('secondary_study_accession')):
                    continue
                key = (row.get('experiment_accession'),row.get('run_accession'))
                if key in self.rows and self.rows[key] != row:
                    self.rows[key] = None
                else:
                    self.rows[key] = row
        return self.rows

    def owned_files(self, study, accession, owners, expected):
        """Only accept a complete, identity-checked set of ENA rows for this experiment."""
        self.file_proof = None
        if not study or not re.fullmatch(r'[SED]RP\d+|PRJ(?:NA|EB|DB)\d+',study):
            return None
        if not expected or not all(expected) or len(set(expected))!=len(expected) or not owners:
            return None
        key = files_key(accession,expected)
        record = self.pending_cache.get(key) or self.cache.get(key)
        if (record and record['proof']['project']==study and owners.intersection(record['proof']['sample_ids'])
                and set(record['files'])==set(expected)):
            self.file_proof = record['proof']
            return record['files']
        rows_by_run = self._project(study)
        rows = [rows_by_run.get((accession,run)) for run in expected]
        if not all(row and owners.intersection((row.get('sample_accession'),row.get('secondary_sample_accession'))) for row in rows):
            return None
        try:
            files = self.fetcher.verified_file_rows(rows,expected)
        except ValueError:
            return None
        self.file_proof = dict(project=study, experiment=accession, sample_ids=sorted(owners),
            rows={r['run_accession']:sha256(json.dumps(r,sort_keys=True,separators=(',',':')).encode()).hexdigest() for r in rows})
        self.pending_cache[key] = {'proof':self.file_proof,'files':files}
        return files

    def runs(self, accession, geo_sample):
        _check_cancelled()
        index = self.group_for.get(accession)
        if index is None:
            return self.fetcher.fetch_sra_runs(accession)
        if index != self.index:
            self._use(index)
        package = self.packages.get(accession)
        if package is None:
            return self.fetcher.fetch_sra_runs(accession)
        study = self.fetcher._parse_sra_study_id(package)
        sample = self.fetcher._parse_sra_sample_ids(package.find('SAMPLE'))
        expected = [identifier(run) for run in package.findall('RUN_SET/RUN')]
        if (identifier(package.find('EXPERIMENT')) != accession or
                sample.get('geo_sample') and sample['geo_sample'] != geo_sample):
            return []
        from ..provider_issues import record_file_intent
        from .insdc import file_report_request
        record_file_intent(file_report_request(accession),expected)
        owners = set(filter(None,(sample.get('sample'),sample.get('biosample'))))
        files = self.owned_files(study,accession,owners,expected)
        root = ET.Element('EXPERIMENT_PACKAGE_SET')
        root.append(package)
        return self.fetcher._runs_from_xml(accession,root,files,intent_recorded=True)
