# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""A quota-limited cache of validated GEO archives, revalidated by the provider on use."""
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
from ..runtime_contracts import DiskBudgetError, require_disk_headroom


class GeoArchiveCache:
    def __init__(self, accession, profile):
        path = os.environ.get('MSC_GEO_ARCHIVE_CACHE')
        self.root = Path(path) if path and re.fullmatch(r'GSE[0-9]+',accession) else None
        self.key = accession
        self.profile = profile

    @contextmanager
    def _lock(self):
        self.root.mkdir(parents=True,exist_ok=True,mode=0o700)
        with (self.root/'cache.lock').open('a+b') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            yield

    @contextmanager
    def entry(self):
        archive = None
        validators = {}
        if self.root:
            try:
                with self._lock():
                    receipt = json.loads((self.root/(self.key+'.json')).read_bytes())
                    archive = (self.root/(self.key+'.tgz')).open('rb')
                size = os.fstat(archive.fileno()).st_size
                if (size!=receipt['size'] or size>self.profile.max_compressed_archive_bytes
                        or hashlib.file_digest(archive,'sha256').hexdigest()!=receipt['sha256']):
                    raise ValueError('Changed cached GEO archive')
                archive.seek(0)
                validators = receipt['validators']
            except (OSError,ValueError,KeyError):
                if archive:
                    archive.close()
                archive = None
        try:
            yield archive, validators
        finally:
            if archive:
                archive.close()

    def save(self, archive, headers, size):
        validators = {}
        for field,header in [('ETag','If-None-Match'),('Last-Modified','If-Modified-Since')]:
            value=headers.get(field)
            if isinstance(value,str) and value.isascii() and value.isprintable() and 0 < len(value) <= 256:
                validators[header]=value
        budget = min(self.profile.max_cache_bytes, 2**30)
        if not self.root or not validators or size>budget:
            return
        try:
            with self._lock():
                require_disk_headroom(self.root,required_bytes=size,headroom_fraction=self.profile.disk_headroom_fraction)
                dest=self.root/(self.key+'.tgz')
                others=sorted((p for p in self.root.glob('GSE*.tgz') if p!=dest),key=lambda p:p.stat().st_mtime)
                used=sum(p.stat().st_size for p in others)
                for old in others:
                    if used+size<=budget:
                        break
                    used-=old.stat().st_size
                    old.unlink()
                    old.with_suffix('.json').unlink(missing_ok=True)
                archive.seek(0)
                with tempfile.NamedTemporaryFile(dir=self.root,delete=False) as tmp:
                    pending=Path(tmp.name)
                    try:
                        shutil.copyfileobj(archive,tmp)
                        tmp.flush()
                        if tmp.tell()!=size:
                            raise ValueError('Truncated GEO cache write')
                        archive.seek(0)
                        digest=hashlib.file_digest(archive,'sha256').hexdigest()
                        os.replace(pending,dest)
                    finally:
                        pending.unlink(missing_ok=True)
                receipt={'sha256':digest,'validators':validators,'size':size}
                with tempfile.NamedTemporaryFile(dir=self.root,mode='w',delete=False) as tmp:
                    pending=Path(tmp.name)
                    try:
                        json.dump(receipt,tmp)
                        tmp.flush()
                        os.replace(pending,dest.with_suffix('.json'))
                    finally:
                        pending.unlink(missing_ok=True)
        except (OSError,ValueError,DiskBudgetError):
            return
