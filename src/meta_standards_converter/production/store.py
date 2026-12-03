# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""A single durable queue and private filesystem on one service volume."""
import fcntl
import hashlib
import hmac
import json
import logging
import secrets
import shutil
import sqlite3
import subprocess
import sys
import threading
import time
import uuid
from contextlib import closing, contextmanager
from pathlib import Path


class QueueFull(Exception):
    pass


class JobStore:
    def __init__(self, root, limits):
        self.root = Path(root).resolve()
        self.limits = limits
        self.stop = threading.Event()
        self.wake = threading.Event()

    @contextmanager
    def database(self):
        with closing(sqlite3.connect(self.root / "jobs.sqlite3", timeout=10)) as db:
            db.row_factory = sqlite3.Row
            with db:
                yield db

    def start(self):
        self.root.mkdir(mode=0o700, parents=True, exist_ok=True)
        self.lock = (self.root / "worker.lock").open("a")
        try:
            fcntl.flock(self.lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            with self.database() as db:
                db.execute("""CREATE TABLE IF NOT EXISTS jobs
                    (id TEXT PRIMARY KEY, secret TEXT NOT NULL, state TEXT NOT NULL,
                     created REAL NOT NULL, ended REAL)""")
                for row in db.execute("SELECT id FROM jobs WHERE state IN ('running','receiving')").fetchall():
                    completed = (self.directory(row["id"]) / "result.json").is_file()
                    self.finish(db, row["id"], "finished" if completed else "interrupted")
            self.stop.clear()
            self.thread = threading.Thread(target=self.loop, name="msc-job-worker", daemon=True)
            self.thread.start()
        except BaseException:
            self.lock.close()
            raise

    def close(self):
        self.stop.set()
        self.wake.set()
        self.thread.join()
        self.lock.close()

    def directory(self, job):
        return self.root / "jobs" / job

    def reserve(self):
        job, token = uuid.uuid4().hex, secrets.token_urlsafe(32)
        with self.database() as db:
            db.execute("BEGIN IMMEDIATE")
            if db.execute("SELECT count(*) FROM jobs").fetchone()[0] >= self.limits.max_jobs:
                raise QueueFull
            db.execute("INSERT INTO jobs VALUES (?,?,'receiving',?,NULL)",
                       (job, hashlib.sha256(token.encode()).hexdigest(), time.time()))
        try:
            (self.directory(job) / "uploads").mkdir(parents=True, mode=0o700)
        except BaseException:
            self.discard(job)
            raise
        return job, token

    def enqueue(self, job):
        with self.database() as db:
            db.execute("UPDATE jobs SET state='queued' WHERE id=? AND state='receiving'", (job,))
        self.wake.set()

    def discard(self, job):
        shutil.rmtree(self.directory(job), ignore_errors=True)
        with self.database() as db:
            db.execute("DELETE FROM jobs WHERE id=?", (job,))

    def lookup(self, job, token):
        with self.database() as db:
            row = db.execute("SELECT * FROM jobs WHERE id=?", (job,)).fetchone()
        if row is None or not hmac.compare_digest(row["secret"], hashlib.sha256(token.encode()).hexdigest()):
            return None
        if row["ended"] is not None and row["ended"] + self.limits.retention_seconds <= time.time():
            return None
        return dict(row)

    @staticmethod
    def finish(db, job, state):
        db.execute("UPDATE jobs SET state=?, ended=? WHERE id=?", (state, time.time(), job))

    def claim(self):
        with self.database() as db:
            db.execute("BEGIN IMMEDIATE")
            row = db.execute("SELECT id FROM jobs WHERE state='queued' ORDER BY created LIMIT 1").fetchone()
            if row is not None:
                db.execute("UPDATE jobs SET state='running' WHERE id=?", (row["id"],))
                return row["id"]
        return None

    def expire(self):
        with self.database() as db:
            rows = db.execute("SELECT id FROM jobs WHERE ended<=?", (time.time()-self.limits.retention_seconds,)).fetchall()
        for row in rows:
            self.discard(row["id"])

    def execute(self, job):
        directory = self.directory(job)
        with subprocess.Popen([sys.executable, "-m", "meta_standards_converter.production.worker", str(directory)],
                              stdin=subprocess.DEVNULL) as child:
            deadline = time.monotonic() + self.limits.job_timeout_seconds
            while child.poll() is None:
                if self.stop.wait(0.1) or time.monotonic() >= deadline:
                    child.kill()
                    child.wait()
                    return "interrupted" if self.stop.is_set() else "timed_out"
        return "finished" if child.returncode == 0 and (directory / "result.json").is_file() else "failed"

    def loop(self):
        while not self.stop.is_set():
            self.wake.clear()
            try:
                self.expire()
                job = self.claim()
                if job:
                    try:
                        state = self.execute(job)
                    except Exception:
                        logging.exception("MSC worker failed for job %s", job)
                        state = "failed"
                    with self.database() as db:
                        self.finish(db, job, state)
                    continue
            except Exception:
                logging.exception("MSC job queue maintenance failed")
            self.wake.wait(1)


def read_result(directory, name, default):
    try:
        return json.loads((directory / name).read_bytes())
    except FileNotFoundError:
        return default
