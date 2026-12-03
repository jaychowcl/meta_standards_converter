# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Behavioral HTTP and durable-queue contracts with recorded metadata."""
import hashlib
import io
import json
from pathlib import Path
import time
import zipfile

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")
from fastapi.testclient import TestClient
from meta_standards_converter.cli.convert import main as cli
from meta_standards_converter.converters import Converter
from meta_standards_converter.production.api import create_app
from meta_standards_converter.production.contracts import Limits
from meta_standards_converter.production.store import JobStore
from meta_standards_converter.production.worker import run
from tests.support.ae import MAPPINGS, services

DATA = Path(__file__).resolve().parents[1] / "fixtures/studies"
PREP = {"enrichment": "off", "expand_studies": False}


@pytest.fixture
def client(tmp_path, monkeypatch):
    def execute(store, job):
        deps, _ = services(*MAPPINGS[0])
        run(store.directory(job), converter=Converter(metadata_only=True, services=deps))
        return "finished"
    monkeypatch.setattr(JobStore, "execute", execute)
    with TestClient(create_app(tmp_path / "volume")) as c:
        yield c


def submit(client, body, files=None):
    if files is None:
        response = client.post("/v1/jobs", json=body)
    else:
        response = client.post("/v1/jobs", data={"request": json.dumps(body)},
                               files=[("files", (name, data)) for name, data in files.items()])
    assert response.status_code == 202, response.text
    ticket = response.json()
    headers = {"Authorization": "Bearer " + ticket["access_token"]}
    for _ in range(300):
        status = client.get(ticket["status_url"], headers=headers).json()
        if status["state"] == "finished":
            return ticket["status_url"], headers, status
        assert status["state"] in {"running", "queued"}, status
        time.sleep(.03)
    pytest.fail("job failed to finish")


@pytest.mark.parametrize("target", ["magetab", "json", "csv", "tsv"])
def test_cli_api_artifact_parity_and_private_download(client, tmp_path, target):
    source = DATA / "GSE100/inputs/geo.xml"
    url, headers, result = submit(client, {"out_type": target, "preparation": PREP,
        "inputs": [{"id": "study", "sources": ["study.xml"]}]}, {"study.xml": source.read_bytes()})
    assert result["status"] == "complete" and result["items"][0]["validation"] == "valid"
    out = tmp_path / "cli"
    assert cli([str(source), "--out-type", target, "--enrichment", "off", "--no-expand-studies",
                "--out", str(out), "--quiet"], metadata_only=True) == 0
    with zipfile.ZipFile(io.BytesIO(client.get(url + "/download", headers=headers).content)) as bundle:
        for entry in result["artifacts"]:
            content = client.get(url + "/artifacts/" + entry["id"], headers=headers).content
            assert content == (out / entry["name"]).read_bytes() == bundle.read("files/" + entry["name"])
    for path in ("", "/download", "/report", "/artifacts/1"):
        assert client.get(url + path).status_code == 404
        assert client.get(url + path, headers={"Authorization": "Bearer wrong"}).status_code == 404


def test_recovery_and_mixed_batch(client):
    ae, _, _ = MAPPINGS[0]
    url, headers, result = submit(client, {"out_type": "magetab", "preparation": PREP, "inputs": [
        {"id": "archive", "sources": [ae], "output_options": {"magetab_view": "curator"}},
        {"id": "invalid", "sources": ["broken.xml"]}]}, {"broken.xml": b"<unrelated/>"})
    first, second = result["items"]
    assert (first["execution"], first["completeness"], first["validation"], first["publication"]) == (
        "succeeded", "partial", "valid", "review_required")
    assert second["status"] == "failed" and len(result["artifacts"]) == 2
    report = client.get(url + "/report", headers=headers).json()
    assert any(d.get("http_status") == 403 for d in report["items"][0]["diagnostics"])


def test_manifest_receipt_and_file_validation(client):
    files = {"input.xml": (DATA / "GSE100/inputs/geo.xml").read_bytes()}
    url, headers, result = submit(client, {"out_type": "json", "preparation": PREP,
        "inputs": [{"id": "xml", "sources": ["input.xml"]}]}, files)
    package = {e["name"]: client.get(url + "/artifacts/" + e["id"], headers=headers).content for e in result["artifacts"]}
    name = next(k for k in package if k.endswith(".json"))
    manifest = {"schema_version": "2.0", "inputs": [{"id": "saved", "sources": [name], "preparation": PREP}]}
    package["batch.json"] = json.dumps(manifest).encode()
    body = {"out_type": "tsv", "input_manifest": "batch.json"}
    assert submit(client, body, package)[2]["status"] == "complete"
    package[name] += b" "
    assert submit(client, body, package)[2]["items"][0]["status"] == "failed"
    for bad in ({"out_type": "obs", "inputs": [{"id": "g", "sources": ["GSE100"]}]},
                {"out_type": "csv", "inputs": [{"id": "g", "sources": ["GSE100"], "in_type": "matrix"}]},
                {"out_type": "tsv", "inputs": [{"id": "g", "sources": ["/data/jobs.sqlite3"]}]}):
        assert client.post("/v1/jobs", json=bad).status_code == 422


def test_local_companion_scope_and_options(client):
    files = {"study.idf.txt": b"Investigation Title\tStudy\nSDRF File\t../other.sdrf.txt\n"}
    url, auth, result = submit(client, {"out_type": "magetab", "preparation": PREP,
        "inputs": [{"id": "one", "sources": ["study.idf.txt"]}]}, files)
    assert result["items"][0]["status"] == "failed" and result["artifacts"] == []
    assert any(d["code"] == "invalid_companion" for d in client.get(url+"/report", headers=auth).json()["items"][0]["diagnostics"])
    assert set(client.get("/v1/capabilities").json()["output_types"]) == {"csv", "tsv", "json", "magetab"}
    assert client.get("/ready").json() == {"ready": True}
    assert "/v1/jobs" in client.get("/openapi.json").json()["paths"]


def test_progress_preserves_each_finished_input_while_the_batch_is_running(client):
    _, _, status = submit(client, {"out_type": "csv", "preparation": PREP, "inputs": [
        {"id": "ok", "sources": ["input.xml"]}, {"id": "broken", "sources": ["bad.xml"]}]},
        {"input.xml": (DATA / "GSE100/inputs/geo.xml").read_bytes(), "bad.xml": b"<unrecognised/>"})
    store = client.app.state.store
    progress = json.loads((store.directory(status["id"]) / "progress.json").read_bytes())
    assert [(item["id"], item["status"]) for item in progress["items"]] == [("ok", "complete"), ("broken", "failed")]
    for interim, final in zip(progress["items"], status["items"]):
        assert interim == final | {"artifacts": {}}


def test_upload_and_queue_limits(tmp_path):
    with TestClient(create_app(tmp_path, Limits(max_body_bytes=800, max_jobs=1))) as api:
        payload = {"out_type": "csv", "inputs": [{"id": "source", "sources": ["https://example.org/study.xml"]}]}
        assert api.post("/v1/jobs", json=payload).status_code == 422
        assert api.post("/v1/jobs", content=b"x" * 801).status_code == 413
        reserved, _ = api.app.state.store.reserve()
        try:
            response = api.post("/v1/jobs", json=payload)
            assert response.status_code == 429 and "retry-after" in response.headers
        finally:
            api.app.state.store.discard(reserved)


def test_restart_expiry_and_single_worker(tmp_path, monkeypatch):
    store = JobStore(tmp_path, Limits(retention_seconds=1))
    monkeypatch.setattr(JobStore, "loop", lambda self: self.stop.wait())
    store.start()
    queued, key = store.reserve()
    store.enqueue(queued)
    running, _ = store.reserve()
    with store.database() as db:
        db.execute("UPDATE jobs SET state='running' WHERE id=?", (running,))
    with pytest.raises(BlockingIOError):
        JobStore(tmp_path, Limits()).start()
    store.close()
    store.start()
    try:
        assert store.lookup(queued, key)["state"] == "queued"
        with store.database() as db:
            assert db.execute("SELECT state FROM jobs WHERE id=?", (running,)).fetchone()[0] == "interrupted"
            db.execute("UPDATE jobs SET ended=? WHERE id=?", (time.time()-2, running))
        store.expire()
        assert not store.directory(running).exists()
        assert store.claim() == queued
        assert store.lookup(queued, key)["secret"] == hashlib.sha256(key.encode()).hexdigest()
    finally:
        store.close()
