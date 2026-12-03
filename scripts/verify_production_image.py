# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""Run inside the released image, with the repository's offline study fixtures mounted."""
import argparse
import csv
import hashlib
from importlib import metadata, util
import io
import json
import os
from pathlib import Path
import shutil
import signal
import socket
import subprocess
import tempfile
import time
import zipfile

import requests


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def wait_ready(server, url):
    for _ in range(150):
        try:
            if requests.get(url + "/ready", timeout=1).ok:
                return
        except requests.ConnectionError:
            pass
        check(server.poll() is None, "server exited during startup")
        time.sleep(.1)
    raise RuntimeError("server readiness timeout")


def enqueue(url, body, files):
    upload = [("files", (key, value)) for key, value in files.items()]
    response = requests.post(url + "/v1/jobs", data={"request": json.dumps(body)}, files=upload, timeout=30)
    check(response.status_code == 202, response.text)
    ticket = response.json()
    return url + ticket["status_url"], {"Authorization": "Bearer " + ticket["access_token"]}


def status_when(job, auth, expected):
    end = time.monotonic() + 120
    while time.monotonic() < end:
        response = requests.get(job, headers=auth, timeout=5)
        response.raise_for_status()
        status = response.json()
        if status["state"] == expected:
            return status
        check(status["state"] in {"queued", "running"}, str(status))
        time.sleep(.1)
    raise RuntimeError("job did not reach " + expected)


def verify_restart(env, url, source, prep):
    """Interrupt an active converter, keeping the waiting job on the same volume."""
    body = {"out_type": "csv", "preparation": prep, "inputs": [{"id": "single", "sources": ["input.xml"]}]}
    batch = body | {"inputs": [{"id": f"study-{i}", "sources": ["input.xml"]} for i in range(32)]}
    files = {"input.xml": source.read_bytes()}
    server = subprocess.Popen(["msc-serve"], env=env, stdout=subprocess.DEVNULL)
    child = None
    try:
        wait_ready(server, url)
        active, first_token = enqueue(url, batch, files)
        for _ in range(500):
            children = [int(pid) for info in Path(f"/proc/{server.pid}/task").glob("*/children")
                        for pid in info.read_text().split()]
            if children:
                child = children[0]
                os.kill(child, signal.SIGSTOP)
                break
            time.sleep(.01)
        check(child is not None, "expected a running converter child")
        queued, second_token = enqueue(url, body, files)
        status_when(queued, second_token, "queued")
        check(requests.get(active, headers=second_token, timeout=5).status_code == 404, "cross-job status")
    finally:
        server.kill()
        server.wait()
        if child:
            os.kill(child, signal.SIGKILL)

    with subprocess.Popen(["msc-serve"], env=env | {"MSC_RETENTION_SECONDS": "3"}, stdout=subprocess.DEVNULL) as server:
        try:
            wait_ready(server, url)
            status_when(active, first_token, "interrupted")
            finished = status_when(queued, second_token, "finished")
            artifact = queued + "/artifacts/" + finished["artifacts"][0]["id"]
            check(requests.get(artifact, headers=first_token, timeout=5).status_code == 404, "cross-job download")
            check(requests.get(artifact, headers=second_token, timeout=5).ok, "resumed job download")
            time.sleep(max(0, finished["expires_at"] - time.time()) + .2)
            for path in (artifact, queued, queued + "/download", queued + "/report"):
                check(requests.get(path, headers=second_token, timeout=5).status_code == 404, "expired access")
        finally:
            server.terminate()
    return {"running_at_restart": "interrupted", "queued_at_restart": "finished",
            "cross_job_access": 404, "expired_access": 404}


def run(fixtures, partial):
    expected = {"json", "magetab", "tsv", "csv"}
    check(set(subprocess.check_output(["msc-convert", "--list-output-types"], text=True).split()) == expected, "CLI formats")
    help_text = subprocess.check_output(["msc-convert", "--help"], text=True)
    check("--pipeline" not in help_text and "--orientation" not in help_text, "expression options in CLI")
    for name in ("anndata", "h5py", "scanpy", "numpy", "pandas", "scipy", "meta_standards_converter.expression"):
        check(util.find_spec(name) is None, "excluded module " + name)
    for name in ("nextflow", "java", "docker", "gffread", "json2h5ad", "json2obs"):
        check(shutil.which(name) is None, "excluded command " + name)
    check(not Path("/var/run/docker.sock").exists(), "unexpected daemon mount")
    result = {"msc_version": metadata.version("meta-standards-converter"), "uid": os.getuid(), "formats": {}}
    check(result["uid"] != 0, "expected non-root user")
    prep = {"enrichment": "off", "expand_studies": False}
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        with socket.socket() as probe:
            probe.bind(("127.0.0.1", 0))
            port = probe.getsockname()[1]
        url = f"http://127.0.0.1:{port}"
        env = os.environ | {"MSC_DATA_DIR": str(root / "jobs"), "MSC_PORT": str(port)}
        with subprocess.Popen(["msc-serve"], env=env, stdout=subprocess.DEVNULL) as server:
            try:
                wait_ready(server, url)
                r = requests.get(url + "/v1/capabilities", timeout=3)
                r.raise_for_status()
                check(set(r.json()["output_types"]) == expected, "API formats")
                result["build"] = r.json()["build"]
                def submit(body, files):
                    job, auth = enqueue(url, body, files)
                    status = status_when(job, auth, "finished")
                    check(requests.get(job+"/report", timeout=5).status_code == 404, "unprotected report")
                    check(requests.get(job+"/download", timeout=5).status_code == 404, "unprotected ZIP")
                    report = requests.get(job+"/report", headers=auth, timeout=10).json()
                    archive = requests.get(job+"/download", headers=auth, timeout=30)
                    archive.raise_for_status()
                    files = {}
                    with zipfile.ZipFile(io.BytesIO(archive.content)) as bundle:
                        check(json.loads(bundle.read("report.json")) == report, "report and ZIP differ")
                        for artifact in status["artifacts"]:
                            link = job + "/artifacts/" + artifact["id"]
                            check(requests.get(link, timeout=5).status_code == 404, "unprotected artifact")
                            response = requests.get(link, headers=auth, timeout=30)
                            response.raise_for_status()
                            check(bundle.read("files/" + artifact["name"]) == response.content, "artifact and ZIP differ")
                            files[artifact["name"]] = response.content
                    return report, files
                source = fixtures / "GSE100/inputs/geo.xml"
                unsupported = {"schema_version": "2.0", "inputs": [{"id": "reads", "in_type": "fastq", "sources": ["GSE100"]}]}
                manifest_path = root / "excluded.json"
                manifest_path.write_text(json.dumps(unsupported))
                rejected = subprocess.run(["msc-convert", "--input-manifest", str(manifest_path), "--out-type", "csv",
                                           "--out", str(root / "excluded")], capture_output=True)
                check(rejected.returncode != 0, "CLI accepted an expression manifest")
                rejected = requests.post(url + "/v1/jobs", data={"request": '{"out_type":"csv","input_manifest":"excluded.json"}'},
                                         files={"files": ("excluded.json", manifest_path.read_bytes())}, timeout=10)
                check(rejected.status_code == 422, "API accepted an expression manifest")
                result["excluded_manifest"] = "rejected by CLI and API"
                saved = None
                for target in sorted(expected):
                    output = root / target
                    subprocess.run(["msc-convert", str(source), "--out-type", target, "--out", str(output),
                                    "--quiet", "--enrichment", "off", "--no-expand-studies"], check=True)
                    body = {"out_type": target, "preparation": prep, "inputs": [{"id": "study", "sources": ["study.xml"]}]}
                    report, files = submit(body, {"study.xml": source.read_bytes()})
                    check(report["status"] == "complete", "GSE100 " + target)
                    for name, data in files.items():
                        check(data == (output / name).read_bytes(), "CLI differs from HTTP " + name)
                    if target == "magetab":
                        check({name.split(".")[-2] for name in files} == {"idf", "sdrf"}, "pair missing")
                        idf = next(name for name in files if name.endswith(".idf.txt"))
                        sdrf = next(name for name in files if name.endswith(".sdrf.txt"))
                        roundtrip, _ = submit({"out_type": "json", "preparation": prep, "inputs": [
                            {"id": "pair", "sources": [idf], "companions": {"sdrf": [sdrf]}}]}, files)
                        check(roundtrip["items"][0]["execution"] == "succeeded", "uploaded IDF/SDRF import")
                    if target == "json":
                        check(any(k.endswith(".msc-receipt") for k in files), "missing receipt")
                        saved = files
                    if target in ("tsv", "csv"):
                        rows = list(csv.reader(io.StringIO(next(iter(files.values())).decode()), delimiter="\t" if target == "tsv" else ","))
                        check(len(rows) == 5 and len(rows[0]) > 1, "sample table shape")
                    result["formats"][target] = {k: hashlib.sha256(v).hexdigest() for k,v in files.items()}
                filename = next(k for k in saved if k.endswith(".json"))
                manifest = {"schema_version": "2.0", "inputs": [
                    {"id": "saved", "sources": [filename], "preparation": prep, "output_options": {"aggregate": True}},
                    {"id": "broken", "sources": ["missing-pair.idf.txt"]}]}
                report, files = submit({"out_type": "tsv", "input_manifest": "batch.json", "preparation": prep},
                    saved | {"batch.json": json.dumps(manifest).encode(), "missing-pair.idf.txt": b"SDRF File\tabsent.sdrf.txt\n"})
                check([i["status"] for i in report["items"]] == ["complete", "failed"] and "saved.tsv" in files, "mixed batch")
                result["mixed_batch"] = report["status"]
                if partial:
                    files = {path.name: path.read_bytes() for path in (partial, Path(str(partial)+".msc-receipt"))}
                    report, exported = submit({"out_type": "magetab", "preparation": prep, "inputs": [
                        {"id":"partial", "sources":[partial.name], "output_options":{"magetab_view":"curator"}}]}, files)
                    item = report["items"][0]
                    result["recorded_partial"] = {k: item[k] for k in ("execution","completeness","validation","publication")}
                    check(list(result["recorded_partial"].values()) == ["succeeded","partial","valid","review_required"]
                          and len(exported) == 2, "partial receipt replay")
            finally:
                server.terminate()
        result["lifecycle"] = verify_restart(env | {"MSC_DATA_DIR": str(root / "restart")}, url, source, prep)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("--partial", type=Path, help="Saved partial MSC JSON with adjacent receipt")
    args = parser.parse_args()
    print(json.dumps(run(args.fixtures, args.partial), indent=2))
