# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
"""ASGI API for an independently runnable metadata converter image."""
import json
import os
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Annotated, Any, Literal

from fastapi import Depends, FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, JSONResponse
from fastapi.security import HTTPAuthorizationCredentials, HTTPBearer
from pydantic import BaseModel, ValidationError
from starlette.datastructures import UploadFile

from .contracts import Limits, Submission, bind_submission, capabilities, upload_path
from .store import JobStore, QueueFull, read_result
from .worker import write_json

bearer = HTTPBearer(auto_error=False)


class Ticket(BaseModel):
    id: str
    access_token: str
    status_url: str


class Artifact(BaseModel):
    id: str
    item_id: str
    name: str
    size: int


class ItemSummary(BaseModel):
    id: str
    status: str
    execution: str
    completeness: str
    validation: str
    publication: str
    provider: str | None
    dataset_ids: list[str]
    artifacts: dict[str, str]


class JobStatus(BaseModel):
    id: str
    state: Literal["queued", "running", "finished", "failed", "interrupted", "timed_out"]
    status: Literal["complete", "partial", "failed"] | None
    progress: dict[str, Any]
    items: list[ItemSummary]
    artifacts: list[Artifact]
    expires_at: float | None
    error: dict[str, Any] | None


class BodyLimit:
    def __init__(self, app, limit):
        self.app, self.limit = app, limit

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http" or scope["method"] != "POST":
            return await self.app(scope, receive, send)
        headers = dict(scope["headers"])
        length = headers.get(b"content-length", b"0")
        if len(length) > 20 or not length.isdigit() or int(length) > self.limit:
            return await JSONResponse({"detail": "Submission exceeds the request size limit."}, 413)(scope, receive, send)
        consumed = 0
        async def bounded_receive():
            nonlocal consumed
            event = await receive()
            consumed += len(event.get("body", b""))
            if consumed > self.limit:
                raise HTTPException(413, "Submission exceeds the request size limit.")
            return event
        await self.app(scope, bounded_receive, send)


async def submission_body(request, uploads, limits):
    media = request.headers.get("content-type", "").split(";")[0].strip().lower()
    if media == "application/json":
        chunks = bytearray()
        async for chunk in request.stream():
            if len(chunks) + len(chunk) > 1024 * 1024:
                raise HTTPException(413, "A job description may use at most 1 MiB.")
            chunks.extend(chunk)
        return Submission.model_validate_json(bytes(chunks))
    if media != "multipart/form-data":
        raise HTTPException(415, "Use application/json or multipart/form-data.")
    async with request.form(max_files=limits.max_files, max_fields=1, max_part_size=1024*1024) as form:
        descriptions = form.getlist("request")
        if len(descriptions) != 1 or not isinstance(descriptions[0], str):
            raise ValueError("Supply exactly one text field named request containing the JSON job description.")
        description = Submission.model_validate_json(descriptions[0])
        for key, part in form.multi_items():
            if key == "request":
                continue
            if key != "files" or not isinstance(part, UploadFile):
                raise ValueError("Send each uploaded file in a files part.")
            path = upload_path(uploads, part.filename)
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as stream:
                while chunk := await part.read(1024*1024):
                    stream.write(chunk)
        return description


def create_app(root=None, limits=None):
    limits = limits or Limits.from_env()
    store = JobStore(root or os.environ.get("MSC_DATA_DIR", "/data"), limits)

    @asynccontextmanager
    async def lifespan(_app):
        store.start()
        try:
            yield
        finally:
            store.close()

    app = FastAPI(title="MSC metadata converter", version="1", lifespan=lifespan,
                  docs_url=None, redoc_url=None)
    app.add_middleware(BodyLimit, limit=limits.max_body_bytes)
    app.state.store = store

    def authorized(job_id: str, credentials: Annotated[HTTPAuthorizationCredentials | None, Depends(bearer)]):
        row = store.lookup(job_id, credentials.credentials) if credentials else None
        if row is None:
            raise HTTPException(404, "Job unavailable.")
        return row

    def finished(row):
        if row["state"] != "finished":
            raise HTTPException(409, "Conversion downloads are not ready.")
        return store.directory(row["id"])

    @app.get("/ready")
    def ready():
        if not store.thread.is_alive():
            raise HTTPException(503, "Worker unavailable.")
        with store.database() as db:
            db.execute("SELECT 1")
        return {"ready": True}

    @app.get("/v1/capabilities")
    def available():
        return capabilities(limits)

    @app.post("/v1/jobs", status_code=202, response_model=Ticket, responses={
        413: {"description": "Size limit"}, 415: {"description": "Unsupported content type"},
        422: {"description": "Invalid submission"}, 429: {"description": "Queue capacity"}})
    async def submit(request: Request):
        try:
            job, token = store.reserve()
        except QueueFull:
            raise HTTPException(429, "Job storage is at capacity.", headers={"Retry-After": "60"}) from None
        directory = store.directory(job)
        try:
            description = await submission_body(request, directory / "uploads", limits)
            bind_submission(description, directory, limits)
            write_json(directory / "request.json", description.model_dump())
            store.enqueue(job)
        except BaseException as error:
            store.discard(job)
            if isinstance(error, ValidationError):
                raise HTTPException(422, error.errors(include_input=False, include_context=False, include_url=False)) from None
            if isinstance(error, (ValueError, TypeError, FileExistsError, NotADirectoryError, IsADirectoryError)):
                raise HTTPException(422, str(error).replace(str(directory) + "/", "")) from None
            raise
        url = f"/v1/jobs/{job}"
        return JSONResponse({"id": job, "access_token": token, "status_url": url}, 202,
                            headers={"Location": url, "Cache-Control": "no-store"})

    @app.get("/v1/jobs/{job_id}", response_model=JobStatus)
    def status(row=Depends(authorized)):
        directory = store.directory(row["id"])
        result = read_result(directory, "result.json", {}) if row["state"] == "finished" else {}
        progress = read_result(directory, "progress.json", {"stage": row["state"], "finished": 0, "total": 0})
        items = result.get("items", progress.pop("items", []))
        response = {"id": row["id"], "state": row["state"], "status": result.get("status"),
                    "progress": progress, "items": items,
                    "artifacts": [{k: v for k,v in entry.items() if k != "file"} for entry in result.get("artifacts", [])],
                    "expires_at": row["ended"] + limits.retention_seconds if row["ended"] is not None else None,
                    "error": read_result(directory, "failure.json", None)}
        return JSONResponse(response, headers={"Cache-Control": "no-store"})

    @app.get("/v1/jobs/{job_id}/report")
    def report(row=Depends(authorized)):
        return download(finished(row) / "report.json", "report.json", "application/json")

    @app.get("/v1/jobs/{job_id}/artifacts/{artifact_id}")
    def artifact(artifact_id: str, row=Depends(authorized)):
        directory = finished(row)
        for entry in read_result(directory, "result.json", {})["artifacts"]:
            if entry["id"] == artifact_id:
                return download(directory / entry["file"], Path(entry["name"]).name)
        raise HTTPException(404, "Artifact unavailable.")

    @app.get("/v1/jobs/{job_id}/download")
    def bundle(row=Depends(authorized)):
        return download(finished(row) / "downloads.zip", "msc-results.zip", "application/zip")

    schema = app.openapi()
    model = Submission.model_json_schema(ref_template="#/components/schemas/{model}")
    schema["components"]["schemas"].update(model.pop("$defs", {}))
    schema["components"]["schemas"]["Submission"] = model
    schema["paths"]["/v1/jobs"]["post"]["requestBody"] = {"required": True, "content": {
        "application/json": {"schema": {"$ref": "#/components/schemas/Submission"}},
        "multipart/form-data": {"schema": {"type": "object", "required": ["request"], "properties": {
            "request": {"type": "string", "description": "JSON-encoded Submission"},
            "files": {"type": "array", "items": {"type": "string", "format": "binary"}}}}}}}
    for suffix, media in (("download", "application/zip"), ("artifacts/{artifact_id}", "application/octet-stream"),
                          ("report", "application/json")):
        endpoint = schema["paths"]["/v1/jobs/{job_id}/" + suffix]["get"]
        model = {"type": "object"} if suffix == "report" else {"type": "string", "format": "binary"}
        endpoint["responses"]["200"]["content"] = {media: {"schema": model}}
        endpoint["responses"]["409"] = {"description": "Job has no finished report"}
    return app


def download(path, name, media="application/octet-stream"):
    return FileResponse(path, media_type=media, filename=name,
                        headers={"Cache-Control": "private, no-store", "X-Content-Type-Options": "nosniff"})


def main():
    import uvicorn
    uvicorn.run(create_app(), host="0.0.0.0", port=int(os.environ.get("MSC_PORT", "8080")), workers=1)


if __name__ == "__main__":
    main()
