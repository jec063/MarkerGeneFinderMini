"""Private, single-user API for verified Studio revision archives."""
import os
from secrets import compare_digest
import sqlite3
from typing import Annotated

from fastapi import Depends, FastAPI, HTTPException, Path, Query, Request, Response
from fastapi.security import HTTPAuthorizationCredentials, HTTPBearer
from fastapi.concurrency import run_in_threadpool
from pydantic import BaseModel

from ._library import library_path, restore_revision, save_revision
from ._projects import MAX_BYTES, digest, pack, unpack
from .version import APP_VERSION


class Revision(BaseModel):
    id: int
    name: str
    saved: str
    sha256: str


class Receipt(BaseModel):
    id: int
    created: bool
    sha256: str


def create_app():
    """Read credentials at startup. Never use a shared default library."""
    path = library_path()
    secret = os.getenv("CELLCOPILOT_TOKEN", "")
    if not path or len(secret) < 32 or not secret.isascii() or not secret.isalnum():
        raise RuntimeError("Set CELLCOPILOT_LIBRARY and a random alphanumeric CELLCOPILOT_TOKEN of 32+ characters.")

    app = FastAPI(title="CellCoPilot Project API", version=APP_VERSION,
                  description="Private project archives only. Use a trusted local installation.")
    bearer = HTTPBearer(auto_error=False)

    def authorize(auth: Annotated[HTTPAuthorizationCredentials | None, Depends(bearer)]):
        if not auth or not compare_digest(secret.encode(), auth.credentials.encode()):
            raise HTTPException(401, "Bearer token required", headers={"WWW-Authenticate": "Bearer"})

    @app.exception_handler(sqlite3.Error)
    @app.exception_handler(OSError)
    async def unavailable(request, exc):
        return Response("Library unavailable", status_code=503)

    @app.get("/health", summary="Check process availability")
    def health():
        return {"version": APP_VERSION, "status": "ok"}

    @app.get("/v1/revisions", dependencies=[Depends(authorize)])
    def listing(limit: Annotated[int, Query(ge=1, le=100)] = 20,
                before: Annotated[int | None, Query(ge=1, le=2**63-1)] = None) -> list[Revision]:
        """List newest first. Pass the last ID as before to retrieve the next page."""
        from ._library import database
        with database(path) as db:
            rows = db.execute(
                "SELECT id,name,saved,checksum FROM revisions WHERE (? IS NULL OR id < ?) ORDER BY id DESC LIMIT ?",
                (before, before, limit),
            ).fetchall()
        return [Revision(id=i, name=n, saved=t, sha256=h) for i, n, t, h in rows]

    @app.post("/v1/revisions", dependencies=[Depends(authorize)], status_code=201,
              responses={200: {"model": Receipt, "description": "Already saved"}},
              openapi_extra={"requestBody": {"required": True, "content": {
                  "application/json": {"schema": {"type": "object", "required": ["project", "sha256"],
                  "properties": {"project": {"type": "object"}, "sha256": {"type": "string"}}}}}}})
    async def store(request: Request, response: Response) -> Receipt:
        """Save a complete Studio project JSON (16 MiB maximum). Identical saves reuse the ID."""
        if request.headers.get("content-type", "").split(";")[0].strip().lower() != "application/json":
            raise HTTPException(415, "Expected application/json")
        data = bytearray()
        async for chunk in request.stream():
            if len(data) + len(chunk) > MAX_BYTES:
                raise HTTPException(413, "Project exceeds 16 MiB")
            data.extend(chunk)

        def persist():
            name, runs = unpack(data)
            number, added = save_revision(path, name, runs)
            return Receipt(id=number, created=added, sha256=digest(pack(name, runs)))

        try:
            receipt = await run_in_threadpool(persist)
        except ValueError:
            raise HTTPException(422, "Invalid project or checksum") from None
        response.status_code = 201 if receipt.created else 200
        response.headers["Location"] = f"/v1/revisions/{receipt.id}"
        return receipt

    @app.get("/v1/revisions/{number}", dependencies=[Depends(authorize)])
    def download(number: Annotated[int, Path(ge=1, le=2**63-1)]) -> Response:
        """Download a checked revision as a Studio project file."""
        try:
            name, runs = restore_revision(path, number)
        except LookupError:
            raise HTTPException(404, "Revision not found") from None
        except ValueError:
            raise HTTPException(409, "Stored revision failed verification") from None
        return Response(pack(name, runs), media_type="application/json", headers={
            "Content-Disposition": f'attachment; filename="revision-{number}.json"',
            "Cache-Control": "no-store",
        })

    return app
