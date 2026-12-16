"""Exercise the HTTP boundary and round-trip archives through Studio's library."""
import sqlite3
from secrets import token_hex

import pytest
from fastapi.testclient import TestClient

from marker_gene_finder import project_api
from marker_gene_finder._library import library_path, restore_revision
from marker_gene_finder._projects import digest, encode, pack, snapshot
from marker_gene_finder.settings import build_settings_document


@pytest.fixture
def client(monkeypatch, tmp_path):
    token = token_hex(32)
    monkeypatch.setenv("CELLCOPILOT_TOKEN", token)
    monkeypatch.setenv("CELLCOPILOT_LIBRARY", str(tmp_path))
    with TestClient(project_api.create_app()) as session:
        session.headers.update({"Authorization": f"Bearer {token}", "Content-Type": "application/json"})
        yield session


def archive(name):
    doc = build_settings_document({"marker_rows": 0})
    doc["provenance"] = {"input_sha256": digest(b"example")}
    return pack(name, [snapshot("First", encode(doc), b"cluster,gene,rank\n")])


def test_no_default_credentials(monkeypatch):
    monkeypatch.delenv("CELLCOPILOT_LIBRARY", raising=False)
    monkeypatch.delenv("CELLCOPILOT_TOKEN", raising=False)
    with pytest.raises(RuntimeError):
        project_api.create_app()


def test_private_endpoints(client):
    del client.headers["Authorization"]
    assert client.get("/health").is_success
    assert client.get("/docs").is_success
    assert "security" in client.get("/openapi.json").json()["paths"]["/v1/revisions"]["post"]
    assert client.get("/v1/revisions").status_code == 401
    assert client.get("/v1/revisions/1").status_code == 401
    assert client.post("/v1/revisions", content=b"{}").status_code == 401
    assert client.get("/v1/revisions", headers={"Authorization": "Bearer wrong"}).status_code == 401
    assert not library_path().exists()


def test_store_and_retrieve(client):
    data = archive("Example")
    first = client.post("/v1/revisions", content=data)
    assert first.status_code == 201
    assert first.json() == {"id": 1, "created": True, "sha256": digest(data)}
    repeat = client.post("/v1/revisions", content=data)
    assert repeat.status_code == 200 and repeat.json()["created"] is False
    assert client.get(first.headers["location"]).content == data
    assert pack(*restore_revision(library_path(), 1)) == data
    client.post("/v1/revisions", content=archive("Other"))
    newest = client.get("/v1/revisions?limit=1").json()
    assert [row["id"] for row in newest] == [2]
    assert client.get("/v1/revisions?before=2").json()[0]["name"] == "Example"
    assert client.get("/v1/revisions?limit=0").status_code == 422
    assert client.get("/v1/revisions/9").status_code == 404
    with sqlite3.connect(library_path()) as db:
        db.execute("UPDATE revisions SET archive=?", (b"changed",))
    assert client.get("/v1/revisions/1").status_code == 409


def test_reject_invalid_uploads(client, monkeypatch):
    data = archive("test")
    assert client.post("/v1/revisions", content=data.replace(b"test", b"edit")).status_code == 422
    assert client.post("/v1/revisions", content=data, headers={"Content-Type": "text/plain"}).status_code == 415
    monkeypatch.setattr(project_api, "MAX_BYTES", 8)
    assert client.post("/v1/revisions", content=data).status_code == 413
    assert client.get("/v1/revisions").json() == []
