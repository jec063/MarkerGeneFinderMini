"""Studio onboarding, session isolation and durable private project revisions."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sqlite3

import pytest
from streamlit.testing.v1 import AppTest

from marker_gene_finder._library import library_path, restore_revision, revisions, save_revision
from marker_gene_finder._projects import annotate, digest, encode, snapshot
from marker_gene_finder.settings import build_settings_document

APP = Path(__file__).resolve().parents[1] / "app.py"


@pytest.fixture
def runs():
    doc = build_settings_document({"marker_rows": 0, "input_file": "sample.csv"})
    doc["provenance"] = {"input_sha256": digest(b"sample")}
    return [snapshot("Test", encode(doc), b"cluster,gene,rank\n")]


def test_home_and_default_storage(monkeypatch):
    monkeypatch.delenv("CELLCOPILOT_LIBRARY", raising=False)
    assert library_path() is None
    app = AppTest.from_file(APP, default_timeout=30).run()
    assert app.sidebar.radio(key="workspace").value == "Home"
    assert not app.exception
    next(b for b in app.button if b.label == "Load example data").click().run()
    assert app.checkbox(key="use_example_data").value
    next(b for b in app.button if b.label == "Find marker genes").click().run()
    next(b for b in app.button if b.label == "Save snapshot").click().run()
    app.radio(key="workspace").set_value("Home").run()
    next(b for b in app.button if b.label == "Resume project").click().run()
    assert not app.exception
    assert app.selectbox(key="project_picker").value == "My project"
    assert not any(b.label == "Save local revision" for b in app.button)
    assert not any(e.label == "Local library" for e in app.expander)


def test_private_revisions(tmp_path, runs, monkeypatch):
    monkeypatch.setenv("CELLCOPILOT_LIBRARY", str(tmp_path / "library"))
    path = library_path()
    assert revisions(path) == [] and not path.exists()
    assert save_revision(path, "A", runs) == (1, True)
    assert save_revision(path, "A", runs) == (1, False)
    newer = annotate("A", runs, "Test", "edited")
    assert save_revision(path, "A", newer) == (2, True)
    assert [row[0] for row in revisions(path)] == [2, 1]
    assert restore_revision(path, 1) == ("A", runs)
    assert restore_revision(path, 2) == ("A", newer)
    app = AppTest.from_file(APP, default_timeout=30)
    app.session_state["workspace"] = "Projects"
    app.run()
    next(b for b in app.button if b.label == "Restore revision").click().run()
    assert not app.exception
    assert app.session_state["projects"]["A"] == newer


def test_concurrent_identical_saves(tmp_path, runs):
    path = tmp_path / "studio.sqlite3"
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(lambda _: save_revision(path, "A", runs), range(6)))
    assert sum(created for _, created in results) == 1
    assert len(revisions(path)) == 1


def test_invalid_revisions(tmp_path, runs):
    path = tmp_path / "studio.sqlite3"
    save_revision(path, "A", runs)
    with sqlite3.connect(path) as db:
        db.execute("UPDATE revisions SET archive=?", (b"modified",))
    with pytest.raises(ValueError, match="checksum"):
        restore_revision(path, 1)
    with pytest.raises(ValueError, match="not found"):
        restore_revision(path, 2)
    with pytest.raises(ValueError):
        save_revision(path, "A", [dict(runs[0], results="bad")])
    assert len(revisions(path)) == 1
