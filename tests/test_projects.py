"""Projects preserve exact exports and reject incomplete or modified archives."""
from io import BytesIO
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from marker_gene_finder._projects import (
    MAX_BYTES, comparison, digest, encode, pack, snapshot, unpack,
)
from marker_gene_finder.settings import build_settings_document


def example(name="Baseline", source=b"input", rows=1):
    doc = build_settings_document({"marker_rows": rows, "input_file": "data.csv"})
    doc["provenance"] = {"input_sha256": digest(source)}
    return snapshot(name, encode(doc), b"cluster,gene,rank\n" + b"0,A,1\n" * rows)


def test_project_round_trip():
    runs = [example(), example("Empty", rows=0)]
    archive = pack("Test Δ", runs)
    assert unpack(archive) == ("Test Δ", runs)
    assert pack(*unpack(archive)) == archive
    diff = comparison(*runs)
    assert diff["same_input"] and not diff["same_results"]
    assert diff["delta"] == -1
    assert diff["changes"] == [{"Field": "marker_rows", "Before": "1", "After": "0"}]


def test_file_fingerprint_is_independent_of_filename_and_results():
    diff = comparison(example(), example(source=b"other"))
    assert not diff["same_input"] and diff["same_results"]
    assert not diff["changes"]


@pytest.mark.parametrize("payload", [b"[]", b"{", b'{"project":null}', b"x" * (MAX_BYTES+1)])
def test_invalid_project(payload):
    with pytest.raises(ValueError):
        unpack(payload)


def test_tamper_detection():
    with pytest.raises(ValueError, match="checksum"):
        unpack(pack("Runs", [example()]).replace(b"Baseline", b"Tampered"))


@pytest.mark.parametrize("updates", [
    {"results": "cluster,gene,rank\n"}, {"results": "other\n1\n"},
    {"settings": "{}"}, {"saved": "not a timestamp"}, {"name": " "},
])
def test_invalid_snapshot_with_matching_checksum(updates):
    with pytest.raises(ValueError):
        unpack(pack("Runs", [dict(example(), **updates)]))


def test_limits():
    with pytest.raises(ValueError, match="different"):
        pack("Test", [example(), example()])
    with pytest.raises(ValueError, match="20"):
        pack("Test", [example(str(i)) for i in range(21)])


def test_session_and_failed_import(monkeypatch):
    app = AppTest.from_file(Path(__file__).resolve().parents[1] / "app.py", default_timeout=45)
    app.run()
    app.radio(key="workspace").set_value("Marker finder").run()
    app.checkbox(key="use_example_data").check().run()
    def click(label):
        next(b for b in app.button if b.label == label).click().run()
        assert not app.exception
    click("Find marker genes")
    click("Save snapshot")
    first = app.session_state["projects"]["My project"][0]
    assert first["results"] == app.session_state["marker_results"].to_csv(index=False)
    app.number_input(key="top_n").set_value(1).run()
    click("Find marker genes")
    click("Save snapshot")
    app.radio(key="workspace").set_value("Projects").run()
    assert not app.exception
    assert [m.value for m in app.metric] == ["Identical", "Different", "-4"]
    original = pack("My project", app.session_state["projects"]["My project"])
    monkeypatch.setattr("streamlit.file_uploader", lambda *a, **k: BytesIO(b"bad"))
    app.run()
    click("Open project")
    assert app.error
    assert original == pack("My project", app.session_state["projects"]["My project"])
