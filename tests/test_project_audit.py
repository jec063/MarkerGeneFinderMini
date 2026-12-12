"""Backward compatibility, audit exports and offline integrity checks."""
import json
from pathlib import Path
import subprocess
import sys

import pytest

from marker_gene_finder._audit import audit_report
from marker_gene_finder._projects import annotate, digest, encode, pack, search, snapshot, unpack
from marker_gene_finder.settings import build_settings_document
from marker_gene_finder import verify_project


@pytest.fixture
def runs():
    result = []
    for name, data in [("Start", b"input"), ("Review", b"other")]:
        doc = build_settings_document({"marker_rows": 0, "input_file": "Sample.csv"})
        doc["provenance"] = {"input_sha256": digest(data)}
        result.append(snapshot(name, encode(doc), b"cluster,gene,rank\n"))
    return result


def test_legacy_round_trip_and_note_removal(runs):
    legacy = pack("One", runs)
    assert json.loads(legacy)["project"]["format"] == "cellcopilot-project-v1"
    changed = annotate("One", unpack(legacy)[1], "Review", "Saved ✓")
    payload = pack("One", changed)
    assert json.loads(payload)["project"]["format"] == "cellcopilot-project-v2"
    assert unpack(payload)[1][1] == {**runs[1], "note": "Saved ✓"}
    assert "note" not in runs[1]
    assert pack("One", annotate("One", changed, "Review", "")) == legacy
    with pytest.raises(ValueError, match="checksum"):
        unpack(payload.replace(b"Saved", b"Other"))


def test_long_note_rejected(runs):
    with pytest.raises(ValueError, match="500"):
        annotate("One", runs, "Start", "x" * 501)
    assert "note" not in runs[0]


@pytest.mark.parametrize("query", ["REview", " sample.CSV ", "paPer", "test note"])
def test_search_metadata(runs, query):
    projects = {"Paper": annotate("Paper", runs, "Start", "Test note")}
    assert search(projects, query) == ["Paper"]
    assert search(projects, "no such text") == []


def test_report_escaping_and_zero_rows(runs):
    changed = annotate("One", runs, "Start", "<script>alert(1)</script>")
    report = audit_report("A & B", changed, 0, 1)
    assert "&lt;script&gt;" in report and "A &amp; B" in report
    assert "<script>" not in report and "Input files differ" in report
    assert "No recorded field changes" in report and "Result CSVs match" in report


def test_isolated_cli(tmp_path, runs):
    project = tmp_path / "project.json"
    source = tmp_path / "input.csv"
    source.write_bytes(b"input")
    project.write_bytes(pack("One", annotate("One", runs, "Review", "Changed")))

    def check(*args):
        return subprocess.run([sys.executable, "-IS", verify_project.__file__, project, *args],
                              capture_output=True, text=True, cwd=tmp_path)

    assert json.loads(check().stdout)["input"] == "unchecked"
    assert check("--input", source).returncode == 1
    assert check("--snapshot", "missing").returncode == 1
    result = check("--input", source, "--snapshot", "Start")
    assert result.returncode == 0 and json.loads(result.stdout)["input"] == "matched"
    project.write_bytes(project.read_bytes().replace(b"Changed", b"Altered"))
    assert check().returncode == 1


def test_notes_workspace(runs):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(Path(__file__).resolve().parents[1] / "app.py", default_timeout=30)
    app.session_state["workspace"] = "Projects"
    app.session_state["projects"] = {"Example": runs}
    app.session_state["active_project"] = "Example"
    app.run()
    app.text_area[0].set_value("Data review")
    next(button for button in app.button if button.label == "Save note").click().run()
    assert not app.exception
    assert app.session_state["projects"]["Example"][1]["note"] == "Data review"
    app.text_input(key="project_query").set_value("unmatched").run()
    assert "No matching projects" in app.info[0].value
    app.text_input(key="project_query").set_value("DATA REVIEW").run()
    assert not app.exception
    assert any(b.label == "Download audit report" for b in app.get("download_button"))
