"""Session projects with validation of portable Streamlit settings."""
import json

from . import verify_project as integrity
from .verify_project import MAX_BYTES, digest, encode, label, metadata, pack, snapshot
from .settings import load_analysis_settings


def validate_run(run):
    integrity.validate_run(run)
    load_analysis_settings(run["settings"].encode())


def unpack(data):
    name, runs = integrity.unpack(data)
    for run in runs:
        try:
            load_analysis_settings(run["settings"].encode())
        except (KeyError, TypeError, AttributeError, IndexError, OverflowError) as exc:
            raise ValueError("Invalid settings.") from exc
    return name, runs


def annotate(name, runs, choice, note):
    updated = []
    for run in runs:
        item = run.copy()
        if item["name"] == choice:
            item.pop("note", None)
            if note.strip():
                item["note"] = note.strip()
            validate_run(item)
        updated.append(item)
    pack(name, updated)
    return updated


def search(projects, query):
    needle = query.casefold().strip()
    return [name for name, runs in projects.items()
            if needle in name.casefold() or any(
                needle in value.casefold() for run in runs
                for value in (run["name"], run.get("note", ""),
                              str(metadata(run)["settings"].get("input_file", ""))))]


def comparison(before, after):
    docs = [metadata(run) for run in (before, after)]
    left, right = [doc["settings"] for doc in docs]
    changes = []
    for key in sorted(left.keys() | right.keys()):
        values = [json.dumps(item[key], ensure_ascii=False) if key in item else "—"
                  for item in (left, right)]
        if values[0] != values[1]:
            changes.append({"Field": key, "Before": values[0], "After": values[1]})
    return dict(same_input=docs[0]["provenance"]["input_sha256"] == docs[1]["provenance"]["input_sha256"],
                same_results=before["results"] == after["results"],
                delta=right["marker_rows"] - left["marker_rows"], changes=changes)
