"""Portable project integrity checks. Run this file directly with standard Python."""
import csv
from datetime import datetime, timezone
from hashlib import sha256
from io import StringIO
import json
import re

SETTINGS_SCHEMA_NAME = "marker-gene-finder-analysis-settings"
SETTINGS_SCHEMA_VERSION = 2

MAX_BYTES = 16 * 1024 * 1024
MAX_RUNS = 20
FORMAT = "cellcopilot-project-v1"
ANNOTATED = "cellcopilot-project-v2"


def encode(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()


def digest(data):
    return sha256(data).hexdigest()


def label(value):
    if not isinstance(value, str) or not value.strip() or len(value) > 80 or not value.isprintable():
        raise ValueError("Use a printable name of 1–80 characters.")
    return value.strip()


def snapshot(name, settings, results):
    return dict(name=label(name), saved=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                settings=settings.decode(), results=results.decode())


def metadata(run):
    return json.loads(run["settings"])


def validate_run(run):
    fields = {"name", "saved", "settings", "results"}
    if not isinstance(run, dict) or set(run) not in (fields, fields | {"note"}):
        raise ValueError("Incomplete snapshot.")
    if not all(isinstance(v, str) for v in run.values()):
        raise ValueError("Invalid snapshot values.")
    if len(run.get("note", "")) > 500:
        raise ValueError("Keep notes to 500 characters.")
    label(run["name"])
    stamp = datetime.fromisoformat(run["saved"])
    if stamp.tzinfo != timezone.utc:
        raise ValueError("Expected a UTC timestamp.")
    doc = metadata(run)
    if (not isinstance(doc, dict) or doc.get("schema_name") != SETTINGS_SCHEMA_NAME
            or doc.get("schema_version") != SETTINGS_SCHEMA_VERSION
            or not isinstance(doc.get("settings"), dict)
            or not isinstance(doc.get("app_version"), str)
            or not isinstance(doc.get("provenance"), dict)
            or not isinstance(doc["provenance"].get("input_sha256"), str)
            or not re.fullmatch("[0-9a-f]{64}", doc["provenance"]["input_sha256"])):
        raise ValueError("Missing settings or input fingerprint.")
    encode(doc)  # Reject non-finite JSON numbers and malformed Unicode.
    if type(doc["settings"].get("marker_rows")) is not int:
        raise ValueError("Expected an integer result count.")
    rows = csv.reader(StringIO(run["results"], newline=""), strict=True)
    header = next(rows, [])
    if not {"cluster", "gene", "rank"}.issubset(header):
        raise ValueError("Missing result columns.")
    count = 0
    for row in rows:
        if len(row) != len(header):
            raise ValueError("Malformed result row.")
        count += 1
    if count != doc["settings"]["marker_rows"]:
        raise ValueError("Result count differs from saved settings.")


def pack(name, runs):
    if not 1 <= len(runs) <= MAX_RUNS:
        raise ValueError("A project holds 1–20 snapshots.")
    if len({label(run["name"]) for run in runs}) != len(runs):
        raise ValueError("Choose a different snapshot name for this project.")
    version = ANNOTATED if any("note" in run for run in runs) else FORMAT
    project = dict(format=version, name=label(name), snapshots=runs)
    archive = encode(dict(project=project, sha256=digest(encode(project))))
    if len(archive) > MAX_BYTES:
        raise ValueError("Project exceeds 16 MiB. Start a smaller project.")
    return archive


def unpack(data):
    if len(data) > MAX_BYTES:
        raise ValueError("Project exceeds 16 MiB.")
    try:
        envelope = json.loads(data.decode())
        project = envelope["project"]
        if digest(encode(project)) != envelope["sha256"]:
            raise ValueError("Project checksum mismatch.")
        if project["format"] not in (FORMAT, ANNOTATED) or not isinstance(project["snapshots"], list):
            raise ValueError("Unsupported project format.")
        runs = project["snapshots"]
        if not 1 <= len(runs) <= MAX_RUNS:
            raise ValueError("A project holds 1–20 snapshots.")
        for run in runs:
            validate_run(run)
            if "note" in run and project["format"] == FORMAT:
                raise ValueError("Notes require project format v2.")
        name = label(project["name"])
        pack(name, runs)
        return name, runs
    except (KeyError, TypeError, AttributeError, IndexError, csv.Error, RecursionError,
            OverflowError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError("Invalid project file.") from exc


def main():
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description="Verify project checksum, snapshot structure and row counts.")
    parser.add_argument("archive", type=Path)
    parser.add_argument("--input", type=Path, help="Require this file to match the selected snapshots.")
    parser.add_argument("--snapshot", help="Limit input comparison and output to one exact name.")
    args = parser.parse_args()
    try:
        with args.archive.open("rb") as source:
            name, runs = unpack(source.read(MAX_BYTES + 1))
        if args.snapshot is not None:
            runs = [run for run in runs if run["name"] == args.snapshot]
            if not runs:
                raise ValueError("Snapshot not found.")
        if args.input:
            fingerprint = sha256()
            with args.input.open("rb") as source:
                for chunk in iter(lambda: source.read(1024 * 1024), b""):
                    fingerprint.update(chunk)
            for run in runs:
                if metadata(run)["provenance"]["input_sha256"] != fingerprint.hexdigest():
                    raise ValueError(f"Input mismatch for {run['name']!r}.")
    except (ValueError, OSError) as error:
        parser.exit(1, f"Verification failed: {error}\n")
    print(json.dumps({"project": name, "checksum": "matched",
                      "input": "matched" if args.input else "unchecked",
                      "snapshots": [{"name": run["name"], "csv_sha256": digest(run["results"].encode())}
                                    for run in runs]}, indent=2))


if __name__ == "__main__":
    main()
