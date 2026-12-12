"""Session project archives. Validate before committing an import to session state."""
import csv
from datetime import datetime, timezone
from hashlib import sha256
from io import StringIO
import json
import re

from .settings import load_analysis_settings, SETTINGS_SCHEMA_NAME, SETTINGS_SCHEMA_VERSION

MAX_BYTES = 16 * 1024 * 1024
MAX_RUNS = 20
FORMAT = "cellcopilot-project-v1"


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
    if not isinstance(run, dict) or set(run) != {"name", "saved", "settings", "results"}:
        raise ValueError("Incomplete snapshot.")
    if not all(isinstance(v, str) for v in run.values()):
        raise ValueError("Invalid snapshot values.")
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
            or not re.fullmatch("[0-9a-f]{64}", str(doc["provenance"].get("input_sha256")))):
        raise ValueError("Missing settings or input fingerprint.")
    encode(doc)  # Reject non-finite JSON numbers and malformed Unicode.
    load_analysis_settings(run["settings"].encode())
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
    project = dict(format=FORMAT, name=label(name), snapshots=runs)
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
        if project["format"] != FORMAT or not isinstance(project["snapshots"], list):
            raise ValueError("Unsupported project format.")
        runs = project["snapshots"]
        if not 1 <= len(runs) <= MAX_RUNS:
            raise ValueError("A project holds 1–20 snapshots.")
        for run in runs:
            validate_run(run)
        name = label(project["name"])
        pack(name, runs)
        return name, runs
    except (KeyError, TypeError, AttributeError, IndexError, csv.Error, RecursionError,
            OverflowError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError("Invalid project file.") from exc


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
