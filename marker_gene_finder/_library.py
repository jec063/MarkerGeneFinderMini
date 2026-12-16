"""Explicit saves for a private, single-user Streamlit installation."""
from contextlib import closing, contextmanager
from datetime import datetime, timezone
import os
from pathlib import Path
import sqlite3

from ._projects import digest, pack, unpack


def library_path():
    folder = os.environ.get("CELLCOPILOT_LIBRARY", "").strip()
    if folder:
        return Path(folder).expanduser() / "studio.sqlite3"
    return None


@contextmanager
def database(path):
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with closing(sqlite3.connect(path, timeout=5)) as db, db:
        db.execute("""CREATE TABLE IF NOT EXISTS revisions (
            id INTEGER PRIMARY KEY, name TEXT NOT NULL, saved TEXT NOT NULL,
            checksum TEXT NOT NULL UNIQUE, archive BLOB NOT NULL)""")
        yield db


def save_revision(path, name, runs):
    payload = pack(name, runs)
    unpack(payload)
    checksum = digest(payload)
    with database(path) as db:
        added = db.execute(
            """INSERT INTO revisions(name, saved, checksum, archive) VALUES (?, ?, ?, ?)
               ON CONFLICT(checksum) DO NOTHING""",
            (name, datetime.now(timezone.utc).isoformat(timespec="seconds"), checksum, payload),
        ).rowcount
        number, = db.execute("SELECT id FROM revisions WHERE checksum=?", (checksum,)).fetchone()
    return number, bool(added)


def revisions(path):
    if not path.exists():
        return []
    with database(path) as db:
        return db.execute("SELECT id, name, saved FROM revisions ORDER BY id DESC").fetchall()


class MissingRevision(ValueError, LookupError):
    """Requested revision is absent."""


def restore_revision(path, number):
    with database(path) as db:
        row = db.execute("SELECT checksum, archive FROM revisions WHERE id=?", (number,)).fetchone()
    if not row:
        raise MissingRevision("Revision not found.")
    checksum, payload = row
    if not isinstance(payload, bytes) or digest(payload) != checksum:
        raise ValueError("The saved revision failed its checksum check.")
    return unpack(payload)
