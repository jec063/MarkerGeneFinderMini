"""Run inside the built image with Python on stdin, using only container loopback."""
import json
import os
from secrets import token_hex
import subprocess
import sys
from time import sleep
from urllib.error import URLError
from urllib.request import Request, urlopen

from marker_gene_finder.verify_project import digest, encode, pack, snapshot

assert os.getuid() != 0
os.environ["CELLCOPILOT_TOKEN"] = token_hex(32)
headers = {"Authorization": "Bearer " + os.environ["CELLCOPILOT_TOKEN"], "Content-Type": "application/json"}
base = "http://127.0.0.1:8000"
server = subprocess.Popen([sys.executable, "-m", "uvicorn", "marker_gene_finder.project_api:create_app",
                           "--factory", "--host", "127.0.0.1", "--port", "8000"])
try:
    for attempt in range(60):
        try:
            with urlopen(base + "/health", timeout=2) as response:
                assert json.load(response)["status"] == "ok"
            break
        except URLError:
            sleep(.25)
    else:
        raise RuntimeError("Service did not start")
    with urlopen(base + "/docs", timeout=5) as response:
        assert b"swagger-ui" in response.read()
    doc = {"schema_name": "marker-gene-finder-analysis-settings", "schema_version": 2,
           "app_version": "5.1.0", "settings": {"marker_rows": 0},
           "provenance": {"input_sha256": digest(b"synthetic")}}
    payload = pack("Example", [snapshot("First", encode(doc), b"cluster,gene,rank\n")])
    with urlopen(Request(base + "/v1/revisions", payload, headers), timeout=5) as response:
        assert response.status == 201
        location = response.headers["Location"]
    with urlopen(Request(base + location, headers=headers), timeout=5) as response:
        assert response.read() == payload
    print("Non-root container and HTTP archive round trip passed")
finally:
    server.terminate()
    server.wait(timeout=10)
