# Private project API

Save a Studio project from a script, list revisions and download a verified copy. This optional service is for one trusted user. Keep it on loopback. Anyone with the token can read and add projects, and the SQLite files are unencrypted. Protect the library directory and keep the token out of source control. The hosted Studio does not provide this service.

## Start locally

From the repository root in an activated virtual environment, run

```bash
python -m pip install ".[api]"
export CELLCOPILOT_LIBRARY="$HOME/CellCoPilotLibrary"
export CELLCOPILOT_TOKEN="$(python -c 'import secrets;print(secrets.token_hex(32))')"
python -m uvicorn marker_gene_finder.project_api:create_app --factory --host 127.0.0.1 --port 8000
```

Use the same library directory for local Studio to see the same revisions. Startup requires a directory setting and a token with at least 32 ASCII letters or digits. Restart with a new random token to rotate it.

For Docker, set the token as above and use these commands instead of installing and running Uvicorn locally. The named volume persists separately from the host Studio library.

```bash
docker build -t studio-projects .
docker run --rm -p 127.0.0.1:8000:8000 -e CELLCOPILOT_TOKEN -v studio-library:/library studio-projects
```

Open `http://127.0.0.1:8000/docs` for interactive documentation. Choose **Authorize** and enter the token. Swagger UI may need internet access to load its assets. The schema at `/openapi.json` and the process check at `/health` are public.

## Round trip

Use a shell with the same token exported. In Studio download a project and save it as `cellcopilot-project.json`. Replace 1 with the ID from the POST receipt.

```bash
base=http://127.0.0.1:8000/v1/revisions
auth="Authorization: Bearer $CELLCOPILOT_TOKEN"
curl -fsS -H "$auth" -H 'Content-Type: application/json' --data-binary @cellcopilot-project.json "$base"
curl -fsS -H "$auth" "$base?limit=20"
curl -fsS -H "$auth" "$base/1" -o restored.json
```

* POST accepts Studio project JSON up to 16 MiB. It verifies the embedded checksum and returns an ID, a created flag and the SHA-256 of the canonical archive. A new revision returns 201. Repeating the same archive returns 200 and the existing ID.
* GET lists the newest first. Use a limit of 1 to 100 and pass the last ID as `before` for the next page.
* GET by ID verifies the stored project before downloading. Checksum verification detects corruption but cannot establish authorship.

Missing or invalid credentials return 401. Other responses include 404 for a missing revision, 409 for failed storage verification, 413 for oversized input, 422 for an invalid project and 503 for unavailable storage. There are no edit or delete routes.
