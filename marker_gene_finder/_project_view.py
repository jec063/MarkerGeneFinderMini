"""Streamlit project controls. Never replace an existing project on import."""
import sqlite3
from csv import Error as CSVError

import altair as alt
import pandas as pd
import streamlit as st

from ._library import library_path, restore_revision, revisions, save_revision
from ._audit import audit_report
from ._projects import annotate, search, comparison, digest, label, metadata, pack, snapshot, unpack, validate_run


def commit_project(name, runs):
    projects = st.session_state.setdefault("projects", {})
    if name not in projects and len(projects) >= 5:
        raise ValueError("Five projects are open. Download your work before starting a new session.")
    projects[name] = runs
    st.session_state["active_project"] = name


def save_controls(settings, results):
    with st.container(border=True):
        st.subheader("Save a project snapshot")
        st.caption("Snapshots keep results and settings in this session. Open Projects to save a copy before closing.")
        name = st.text_input("Project name", st.session_state.get("active_project", "My project"), max_chars=80)
        projects = st.session_state.get("projects", {})
        previous = projects.get(name.strip(), [])
        title = st.text_input("Snapshot name", f"Run {len(previous) + 1}", max_chars=80,
                              key=f"snapshot_{len(previous)}")
        if st.button("Save snapshot"):
            try:
                name = label(name)
                run = snapshot(title, settings, results)
                updated = [*previous, run]
                pack(name, updated)
                validate_run(run)
                commit_project(name, updated)
            except (CSVError, ValueError) as error:
                st.error(str(error))
            else:
                st.success("Snapshot saved. Open Projects to compare or download.")


def library_controls(path, projects):
    with st.expander("Local library", expanded=not projects):
        st.caption("Private installation only. Revisions are stored on the machine running Streamlit. "
                   "Anyone with access to this server can open them.")
        try:
            records = revisions(path)
            if not records:
                st.info("Save a project revision below to return to it in a later session.")
                return
            labels = {i: f"#{i} · {name} · {date[:19]} UTC" for i, name, date in records}
            number = st.selectbox("Saved revisions", list(labels), format_func=labels.get)
            alias = st.text_input("Optional copy name", max_chars=80)
            if st.button("Restore revision"):
                name, runs = restore_revision(path, number)
                name = label(alias) if alias else name
                if name in projects:
                    raise ValueError("Project already open. Choose a copy name.")
                commit_project(name, runs)
                st.session_state["project_picker"] = name
                st.session_state["project_query"] = ""
                st.success("Revision restored. Changes remain in this session until you save again.")
        except (OSError, sqlite3.Error, ValueError) as error:
            st.error("Could not open the library revision.")
            st.text(str(error))


def show_projects():
    st.header("Projects")
    path = library_path()
    st.caption("Up to 5 open projects · 20 snapshots and 16 MiB per project. "
               "Archives include settings, filenames and results.")
    if path is None:
        st.caption("Session only. Download your project before leaving.")
    projects = st.session_state.setdefault("projects", {})
    if path:
        library_controls(path, projects)
    with st.expander("Open a project file", expanded=not projects and not path):
        upload = st.file_uploader("Project archive", type=["json"])
        alias = st.text_input("Open under a different name (optional)", max_chars=80)
        if st.button("Open project", disabled=upload is None):
            try:
                name, runs = unpack(upload.getvalue())
                name = label(alias) if alias else name
                if name in projects:
                    raise ValueError("Project already open. Choose a different name.")
                commit_project(name, runs)
                st.session_state["project_picker"] = name
                st.session_state["project_query"] = ""
            except ValueError as error:
                st.error("Could not open project.")
                st.text(str(error))
            else:
                st.success("Checksum matched. Project opened.")
    if not projects:
        st.info("In Marker finder, run an analysis and use Save a project snapshot under the results.")
        return
    query = st.text_input("Search open projects", key="project_query",
                          placeholder="Project, snapshot, input filename or note")
    options = search(projects, query)
    if not options:
        st.info("No matching projects. Clear the search to see all open projects.")
        return
    if st.session_state.get("project_picker") not in options:
        active = st.session_state["active_project"]
        st.session_state["project_picker"] = active if active in options else options[0]
    picker, download = st.columns([2, 1], vertical_alignment="bottom")
    name = picker.selectbox("Current project", options, key="project_picker")
    st.session_state["active_project"] = name
    runs = projects[name]
    with st.expander("Edit snapshot notes"):
        choice = st.selectbox("Annotate snapshot", [r["name"] for r in runs], index=len(runs)-1)
        run = next(r for r in runs if r["name"] == choice)
        key = digest(str((name, choice)).encode())
        note = st.text_area("Snapshot note", value=run.get("note", ""), max_chars=500, key=key)
        if st.button("Save note"):
            try:
                runs = annotate(name, runs, choice, note)
            except ValueError as error:
                st.error(str(error))
            else:
                commit_project(name, runs)
                st.success("Note saved. Download the updated project to keep this change.")
    archive = pack(name, runs)
    download.download_button("Download project JSON", archive, "cellcopilot-project.json", "application/json")
    if path and st.button("Save local revision"):
        try:
            number, added = save_revision(path, name, runs)
        except (OSError, sqlite3.Error, ValueError) as error:
            st.error("Could not save this revision. Download the project JSON to keep a copy.")
            st.text(str(error))
        else:
            st.session_state["library_notice"] = (
                f"Saved local revision #{number}." if added else f"Already saved as revision #{number}."
            )
            st.rerun()
    if "library_notice" in st.session_state:
        st.success(st.session_state.pop("library_notice"))
    st.subheader("Snapshot history")
    history = []
    for run in runs:
        doc = metadata(run)
        history.append({"Snapshot": run["name"], "Saved (UTC)": run["saved"][:19].replace("T", " "),
                        "Input": str(doc["settings"].get("input_file", "")),
                        "Version": doc["app_version"], "Result rows": doc["settings"]["marker_rows"],
                        "CSV SHA-256": digest(run["results"].encode())[:12], "Note": run.get("note", "")})
    timeline = alt.Chart(pd.DataFrame(history)).mark_bar(cornerRadiusEnd=4, size=23).encode(
        y=alt.Y("Snapshot:N", sort=None, title=None, axis=alt.Axis(labelLimit=180)),
        x=alt.X("Result rows:Q", title="Result rows in save order", axis=alt.Axis(tickMinStep=1)),
        color=alt.Color("Input:N", legend=None, scale=alt.Scale(scheme="tableau10")),
        tooltip=["Snapshot:N", "Saved (UTC):N", "Input:N", "Result rows:Q", "Note:N"],
    ).properties(height=alt.Step(34))
    st.altair_chart(timeline, use_container_width=True, theme=None)
    st.dataframe(history, hide_index=True, use_container_width=True)
    by_name = {run["name"]: run for run in runs}
    names = list(by_name)
    if len(names) > 1:
        st.subheader("Compare snapshots")
        a, b = st.columns(2)
        before = a.selectbox("Before", names, index=len(names)-2)
        after = b.selectbox("After", [n for n in reversed(names) if n != before])
        diff = comparison(by_name[before], by_name[after])
        with st.container(border=True):
            for col, title, value in zip(st.columns(3), ["Input files", "Result CSVs", "Row change"],
                                         ["Identical" if diff["same_input"] else "Different",
                                          "Identical" if diff["same_results"] else "Different",
                                          f"{diff['delta']:+,}"]):
                col.metric(title, value)
        st.download_button("Download audit report", audit_report(name, runs, names.index(before), names.index(after)),
                           "snapshot-audit.html", "text/html")
        if not diff["same_input"]:
            st.warning("Input fingerprints differ. Changes may reflect different input files.")
        if diff["changes"]:
            st.dataframe(diff["changes"], hide_index=True, use_container_width=True)
        else:
            st.caption("No differences in recorded settings.")
    else:
        after = names[0]
        st.info("Save another run to this project to compare snapshots.")
    with st.expander("Inspect and export a snapshot"):
        choice = st.selectbox("Snapshot", names, index=names.index(after))
        run = by_name[choice]
        st.text("Input SHA-256: " + metadata(run)["provenance"]["input_sha256"])
        st.text("CSV SHA-256: " + digest(run["results"].encode()))
        st.download_button("Download snapshot CSV", run["results"].encode(), "results.csv", "text/csv")
        st.download_button("Download snapshot settings", run["settings"].encode(),
                           "analysis_settings.json", "application/json")
        st.json(metadata(run), expanded=False)
