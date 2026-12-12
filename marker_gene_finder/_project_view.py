"""Streamlit project controls. Never replace an existing project on import."""
from csv import Error as CSVError

import streamlit as st

from ._projects import comparison, digest, label, metadata, pack, snapshot, unpack, validate_run


def commit_project(name, runs):
    projects = st.session_state.setdefault("projects", {})
    if name not in projects and len(projects) >= 5:
        raise ValueError("Five projects are open. Download your work before starting a new session.")
    projects[name] = runs
    st.session_state["active_project"] = name


def save_controls(settings, results):
    with st.container(border=True):
        st.subheader("Save a project snapshot")
        st.caption("Snapshots keep results and settings in this session. Download the project in Projects before closing.")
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


def show_projects():
    st.header("Projects")
    st.caption("Session only · Up to 5 projects · 20 snapshots and 16 MiB per project. "
               "Download before leaving. Archives include settings, filenames and results.")
    projects = st.session_state.setdefault("projects", {})
    with st.expander("Open a project file", expanded=not projects):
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
            except ValueError as error:
                st.error("Could not open project.")
                st.text(str(error))
            else:
                st.success("Checksum matched. Project opened.")
    if not projects:
        st.info("In Marker finder, run an analysis and use Save a project snapshot under the results.")
        return
    st.session_state.setdefault("project_picker", st.session_state["active_project"])
    picker, download = st.columns([2, 1], vertical_alignment="bottom")
    name = picker.selectbox("Current project", list(projects), key="project_picker")
    st.session_state["active_project"] = name
    runs = projects[name]
    archive = pack(name, runs)
    download.download_button("Download project JSON", archive, "cellcopilot-project.json", "application/json")
    st.subheader("Snapshot history")
    history = []
    for run in runs:
        doc = metadata(run)
        history.append({"Snapshot": run["name"], "Saved (UTC)": run["saved"][:19].replace("T", " "),
                        "Input": str(doc["settings"].get("input_file", "")),
                        "Version": doc["app_version"], "Result rows": doc["settings"]["marker_rows"],
                        "CSV SHA-256": digest(run["results"].encode())[:12]})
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
