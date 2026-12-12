"""Studio navigation, sample preview and session shortcuts."""
from base64 import b64encode
import csv
from io import BytesIO
from pathlib import Path

from PIL import Image, ImageDraw
import streamlit as st

from ._library import library_path
from .version import APP_VERSION

PAGES = ["Home", "Marker finder", "UMAP explorer", "Data quality", "Projects"]


@st.cache_data(show_spinner=False)
def preview(contents):
    rows = list(csv.DictReader(contents.decode().splitlines()))
    palette = ["#79e9d8", "#ffbb75", "#95aaff", "#f881ac", "#d2f493", "#70c8ff", "#c29afa", "#ffe697"]
    colors = dict(zip(sorted({r["Cluster"] for r in rows}), palette))
    x, y = ([float(r[key]) for r in rows] for key in ("UMAP1", "UMAP2"))
    xmin, ymax = min(x), max(y)
    scale = min(680 / (max(x) - xmin), 520 / (ymax - min(y)))
    image = Image.new("RGBA", (720, 560))
    draw = ImageDraw.Draw(image)
    for row, u, v in zip(rows, x, y):
        a, b = 20 + (u - xmin) * scale, 20 + (ymax - v) * scale
        draw.ellipse((a-4, b-4, a+4, b+4), fill=colors[row["Cluster"]])
    buffer = BytesIO()
    image.save(buffer, format="PNG")
    return b64encode(buffer.getvalue()).decode()


def navigate(page, example=False, project=None):
    st.session_state["workspace"] = page
    if example:
        st.session_state["use_example_data"] = True
    if project:
        st.session_state["active_project"] = project
        st.session_state["project_picker"] = project
        st.session_state["project_query"] = ""


def navigation():
    with st.sidebar:
        st.markdown("### :material/hub: CellCoPilot")
        st.caption(f"Version {APP_VERSION}")
        page = st.radio("Workspace", PAGES, key="workspace")
        projects = st.session_state.get("projects", {})
        storage = "Local library enabled" if library_path() else "Session storage"
        count = len(projects)
        st.caption(f"{storage} · {count} open project{'s' if count != 1 else ''}")
        with st.expander("Studio guide"):
            st.write("Start with a sample from Home. Save a snapshot under the results, "
                     "then visit Projects to compare runs and download your work.")
            st.caption("For dark mode, open the Streamlit menu → Settings → Theme → Dark.")
        if page == "Marker finder":
            st.caption("Save a snapshot before switching workspaces. Unsaved results will close.")
        st.divider()
    if page != "Marker finder":
        for key in ("marker_results", "analysis_settings"):
            st.session_state.pop(key, None)
    return page


def home(folder: Path):
    image = preview((folder / "pbmc_umap.csv").read_bytes())
    st.html(f"""
    <style>
    .studio-banner{{display:flex;align-items:center;justify-content:space-between;gap:12px;
        padding:26px 5%;border-radius:20px;background:radial-gradient(ellipse at 90% 50%,#155065,#10253d 70%);
        color:#fff;font-family:inherit}}
    .studio-copy{{max-width:540px}}.studio-banner strong{{font-size:clamp(30px,4vw,52px);
        letter-spacing:-1.6px;line-height:1.08;display:block;margin:14px 0}}
    .studio-banner span{{font-size:12px;font-weight:700;letter-spacing:2px;color:#84ebd9}}
    .studio-banner p{{font-size:17px;color:#daebf3;line-height:1.55;margin:0}}
    .studio-banner figure{{margin:0;text-align:center;width:32%;min-width:205px}}
    .studio-banner img{{width:100%;height:195px;object-fit:contain}}
    .studio-banner figcaption{{font-size:12px;color:#c6e2ea}}
    @media(max-width:670px){{.studio-banner{{flex-direction:column;padding:24px}}
    .studio-banner img{{height:120px}}.studio-banner figure{{width:100%}}}}
    </style>
    <div class="studio-banner"><div class="studio-copy"><span>MARKER GENE FINDER MINI</span>
    <strong role="heading" aria-level="1">CellCoPilot Studio</strong>
    <p>Explore cell clusters, review marker results and keep a record of each run.</p></div>
    <figure><img alt="Eight clusters in the PBMC3k sample" src="data:image/png;base64,{image}">
    <figcaption>PBMC3k · 2,638 cells · 8 clusters</figcaption></figure></div>""")
    st.subheader("Choose a workspace")
    cards = [
        ("biotech", "Marker finder", "Start with the example or upload a CSV or H5AD file.", "Open finder"),
        ("scatter_plot", "UMAP explorer", "Compare two maps and build a dashboard for offline viewing.", "Explore maps"),
        ("monitoring", "Data quality", "Review sample quality thresholds and export flagged cells.", "Review quality"),
    ]
    for column, (icon, page, desc, action) in zip(st.columns(3), cards):
        with column.container(border=True):
            st.markdown(f"#### :material/{icon}: {page}")
            st.write(desc)
            st.button(action, on_click=navigate, args=(page,), use_container_width=True)
    projects = st.session_state.get("projects", {})
    with st.container(border=True):
        left, right = st.columns([2, 1], vertical_alignment="center")
        if projects:
            left.subheader("Resume a project")
            names = list(projects)
            active = st.session_state.get("active_project")
            chosen = left.selectbox("Open projects", names, index=names.index(active) if active in names else 0)
            total = len(projects[chosen])
            left.caption(f"{total} saved snapshot{'s' if total != 1 else ''} in this session")
            right.button("Resume project", on_click=navigate, args=("Projects", False, chosen),
                         type="primary", use_container_width=True)
        else:
            left.subheader("Try your first run")
            left.write("Load the bundled CSV, click **Find marker genes**, then save a snapshot under the results.")
            right.button("Load example data", on_click=navigate, args=("Marker finder", True),
                         type="primary", use_container_width=True)
        right.button("Open projects", on_click=navigate, args=("Projects",), use_container_width=True)
    st.caption("Save snapshots before switching workspaces. Download your project before closing the session.")
