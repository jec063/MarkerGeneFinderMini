"""Compare two expression maps on one coordinate and color scale."""
from io import BytesIO
import json

import altair as alt
from matplotlib.figure import Figure
import streamlit as st

from ._dashboard import show_builder, validate_dashboard
from ._expression_panel import show_expression_panel

PALETTES = ["Viridis", "Magma", "Cividis", "Plasma"]


def parse_view(payload, genes, clusters, dataset, source):
    """Validate the entire preset before modifying any controls."""
    if len(payload) > 65536:
        raise ValueError("View settings exceed 64 KiB.")
    view = json.loads(payload)
    if not isinstance(view, dict) or view.get("format") != "paired-umap-v1":
        raise ValueError("Choose a paired UMAP settings file.")
    if view.get("dataset") != dataset or view.get("source") != source:
        raise ValueError("Choose the same label column and expression source first.")
    left, right = view.get("left"), view.get("right")
    if left not in genes or right not in genes or left == right:
        raise ValueError("Both saved genes must be available and distinct.")
    selected = view.get("clusters")
    if (not isinstance(selected, list) or any(c not in clusters for c in selected)
            or len(set(selected)) != len(selected) or view.get("palette") not in PALETTES):
        raise ValueError("Check the saved clusters and palette.")
    settings = {key: view[key] for key in ("left", "right", "clusters", "palette")}
    if "dashboard" in view:
        settings["dashboard"] = validate_dashboard(view["dashboard"])
    return settings


def limits(data, cells, pair):
    axes = []
    for column in ("UMAP1", "UMAP2"):
        lo, hi = float(data[column].min()), float(data[column].max())
        padding = (hi - lo) * 0.04 or 1
        axes.append([lo - padding, hi + padding])
    return (*axes, float(cells[pair].max().max()) or 1.0)


def map_chart(cells, gene, palette, bounds):
    x, y, maximum = bounds
    points = cells.sort_values(gene)[["UMAP1", "UMAP2", "Cluster", gene]].rename(columns={gene: "value"})
    return alt.Chart(points).mark_circle(size=20).encode(
        x=alt.X("UMAP1:Q", scale=alt.Scale(domain=x, nice=False), axis=alt.Axis(grid=False)),
        y=alt.Y("UMAP2:Q", scale=alt.Scale(domain=y, nice=False), axis=alt.Axis(grid=False)),
        color=alt.Color("value:Q", title="Expression", legend=alt.Legend(orient="bottom"),
                        scale=alt.Scale(domain=[0, maximum], scheme=palette.lower())),
        tooltip=["Cluster:N", alt.Tooltip("value:Q", title=gene, format=".3f"), "UMAP1:Q", "UMAP2:Q"],
    ).properties(height=355)


def pair_pdf(cells, pair, palette, bounds, origin):
    x, y, maximum = bounds
    figure = Figure(figsize=(12, 6), layout="constrained")
    axes = figure.subplots(1, 2)
    for axis, gene in zip(axes, pair):
        points = cells.sort_values(gene)
        plot = axis.scatter(points.UMAP1, points.UMAP2, c=points[gene], s=7,
                            cmap=palette.lower(), vmin=0, vmax=maximum, linewidths=0)
        axis.set(xlim=x, ylim=y, xlabel="UMAP 1", ylabel="UMAP 2", aspect="equal")
        axis.set_title(gene, parse_math=False)
    figure.colorbar(plot, ax=axes, label="Expression", shrink=0.75)
    figure.suptitle(f"{origin} · {len(cells):,} cells", parse_math=False)
    figure.supxlabel("Clusters: " + ", ".join(sorted(cells.Cluster.unique())), fontsize=9,
                     wrap=True, parse_math=False)
    output = BytesIO()
    figure.savefig(output, format="pdf")
    return output.getvalue()


def show_pair(data, genes, clusters, dataset, source, prefix):
    st.subheader("Paired expression maps")
    with st.expander("Restore a saved comparison"):
        upload = st.file_uploader("Comparison settings", type=["json"])
        if st.button("Apply settings", disabled=upload is None):
            try:
                settings = parse_view(upload.getvalue(), genes, clusters, dataset, source)
            except (ValueError, RecursionError) as error:
                st.error(f"Cannot restore comparison. {error}")
            else:
                dashboard = settings.pop("dashboard", None)
                st.session_state["build_dashboard"] = dashboard is not None
                for key, value in (dashboard or {}).items():
                    st.session_state[f"dash_{key}"] = value
                for name, value in settings.items():
                    st.session_state[f"pair_{name}"] = value

    a, b, c, d = st.columns([1, 1, 1, 1.5])
    left = a.selectbox("Left gene", genes, key="pair_left")
    if st.session_state.get("pair_right") not in genes:
        st.session_state["pair_right"] = genes[1]
    right = b.selectbox("Right gene", genes, key="pair_right")
    palette = c.selectbox("Palette", PALETTES, key="pair_palette")
    selected = d.multiselect("Clusters", clusters, placeholder="All clusters", key="pair_clusters")
    if left == right:
        st.info("Select two different genes to compare expression.")
        return
    pair = [left, right]
    cells = data[data.Cluster.isin(selected or clusters)]
    bounds = limits(data, cells, pair)
    origin = f"{dataset} · {source}"
    st.caption(f"{len(cells):,} cells · {source} · Shared expression scale from 0 to {bounds[2]:.3g}. "
               "Filtering keeps both axes fixed and updates the shared maximum.")
    view = dict(format="paired-umap-v1", dataset=dataset, source=source, left=left,
                right=right, palette=palette, clusters=selected)
    if st.toggle("Build dashboard", key="build_dashboard"):
        show_builder(cells, pair, bounds, view, prefix)
        return
    for column, gene in zip(st.columns(2), pair):
        with column.container(border=True):
            st.metric(gene, f"{cells[gene].gt(0).mean():.1%} above zero")
            st.altair_chart(map_chart(cells, gene, palette, bounds), use_container_width=True, theme=None)

    pdf, preset = st.columns(2)
    pdf.download_button("Download paired PDF", pair_pdf(cells, pair, palette, bounds, origin),
                        f"{prefix}-paired.pdf", "application/pdf")
    preset.download_button("Save comparison settings", json.dumps(view, indent=2),
                           f"{prefix}-view.json", "application/json")
    show_expression_panel(cells, pair, prefix, origin)
