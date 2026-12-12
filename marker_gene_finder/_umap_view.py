"""Read-only PBMC3k explorer for the Streamlit app."""
from io import BytesIO

import altair as alt
from matplotlib.figure import Figure
import pandas as pd
import streamlit as st

from ._expression_panel import show_expression_panel


COLORS = ["#0369a1", "#d97706", "#0d9488", "#8055ca", "#be185d", "#7c8b22", "#475569", "#dc5043"]


def figure_pdf(cells, gene, by_cluster, palette):
    figure = Figure(figsize=(8, 7), layout="constrained")
    axis = figure.subplots()
    if by_cluster:
        for label, group in cells.groupby("Cluster"):
            axis.scatter(group.UMAP1, group.UMAP2, s=6, color=palette[label], label=label)
        axis.legend(loc="upper left", bbox_to_anchor=(1, 1), frameon=False, fontsize=8)
    else:
        points = axis.scatter(cells.UMAP1, cells.UMAP2, s=6, c=cells[gene], cmap="viridis", vmin=0)
        figure.colorbar(points, ax=axis, label=f"{gene} · raw.X")
    axis.set(xlabel="UMAP 1", ylabel="UMAP 2", aspect="equal",
             title=f"PBMC3k · {len(cells):,} cells · CELLxGENE")
    output = BytesIO()
    figure.savefig(output, format="pdf")
    return output.getvalue()


def show_explorer(path):
    data = pd.read_csv(path, float_precision="round_trip")
    genes = list(data.columns[3:])
    clusters = sorted(data.Cluster.unique())
    palette = dict(zip(clusters, COLORS))
    st.header("PBMC3k · UMAP explorer")
    st.caption("2,638 human blood cells · 8 clusters · 12 genes · "
               "[CELLxGENE example](https://github.com/chanzuckerberg/cellxgene/tree/main/example-dataset)")
    controls, plot, summary = st.columns([1, 2.3, 1.5])
    with controls:
        gene = st.selectbox("Gene", genes)
        by_cluster = st.radio("Color cells by", ["Cluster", "Expression"]) == "Cluster"
        selected = st.multiselect("Clusters", clusters, placeholder="All clusters")
        cells = data[data.Cluster.isin(selected or clusters)].sort_values(gene)
        st.metric("Cells in selection", f"{len(cells):,}")
        st.metric(f"{gene} above zero", f"{cells[gene].gt(0).mean():.1%}")
        st.caption("Values come from the source raw.X matrix. Cluster labels and UMAP coordinates come from the original file.")
    with plot:
        labels = sorted(cells.Cluster.unique())
        scale = alt.Scale(domain=labels, range=[palette[label] for label in labels])
        if by_cluster:
            color = alt.Color("Cluster:N", scale=scale, legend=alt.Legend(orient="bottom", columns=2))
        else:
            color = alt.Color(f"{gene}:Q", scale=alt.Scale(scheme="viridis", zero=True),
                              legend=alt.Legend(orient="bottom"))
        chart = alt.Chart(cells[["UMAP1", "UMAP2", "Cluster", gene]]).mark_circle(
            size=24, opacity=0.82
        ).encode(
            x=alt.X("UMAP1:Q", title="UMAP 1", scale=alt.Scale(zero=False), axis=alt.Axis(grid=False)),
            y=alt.Y("UMAP2:Q", title="UMAP 2", scale=alt.Scale(zero=False), axis=alt.Axis(grid=False)),
            color=color, tooltip=["Cluster:N", alt.Tooltip(f"{gene}:Q", format=".3f"), "UMAP1:Q", "UMAP2:Q"],
        ).properties(height=465).interactive()
        st.altair_chart(chart, use_container_width=True)
        st.caption("Scroll to zoom, drag to pan and double-click to reset. The PDF includes the full cluster selection.")
        st.download_button("Download UMAP PDF", figure_pdf(cells, gene, by_cluster, palette),
                           f"pbmc-{('clusters' if by_cluster else gene)}.pdf", "application/pdf")
    with summary:
        st.subheader(f"{gene} distribution")
        histogram = alt.Chart(cells[[gene]]).mark_bar(color="#0d9488").encode(
            x=alt.X(f"{gene}:Q", bin=alt.Bin(maxbins=20), title="Expression (raw.X)"),
            y=alt.Y("count():Q", title="Cells"), tooltip=[alt.Tooltip("count():Q", title="Cells")],
        ).properties(height=160)
        st.altair_chart(histogram, use_container_width=True)
        st.subheader("Mean by cluster")
        means = cells.groupby("Cluster")[genes].mean()
        heatmap = alt.Chart(means.reset_index().melt("Cluster", var_name="Gene", value_name="Mean")).mark_rect().encode(
            x=alt.X("Gene:N", sort=genes, title=None), y=alt.Y("Cluster:N", title=None),
            color=alt.Color("Mean:Q", scale=alt.Scale(scheme="tealblues", zero=True),
                            legend=alt.Legend(orient="bottom")),
            tooltip=["Cluster:N", "Gene:N", alt.Tooltip("Mean:Q", format=".3f")],
        )
        st.altair_chart(heatmap, use_container_width=True)
        st.download_button("Download cluster means", means.to_csv(), "pbmc-cluster-means.csv", "text/csv")

    show_expression_panel(cells, genes)
