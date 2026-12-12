"""Linked expression views for the UMAP workspace."""
from io import BytesIO

import altair as alt
from matplotlib.figure import Figure
import numpy as np
import streamlit as st

from .expression_summary import summarize_expression


def panel_data(cells, genes):
    summary = summarize_expression(cells, genes, cluster_column="Cluster")
    summary["cells"] = summary.cluster.map(cells.Cluster.value_counts())
    summary["expressing_cells"] = (summary.fraction_expressing * summary.cells).round().astype(int)
    return summary


def panel_pdf(summary, genes, detection, origin):
    clusters = list(summary.cluster.unique())
    means = summary.mean_expression.to_numpy().reshape(len(clusters), len(genes))
    fractions = summary.fraction_expressing.to_numpy().reshape(means.shape)
    maximum = means.max() or 1
    figure = Figure(figsize=(11, 4 + len(clusters) * 0.8), layout="constrained")
    dots, heat = figure.subplots(2, 1)
    y, x = np.indices(means.shape)
    points = dots.scatter(x, y, s=280 * fractions, c=means, cmap="viridis", vmin=0, vmax=maximum)
    figure.colorbar(points, ax=dots, label="Mean expression")
    dots.set_title("Dot area shows the fraction above zero")
    for fraction in (0.1, 0.5, 1):
        dots.scatter([], [], s=280 * fraction, color="#475569", label=f"{fraction:.0%}")
    dots.legend(loc="lower center", bbox_to_anchor=(0.5, 1.13), ncol=3, frameon=False)
    image = heat.imshow(fractions if detection else means, aspect="auto", cmap="viridis",
                        vmin=0, vmax=1 if detection else maximum)
    figure.colorbar(image, ax=heat, label="Fraction above zero" if detection else "Mean expression")
    heat.set_title("Detection rate" if detection else "Mean expression including zeros")
    for axis in (dots, heat):
        axis.set_xticks(range(len(genes)), genes)
        axis.set_yticks(range(len(clusters)), clusters)
        axis.set(xlim=(-0.5, len(genes) - 0.5), ylim=(len(clusters) - 0.5, -0.5))
    figure.supxlabel(origin, fontsize=9)
    output = BytesIO()
    figure.savefig(output, format="pdf")
    return output.getvalue()


def show_expression_panel(cells, genes, prefix, origin):
    st.header("Expression across clusters")
    gene_control, metric_control = st.columns([2, 1])
    selected = gene_control.multiselect("Genes to compare", genes, placeholder=f"All {len(genes)} genes") or genes
    metric = metric_control.radio("Heatmap color", ["Mean expression", "Detection rate"], horizontal=True)
    detection = metric == "Detection rate"
    summary = panel_data(cells, selected)
    st.caption("Dot area shows the fraction of cells above zero. Dot color shows mean expression "
               "including zeros. Hover for exact counts. Use Clusters above to filter both plots.")
    base = alt.Chart(summary).encode(
        x=alt.X("gene:N", sort=selected, title=None, axis=alt.Axis(labelAngle=-30)),
        y=alt.Y("cluster:N", title=None, axis=alt.Axis(labelLimit=165)),
        tooltip=[alt.Tooltip("cluster:N", title="Cluster"), alt.Tooltip("gene:N", title="Gene"),
                 alt.Tooltip("mean_expression:Q", title="Mean", format=".4f"),
                 alt.Tooltip("fraction_expressing:Q", title="Detection", format=".1%"),
                 alt.Tooltip("expressing_cells:Q", title="Above zero"),
                 alt.Tooltip("cells:Q", title="Total cells")],
    ).properties(height=alt.Step(35))
    mean_color = alt.Color("mean_expression:Q", title="Mean", legend=alt.Legend(orient="bottom"),
                           scale=alt.Scale(scheme="viridis", domain=[0, summary.mean_expression.max() or 1]))
    rate_color = alt.Color("fraction_expressing:Q", title="Detection",
                           scale=alt.Scale(scheme="viridis", domain=[0, 1]), legend=alt.Legend(format=".0%", orient="bottom"))
    dots = base.mark_circle(opacity=1).encode(
        color=mean_color,
        size=alt.Size("fraction_expressing:Q", title="Detection", legend=alt.Legend(format=".0%", orient="bottom"),
                      scale=alt.Scale(domain=[0, 1], range=[0, 700])),
    )
    heat = base.mark_rect(stroke="white", strokeWidth=1).encode(color=rate_color if detection else mean_color)
    st.subheader("Expression dot plot")
    st.altair_chart(dots, use_container_width=True, theme=None)
    st.subheader(f"Heatmap · {metric.lower()}")
    st.altair_chart(heat, use_container_width=True, theme=None)
    csv, pdf = st.columns(2)
    csv.download_button("Download expression data", summary.to_csv(index=False),
                        f"{prefix}-expression.csv", "text/csv")
    pdf.download_button("Download both plots as PDF", panel_pdf(summary, selected, detection, origin),
                        f"{prefix}-expression.pdf", "application/pdf")
