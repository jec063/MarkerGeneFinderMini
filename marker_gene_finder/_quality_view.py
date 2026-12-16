"""Explore recorded quality metrics in the bundled PBMC3k example."""
from hashlib import sha256

import altair as alt
import pandas as pd
import streamlit as st

from ._reports import quality_report
from ._sensitivity import assess_quality, sensitivity


def show_quality(path):
    cells = pd.read_csv(path)
    st.header("PBMC3k · Data quality")
    st.caption("Preview thresholds on the bundled CELLxGENE sample. These example settings apply only "
               "to this dashboard. Each flagged cell counts once, even when several rules apply.")
    first, second, third = st.columns(3)
    genes = first.slider("Minimum detected genes", 0, 2500, 500, 25)
    counts = second.slider("Minimum total counts", 0, 9000, 1000, 100)
    mito = third.slider("Maximum mitochondrial share (%)", 0.0, 5.0, 4.0, 0.1)
    result, summary = assess_quality(cells, genes, counts, mito)
    flagged = int(result.flagged.sum())
    total = len(result)
    for column, (label, value) in zip(st.columns(4), [
        ("Cells reviewed", f"{total:,}"), ("Flagged", f"{flagged:,}"),
        ("Within limits", f"{total - flagged:,}"), ("Flagged share", f"{flagged / total:.1%}"),
    ]):
        column.metric(label, value)

    scatter, bars = st.columns([3, 2])
    with scatter:
        st.subheader("Counts and detected genes")
        points = alt.Chart(result.sort_values("flagged")).mark_circle(size=26, opacity=0.72).encode(
            x=alt.X("counts:Q", title="Total counts", scale=alt.Scale(domain=[0, 9000])),
            y=alt.Y("genes:Q", title="Detected genes", scale=alt.Scale(domain=[0, 2500])),
            color=alt.condition(alt.datum.flagged, alt.value("#db5325"), alt.value("#087f8c")),
            tooltip=["cell:N", "cluster:N", "counts:Q", "genes:Q",
                     alt.Tooltip("mito_fraction:Q", title="Mitochondrial share", format=".2%"),
                     "low_genes:N", "low_counts:N", "high_mito:N"],
        )
        rule = alt.Chart(pd.DataFrame({"x": [counts], "y": [genes]})).mark_rule(
            strokeDash=[5, 4], color="#89939c")
        chart = points + rule.encode(x="x:Q") + rule.encode(y="y:Q")
        st.altair_chart(chart.properties(height=310), use_container_width=True)
        st.caption("Orange cells cross at least one threshold. Dashed lines mark the two minimums. "
                   "Hover over a cell to see its mitochondrial share and flags.")
    with bars:
        st.subheader("Flagged share by cluster")
        chart = alt.Chart(summary.reset_index()).mark_bar(color="#db5325").encode(
            x=alt.X("flagged_fraction:Q", scale=alt.Scale(domain=[0, 1]),
                    axis=alt.Axis(format=".0%"), title="Share of cluster"),
            y=alt.Y("cluster:N", sort=list(summary.index), title=None, axis=alt.Axis(labelLimit=165)),
            tooltip=["cluster:N", "cells:Q", "flagged:Q",
                     alt.Tooltip("flagged_fraction:Q", format=".1%")],
        )
        st.altair_chart(chart.properties(height=310), use_container_width=True)
        st.caption("Each percentage uses the size of that cluster. Small clusters can show large changes.")
    st.subheader("Review by rule")
    st.dataframe(summary.style.format({"flagged_fraction": "{:.1%}"}), use_container_width=True)
    st.caption("Values equal to a threshold pass. The CSVs include the active limits. "
               "Mitochondrial share is stored as a fraction in the source data.")
    limits = dict(min_genes=genes, min_counts=counts, max_mito_pct=mito)
    left, right = st.columns(2)
    left.download_button("Download cell flags", result.assign(**limits).to_csv(index=False),
                         "pbmc-cell-flags.csv", "text/csv")
    right.download_button("Download cluster review", summary.assign(**limits).to_csv(),
                          "pbmc-cluster-review.csv", "text/csv")
    st.download_button("Download quality report", quality_report(summary, limits, sha256(path.read_bytes()).hexdigest()),
                       "quality-report.html", "text/html")

    st.subheader("How do quality flags change cluster representation?")
    st.caption(f"Compare fixed mitochondrial limits of 3%, 4% and 5% at your current minimums "
               f"of {genes:,} genes and {counts:,} counts. The mitochondrial slider above controls the single preview only.")
    study = sensitivity(cells, genes, counts)
    totals = study.groupby("max_mito_pct")[["flagged", "retained", "mito_only"]].sum()
    overview = totals.rename(columns={"flagged": "Flagged", "retained": "Retained", "mito_only": "Mitochondrial rule only"})
    overview.index = [f"{limit}% limit" for limit in overview.index]
    st.dataframe(overview, use_container_width=True)
    st.write("Each point shows a cluster’s share of unflagged cells minus its original share, "
             "in percentage points. A positive change can occur even when that cluster loses cells.")
    valid = study.dropna(subset=["shift_pp"])
    if len(valid) < len(study):
        st.info("A limit with no cells remaining has no defined composition. Its points are omitted.")
    if not valid.empty:
        base = alt.Chart(valid)
        dots = base.mark_point(filled=True, size=98, opacity=.9).encode(
            y=alt.Y("cluster:N", title=None, axis=alt.Axis(labelLimit=175)),
            x=alt.X("shift_pp:Q", title="Change in share (percentage points)", scale=alt.Scale(zero=True)),
            color=alt.Color("max_mito_pct:N", title="Limit (%)",
                            scale=alt.Scale(domain=[3, 4, 5], range=["#db5325", "#097f86", "#8865ca"])),
            tooltip=["cluster:N", alt.Tooltip("max_mito_pct:N", title="Limit (%)"),
                     "cells:Q", "retained:Q", alt.Tooltip("initial_share:Q", format=".2%"),
                     alt.Tooltip("retained_share:Q", format=".2%"), alt.Tooltip("shift_pp:Q", format="+.3f")])
        zero = alt.Chart(pd.DataFrame({"zero": [0]})).mark_rule(color="#8692a0").encode(x="zero:Q")
        st.altair_chart((zero + dots).properties(height=300), use_container_width=True)
    st.caption("Limitations · One processed PBMC3k example with fixed cluster labels. "
               "Small clusters are sensitive to individual cells. Flags do not establish cell quality "
               "or identify an optimal cutoff. No cells are removed from the source.")
    st.download_button("Download sensitivity table", study.to_csv(index=False, float_format="%.10g"),
                       "pbmc-sensitivity.csv", "text/csv")
