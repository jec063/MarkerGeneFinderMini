"""Regression checks for standalone reports and untrusted labels."""
import hashlib
from html import escape

import pandas as pd

from marker_gene_finder._reports import marker_report, quality_report


def test_marker_report_ranks_escaping_and_integrity():
    label = '<script>alert("test")</script>'
    settings = {"settings": dict(input_file=label, cells=12, genes=2, clusters=1,
                                 engine="native", expression_source="CSV", rank_by="log2FC")}
    markers = pd.DataFrame(dict(cluster=["A", "A"], gene=["second", label], rank=[2, 1],
                                log2FC=[2, 3], p_adj=[0.02, 0.01], pct_in=[0.3, 0.9], pct_out=[0, 0.1]))
    csv = markers.to_csv(index=False).encode()
    html = marker_report(markers, settings, csv).decode()
    assert hashlib.sha256(csv).hexdigest() in html
    assert "second" not in html and "90.0%" in html and "10.0%" in html
    assert "<script>" not in html and escape(label) in html
    assert b"No genes passed" in marker_report(markers.iloc[:0], settings, b"")


def test_quality_report_counts_and_limits():
    summary = pd.DataFrame(dict(cells=[10], flagged=[3], low_counts=[2], low_genes=[2],
                                high_mito=[1], flagged_fraction=[0.3]), index=["A & B"])
    limits = dict(min_genes=450, min_counts=1200, max_mito_pct=3.5)
    html = quality_report(summary, limits, "source-digest").decode()
    for value in ["A &amp; B", "30.0%", "450 detected genes", "1,200 total counts",
                  "3.5%", "source-digest", "Within limits<strong>7"]:
        assert value in html
