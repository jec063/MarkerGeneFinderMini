"""Printable, self-contained HTML summaries for the Streamlit workspaces."""
from hashlib import sha256
from html import escape
import json

from .version import APP_VERSION


STYLE = """
*{box-sizing:border-box}
body{margin:auto;max-width:980px;padding:4%;color:#173148;font:16px/1.5 system-ui,sans-serif}
header{border-top:5px solid #087f80;padding-top:16px;color:#08686b;font-weight:bold}
h1{font-size:2.2em;letter-spacing:-.04em;margin:12px 0}
h2{margin:28px 0 8px;font-size:1.2em;break-after:avoid}
p{color:#44596a;overflow-wrap:anywhere}
section{display:flex;flex-wrap:wrap;background:#e9f6f4;border-radius:10px}
section div{flex:1;padding:14px;min-width:115px}
strong{display:block;font-size:1.55em;color:#07696c}
table{border-collapse:collapse;width:100%;font-size:.89em}
td,th{text-align:right;padding:9px 5px;border-bottom:1px solid #dae5eb;overflow-wrap:anywhere}
th{font-size:.92em;background:#f1f5f8}
td:first-child,th:first-child{text-align:left}
tr,section{break-inside:avoid}
i{display:inline-block;width:6em;height:.65em;background:#e2edec;margin-right:.65em}
b{display:block;background:#0b8583;height:100%}
pre{white-space:pre-wrap;overflow-wrap:anywhere;font-size:12px;background:#f3f6f8;padding:15px}
@media(max-width:650px){body{font-size:13px}i{display:block;width:4em}td,th{padding:5px 2px}}
@media print{body{padding:0;font-size:11pt;print-color-adjust:exact}pre{font-size:9pt}}
"""


def document(title, metrics, body):
    cards = "".join(f"<div>{label}<strong>{value:,}</strong></div>" for label, value in metrics.items())
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>{title}</title><style>{STYLE}</style></head><body>
<header>CellCoPilot · Marker Gene Finder Mini · {APP_VERSION}</header>
<h1>{title}</h1><section>{cards}</section>{body}</body></html>""".encode("utf-8")


def share(value):
    return f'<i aria-hidden="true"><b style="width:{value:.3%}"></b></i>{value:.1%}'


def marker_report(markers, settings, csv_bytes):
    """Show the first ranked row per cluster alongside the full run record."""
    config = settings["settings"]
    metrics = {"Cells": config["cells"], "Genes": config["genes"],
               "Input clusters": config["clusters"], "Marker rows": len(markers)}
    body = f"""<p>{escape(config['input_file'])} · {escape(config['engine'])} ·
    {escape(config['expression_source'])} · ranked by {escape(config['rank_by'])}</p>
    <h2>Highest-ranked candidate per cluster</h2>
    <p>Only clusters with passing rows appear below. Bars show the share of cells
    with expression above zero inside each cluster and in the remaining cells.</p>
    <table><thead><tr><th>Cluster</th><th>Gene</th><th>log2 FC</th><th>Adjusted p</th>
    <th>In cluster</th><th>Other cells</th></tr></thead><tbody>"""
    rows = markers.sort_values("rank", kind="stable").drop_duplicates("cluster")
    entries = []
    for row in rows.itertuples():
        entries.append(f"""<tr><td>{escape(str(row.cluster))}</td><td>{escape(str(row.gene))}</td>
        <td>{row.log2FC:.3f}</td><td>{row.p_adj:.3g}</td>
        <td>{share(row.pct_in)}</td><td>{share(row.pct_out)}</td></tr>""")
    body += "".join(entries) + "</tbody></table>"
    if rows.empty:
        body += "<p>No genes passed the selected filters.</p>"
    record = json.dumps(settings, indent=2, ensure_ascii=False, allow_nan=False)
    body += f"""<h2>Reproducibility</h2><p>Marker CSV · SHA-256</p>
    <pre>{sha256(csv_bytes).hexdigest()}</pre>
    <h2>Settings and provenance</h2><pre>{escape(record)}</pre>"""
    return document("Marker analysis", metrics, body)


def quality_report(summary, limits, source_hash):
    total = int(summary.cells.sum())
    flagged = int(summary.flagged.sum())
    metrics = {"Cells reviewed": total, "Flagged": flagged, "Within limits": total - flagged}
    body = f"""<p>{flagged / total:.1%} of cells crossed at least one example threshold.
    Each cell counts once in the total. Rule counts can overlap.</p>
    <h2>Review thresholds</h2>
    <p>Below {limits['min_genes']:,} detected genes · Below {limits['min_counts']:,} total counts ·
    Above {limits['max_mito_pct']:.1f}% mitochondrial share</p>
    <h2>Flagged cells by cluster</h2>
    <table><thead><tr><th>Cluster</th><th>Cells</th><th>Low genes</th><th>Low counts</th>
    <th>High mito</th><th>Flagged</th><th>Share</th></tr></thead><tbody>"""
    for row in summary.itertuples():
        body += f"""<tr><td>{escape(str(row.Index))}</td><td>{row.cells:,}</td>
        <td>{row.low_genes}</td><td>{row.low_counts}</td><td>{row.high_mito}</td>
        <td>{row.flagged}</td><td>{share(row.flagged_fraction)}</td></tr>"""
    body += f"""</tbody></table><h2>Source</h2>
    <p>CELLxGENE PBMC3k · Louvain clusters · recorded n_genes, n_counts and percent_mito.
    Each share uses the number of cells in that cluster. These thresholds apply only to the preview.</p>
    <p>pbmc_quality.csv · SHA-256</p><pre>{escape(source_hash)}</pre>"""
    return document("PBMC3k quality review", metrics, body)
