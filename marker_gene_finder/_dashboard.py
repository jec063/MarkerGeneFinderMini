"""Portable comparison dashboards built from the current paired selection."""
from base64 import b64encode
from html import escape
from io import BytesIO
import json

from matplotlib.figure import Figure
import streamlit as st

from ._expression_panel import panel_data
from .version import APP_VERSION

PANELS = ["Left map", "Right map", "Detection", "Mean expression", "Cell counts"]
LAYOUTS = ["Two columns", "One column"]


def validate_dashboard(config):
    if not isinstance(config, dict):
        raise ValueError("Missing dashboard settings.")
    title, panels, layout = (config.get(key) for key in ("title", "panels", "layout"))
    if not isinstance(title, str) or not title.strip() or len(title) > 90:
        raise ValueError("Use a dashboard title of 1–90 characters.")
    if (not isinstance(panels, list) or not 1 <= len(panels) <= len(PANELS)
            or any(p not in PANELS for p in panels) or len(set(panels)) != len(panels)
            or layout not in LAYOUTS):
        raise ValueError("Choose a valid layout and distinct dashboard panels.")
    return dict(title=title, panels=panels, layout=layout)


def map_image(cells, gene, bounds, palette):
    x, y, maximum = bounds
    points = cells.sort_values(gene)
    figure = Figure(figsize=(6, 3.9), layout="constrained")
    axis = figure.subplots()
    plot = axis.scatter(points.UMAP1, points.UMAP2, c=points[gene], s=7,
                        linewidths=0, vmin=0, vmax=maximum, cmap=palette.lower())
    axis.set(xlim=x, ylim=y, aspect="equal", xlabel="UMAP 1", ylabel="UMAP 2")
    axis.spines[["right", "top"]].set_visible(False)
    figure.colorbar(plot, ax=axis, label="Expression", shrink=.78)
    output = BytesIO()
    figure.savefig(output, format="png", dpi=140)
    return b64encode(output.getvalue()).decode("ascii")


def bars(summary, pair, panel):
    field = {"Detection": "fraction_expressing", "Mean expression": "mean_expression",
             "Cell counts": "cells"}[panel]
    maximum = 1 if panel == "Detection" else summary[field].max() or 1
    labels = ["Cells"] if panel == "Cell counts" else pair
    header = "".join(f"<th>{escape(label)}</th>" for label in labels)
    rows = []
    for cluster, group in summary.groupby("cluster", sort=False):
        values = group.set_index("gene")[field]
        row = f'<th scope="row">{escape(str(cluster))}</th>'
        for i, gene in enumerate(pair[:len(labels)]):
            value = values[gene]
            text = {"Detection": f"{value:.1%}", "Mean expression": f"{value:.3g}",
                    "Cell counts": f"{value:,}"}[panel]
            row += f'<td class="g{i}" style="--pct:{100 * value / maximum:.4f}%">{text}</td>'
        rows.append(f"<tr>{row}</tr>")
    return f'<table><thead><tr><th>Cluster</th>{header}</tr></thead><tbody>{"".join(rows)}</tbody></table>'


_STYLE = """
*{box-sizing:border-box}body{margin:0;background:#f1f5f9;color:#172944;font:16px system-ui}
header{padding:24px 3%;background:#102944;color:white}small{color:#82e7d4;letter-spacing:2px;font-weight:700}
h1{font-size:clamp(24px,3vw,40px);margin:8px 0}h2{margin:4px 0;font-size:23px}
p{margin:6px 0;color:#52667b}header p{color:#d2e2f5}button{border:0;padding:10px 16px;
border-radius:8px;font-weight:bold;cursor:pointer;background:#b4f5e7;color:#12344b}
nav{display:flex;gap:8px;align-items:center;margin-top:14px;flex-wrap:wrap}
main{display:grid;grid-template-columns:repeat(var(--columns),minmax(0,1fr));gap:18px;padding:20px 3%}
article{background:white;padding:20px;border-radius:14px;border:1px solid #dae3ed;break-inside:avoid}
article:last-child:nth-child(odd){grid-column:1/-1}img{display:block;width:100%;max-height:54vh;object-fit:contain}
table{width:100%;border-collapse:collapse;margin-top:16px;table-layout:fixed;font-variant-numeric:tabular-nums}
th,td{padding:8px 6px;border-bottom:1px solid #e2e8f0;text-align:right}th:first-child{text-align:left;width:39%}
td{background:linear-gradient(to right,var(--color) var(--pct),transparent var(--pct))}
.g0{--color:#b5eee5}.g1{--color:#d9d5ff}body{overflow-wrap:anywhere}
.present main{display:block;max-width:1100px;margin:auto}.present img{max-height:60vh}
[hidden]{display:none}
@media(max-width:800px){main{display:block}article{margin-bottom:14px;padding:12px}table{font-size:13px}}
@media print{nav{display:none}article[hidden]{display:block}main,.present main{display:block}
article{margin-bottom:12px}img{max-height:45vh}*{print-color-adjust:exact}}
"""

_SCRIPT = """
const panels = Array.from(document.querySelectorAll('article'));
const toggle = document.querySelector('#toggle'), steps = document.querySelector('#steps');
let current = 0;
function render(delta) {
  const active = document.body.classList.contains('present');
  current = (current + delta + panels.length) % panels.length;
  panels.forEach((p,i) => p.hidden = active && current !== i);
  steps.hidden = !active;
  toggle.textContent = active ? 'Show dashboard' : 'Present';
  document.querySelector('output').textContent = (current+1) + ' / ' + panels.length;
  window.scrollTo(0,0);
}
toggle.onclick = () => { document.body.classList.toggle('present'); render(0); };
document.querySelector('#prev').onclick = () => render(-1);
document.querySelector('#next').onclick = () => render(1);
document.addEventListener('keydown', e => {
  if (steps.hidden) return;
  if (e.key === 'Escape') toggle.click();
  if (e.key === 'ArrowRight') render(1);
  if (e.key === 'ArrowLeft') render(-1);
});
"""


def dashboard_html(cells, pair, bounds, view):
    config = validate_dashboard(view["dashboard"])
    title = escape(config["title"])
    columns = 2 if config["layout"] == LAYOUTS[0] else 1
    summary = panel_data(cells, pair)
    cards = []
    for panel in config["panels"]:
        if panel in PANELS[:2]:
            gene = pair[PANELS.index(panel)]
            label = escape(gene)
            note = f"{cells[gene].gt(0).mean():.1%} above zero · {escape(view['palette'])}"
            image = map_image(cells, gene, bounds, view["palette"])
            content = f'<img alt="UMAP for {label}" src="data:image/png;base64,{image}">'
        else:
            label = panel
            note = {"Detection": "Percentage above zero", "Mean expression": "Includes zeros",
                    "Cell counts": "Selected cells per cluster"}[panel]
            content = bars(summary, pair, panel)
        cards.append(f'<article><h2>{label}</h2><p>{note}</p>{content}</article>')
    origin = " · ".join(escape(view[key]) for key in ("dataset", "source", "left", "right"))
    selection = escape(", ".join(view["clusters"]) or "All clusters")
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title>
<style>{_STYLE}</style></head><body style="--columns:{columns}">
<header><small>CELLCOPILOT / {APP_VERSION}</small><h1>{title}</h1>
<p>{origin} · {len(cells):,} cells · {selection}</p>
<nav><button id="toggle">Present</button><span id="steps" hidden>
<button id="prev">Previous</button> <output aria-live="polite"></output>
<button id="next">Next</button></span></nav></header>
<main>{''.join(cards)}</main><script>{_SCRIPT}</script></body></html>"""


def show_builder(cells, pair, bounds, view, prefix):
    st.subheader("Dashboard builder")
    name, layout = st.columns([2, 1])
    st.session_state.setdefault("dash_title", "Expression by cluster")
    st.session_state.setdefault("dash_panels", PANELS[:4])
    title = name.text_input("Dashboard title", max_chars=90, key="dash_title")
    style = layout.selectbox("Layout", LAYOUTS, key="dash_layout")
    panels = st.multiselect("Panels in display order", PANELS, key="dash_panels",
                            help="Remove a panel and select it again to move it to the end.")
    if not panels or not title.strip():
        st.info("Enter a title and select at least one panel.")
        return
    view["dashboard"] = dict(title=title, layout=style, panels=panels)
    report = dashboard_html(cells, pair, bounds, view)
    a, b = st.columns(2)
    a.download_button("Download dashboard HTML", report, f"{prefix}-dashboard.html", "text/html")
    b.download_button("Save dashboard settings", json.dumps(view, indent=2),
                      f"{prefix}-dashboard.json", "application/json")
    st.caption("Choose Present for slides. Use the arrow keys to navigate and Escape to return. "
               "The HTML includes the displayed figures and labels. Review it before sharing.")
    if hasattr(st, "iframe"):
        st.iframe(report, height=820, alt="Dashboard preview")
    else:
        from streamlit.components.v1 import html

        html(report, height=820, scrolling=True)
