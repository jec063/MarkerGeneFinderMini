"""Self-contained, printable snapshot comparison."""
from html import escape

from ._projects import comparison, digest, metadata


def audit_report(name, runs, before, after):
    left, right = runs[before], runs[after]
    diff = comparison(left, right)
    counts = [metadata(run)["settings"]["marker_rows"] for run in runs]
    largest = max(counts) or 1
    history = []
    for index, (run, rows) in enumerate(zip(runs, counts)):
        role = "Before" if index == before else "After" if index == after else ""
        history.append(f"""<div class="entry"><b>{escape(run['name'])}</b><small>{role}</small>
        <div class="rail"><div style="width:{100 * rows / largest:.4f}%"></div></div>
        <strong>{rows:,}</strong></div>""")
    cards = []
    for role, run in (("Before", left), ("After", right)):
        doc = metadata(run)
        cards.append(f"""<article><small>{role} · v{escape(doc['app_version'])}</small>
        <h2>{escape(run['name'])}</h2><time>{escape(run['saved'])}</time>
        <p>{escape(run.get('note') or 'No note')}</p>
        <b>{escape(str(doc['settings'].get('input_file', '')))}</b>
        <h4>Input SHA-256</h4><code>{doc['provenance']['input_sha256']}</code>
        <h4>Result CSV SHA-256</h4><code>{digest(run['results'].encode())}</code></article>""")
    changes = "".join("<tr>" + "".join(f"<td>{escape(row[k])}</td>" for k in ("Field", "Before", "After"))
                      + "</tr>" for row in diff["changes"])
    if not changes:
        changes = '<tr><td colspan="3">No recorded field changes</td></tr>'
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{escape(name)} · Snapshot audit</title><style>
*{{box-sizing:border-box}}body{{margin:0 auto;max-width:1050px;padding:24px;background:#f2f6fa;
color:#162e49;font:16px/1.45 system-ui;overflow-wrap:anywhere}}header,section,article{{border-radius:16px;
padding:22px;background:white;margin-bottom:14px;break-inside:avoid}}header{{background:#132e4a;color:white}}
h1,h2,h4,p{{margin:4px 0 12px}}h2{{font-size:21px}}h4,time{{font-size:13px}}h4{{margin:12px 0 2px}}
small{{letter-spacing:1px;text-transform:uppercase;font-weight:700;color:#00766a}}header small{{color:#74e3ca}}
main{{display:grid;grid-template-columns:1fr 1fr;gap:14px}}article{{min-width:0}}code{{font-size:12px}}
.entry{{display:grid;grid-template-columns:25% 80px 1fr 60px;align-items:center;margin:8px 0;gap:8px}}
.rail,.rail div{{background:#edf1f7;border-radius:6px;height:14px}}.rail div{{background:#087e84}}
strong{{text-align:right}}table{{width:100%;border-collapse:collapse;table-layout:fixed}}
td,th{{text-align:left;padding:8px;border-bottom:1px solid #dbe5ee}}p{{white-space:pre-wrap}}
@media(max-width:650px){{main{{display:block}}body{{padding:8px}}.entry{{grid-template-columns:1fr 65px 1fr 44px}}}}
@media print{{*{{print-color-adjust:exact}}body{{font-size:12px;padding:0}}section{{break-inside:auto}}tr,.entry{{break-inside:avoid}}}}
</style></head><body><header><small>CellCoPilot / Snapshot audit</small><h1>{escape(name)}</h1>
Input files {'match' if diff['same_input'] else 'differ'} · Result CSVs {'match' if diff['same_results'] else 'differ'}
 · Row change {diff['delta']:+,}</header>
<section><h2>Result rows in save order</h2>{''.join(history)}</section>
<main>{''.join(cards)}</main><section><h2>Recorded field changes</h2>
<table><tr><th>Field</th><th>Before</th><th>After</th></tr>{changes}</table></section>
<footer>Input comparison uses recorded SHA-256 fingerprints. Original files were not rechecked.</footer></body></html>"""
