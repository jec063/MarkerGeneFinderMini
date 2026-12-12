"""Portable dashboard exports and layout validation."""
import json
from pathlib import Path

import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from marker_gene_finder._dashboard import PANELS, dashboard_html
from marker_gene_finder._paired_maps import limits, parse_view


def preset(**changes):
    dashboard = dict(title="A < B", panels=PANELS, layout="Two columns")
    dashboard.update(changes)
    return dict(format="paired-umap-v1", dataset="Sample", source="X", left="A", right="B",
                clusters=[], palette="Plasma", dashboard=dashboard)


def restore(**changes):
    return parse_view(json.dumps(preset(**changes)).encode(), ["A", "B"], ["C"], "Sample", "X")


@pytest.mark.parametrize("changes", [
    {"title": " "}, {"title": "x" * 91}, {"title": 1}, {"layout": "bad"},
    {"panels": []}, {"panels": ["Detection", "Detection"]}, {"panels": "Detection"},
    {"panels": ["unknown"]}, {"panels": [{}]},
])
def test_invalid_dashboard(changes):
    with pytest.raises(ValueError):
        restore(**changes)


def test_restore_order():
    settings = restore(panels=["Mean expression", "Left map"], layout="One column")
    assert settings["dashboard"] == dict(title="A < B", panels=["Mean expression", "Left map"],
                                         layout="One column")


def test_standalone_report():
    cells = pd.DataFrame({"UMAP1": [1, 2], "UMAP2": [2, 1], "Cluster": ["<script>"] * 2,
                          "A": [0, 2], "B": [0, 0]})
    pair = ["A", "B"]
    view = preset(panels=["Detection", "Left map", "Mean expression"], layout="One column")
    report = dashboard_html(cells, pair, limits(cells, cells, pair), view)
    assert report.count("<article>") == 3
    assert report.index("<h2>Detection") < report.index("<h2>A") < report.index("<h2>Mean")
    assert "50.0%" in report and "--columns:1" in report
    assert "A &lt; B" in report and "&lt;script&gt;" in report
    assert report.count("<script>") == 1
    assert report.count("data:image/png;base64,") == 1
    assert "https://" not in report and "<h2>Cell counts" not in report


def test_builder_workspace():
    app = AppTest.from_file(Path(__file__).resolve().parents[1] / "app.py", default_timeout=30)
    app.session_state["workspace"] = "UMAP explorer"
    app.run()
    app.toggle[0].set_value(True).run()
    app.toggle(key="build_dashboard").set_value(True).run()
    assert not app.exception and not app.error
    app.multiselect(key="dash_panels").set_value([]).run()
    assert "at least one panel" in app.info[0].value
    app.multiselect(key="dash_panels").set_value(["Cell counts", "Detection"])
    app.selectbox(key="dash_layout").set_value("One column").run()
    assert not app.exception and not app.error
    assert app.multiselect(key="dash_panels").value == ["Cell counts", "Detection"]
