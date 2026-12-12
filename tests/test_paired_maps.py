"""Comparison scale, presets and Streamlit state."""
import json
from pathlib import Path

import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from marker_gene_finder._paired_maps import limits, map_chart, pair_pdf, parse_view


def test_shared_scale_and_fixed_axes():
    data = pd.DataFrame({"UMAP1": [-4, 5], "UMAP2": [2, 2], "Cluster": ["a", "b"],
                         "A.1": [0, 8], "B": [3, 0]})
    pair = ["A.1", "B"]
    subset = data.iloc[:1]
    bounds = limits(data, subset, pair)
    assert bounds[:2] == limits(data, data, pair)[:2]
    assert bounds[2] == 3
    assert limits(data, subset, ["A.1"])[2] == 1
    for gene in pair:
        spec = map_chart(subset, gene, "Magma", bounds).to_dict()["encoding"]
        assert spec["color"]["scale"] == {"domain": [0, 3], "scheme": "magma"}
        assert spec["x"]["scale"]["domain"] == bounds[0]
    assert pair_pdf(subset, pair, "Magma", bounds, "Sample").startswith(b"%PDF")


def restore(**changes):
    view = dict(format="paired-umap-v1", dataset="sample", source="X", left="A", right="B",
                clusters=["T"], palette="Cividis")
    view.update(changes)
    return parse_view(json.dumps(view).encode(), ["A", "B"], ["T"], "sample", "X")


def test_valid_preset():
    assert restore() == dict(left="A", right="B", palette="Cividis", clusters=["T"])


@pytest.mark.parametrize("changes", [
    {"left": "B"}, {"right": "missing"}, {"dataset": "other"}, {"source": "raw.X"},
    {"format": "future"}, {"clusters": ["T", "T"]}, {"clusters": ["unknown"]},
    {"clusters": "T"}, {"palette": "blue"}, {"palette": "x" * 65536},
])
def test_invalid_presets(changes):
    with pytest.raises(ValueError):
        restore(**changes)


def test_pair_workspace():
    app = AppTest.from_file(Path(__file__).resolve().parents[1] / "app.py", default_timeout=30)
    app.session_state["workspace"] = "UMAP explorer"
    app.run()
    app.toggle[0].set_value(True).run()
    app.selectbox(key="pair_right").set_value("CD3D")
    app.multiselect(key="pair_clusters").set_value(["B cells"]).run()
    assert not app.error and not app.exception
    assert any("342 cells" in c.value for c in app.caption)
    assert app.metric[0].value == "86.0% above zero"
    app.selectbox(key="pair_right").set_value("MS4A1").run()
    assert "different genes" in app.info[0].value
    app.toggle[0].set_value(False).run()
    assert not app.exception and app.metric[0].value == "2,638"
