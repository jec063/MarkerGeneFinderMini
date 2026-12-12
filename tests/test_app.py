"""Tests for the Streamlit interface."""

from pathlib import Path

from streamlit.testing.v1 import AppTest

from marker_gene_finder.version import APP_VERSION


APP_PATH = Path(__file__).resolve().parents[1] / "app.py"


def test_app_loads_without_errors():
    """The app should load and request an expression-data upload."""
    app = AppTest.from_file(APP_PATH).run()
    app.radio(key="workspace").set_value("Marker finder").run()

    assert len(app.exception) == 0
    assert "CellCoPilot Marker Gene Finder" in app.title[0].value
    assert any(f"Version {APP_VERSION}" in item.value for item in app.caption)
    assert app.info[0].value == "Upload a CSV or H5AD file to begin."

def test_example_data_flow():
    """Example data can be analyzed, and switching inputs clears results."""
    app = AppTest.from_file(APP_PATH).run()
    app.radio(key="workspace").set_value("Marker finder").run()
    app.checkbox(key="use_example_data").check().run()

    assert len(app.exception) == 0
    assert len(app.error) == 0
    assert any("Using the bundled example CSV" in item.value for item in app.info)

    button = next(
        item for item in app.button if item.label == "Find marker genes"
    )
    button.click().run(timeout=30)

    assert len(app.exception) == 0
    assert len(app.error) == 0
    markers = app.session_state["marker_results"]
    assert not markers.empty
    assert markers["cluster"].nunique() == 4
    assert {"CD3D", "MS4A1", "LST1", "PECAM1"}.issubset(set(markers["gene"]))

    settings = app.session_state["analysis_settings"]
    assert settings["schema_version"] == 2
    assert settings["settings"]["input_file"] == "example_expression.csv"
    assert settings["app_version"] == APP_VERSION
    assert settings["settings"]["example_data"] is True
    assert settings["settings"]["engine"] == "native"
    assert settings["settings"]["expression_source"] == "CSV"
    assert settings["settings"]["layer"] is None
    assert settings["settings"]["use_raw"] is False
    assert settings["settings"]["cluster_column"] == "cluster"
    assert settings["settings"]["pseudocount"] == 0.1
    assert settings["settings"]["clusters"] == 4
    assert settings["settings"]["min_cluster_size"] == 1
    assert settings["settings"]["min_cells_expressing"] == 0
    assert settings["settings"]["min_cluster_mean"] == 0.0
    assert settings["settings"]["min_mean_difference"] == 0.0
    assert settings["settings"]["max_other_mean"] is None
    assert settings["settings"]["max_cells_expressing_out"] is None
    assert settings["settings"]["marker_rows"] == len(markers)

    top_n_widget = next(
        item for item in app.number_input if item.label == "Markers per cluster"
    )
    assert settings["settings"]["top_n"] == int(top_n_widget.value)
    assert settings["settings"]["filter_preset"] == "Permissive"
    top_n_widget.set_value(1).run()
    assert len(app.exception) == 0
    assert "marker_results" not in app.session_state
    assert "analysis_settings" not in app.session_state

    next(
        item for item in app.button if item.label == "Find marker genes"
    ).click().run(timeout=30)
    assert len(app.exception) == 0
    assert len(app.error) == 0
    assert app.session_state["analysis_settings"]["settings"]["top_n"] == 1

    app.checkbox(key="use_example_data").uncheck().run()

    assert len(app.exception) == 0
    assert "marker_results" not in app.session_state
    assert "analysis_settings" not in app.session_state
    assert app.info[0].value == "Upload a CSV or H5AD file to begin."


def test_filter_preset_updates_core_controls() -> None:
    """Selecting a preset updates its filters before analysis."""
    app = AppTest.from_file(APP_PATH).run()
    app.radio(key="workspace").set_value("Marker finder").run()
    app.checkbox(key="use_example_data").check().run()

    preset = next(item for item in app.selectbox if item.label == "Filter preset")
    preset.select("Balanced").run()

    assert app.session_state["filter_preset"] == "Balanced"
    assert app.session_state["min_pct"] == 0.25
    assert app.session_state["max_pct_out"] == 0.5
    assert app.session_state["min_log2fc"] == 0.5
    assert app.session_state["min_pct_difference"] == 0.1
    assert app.session_state["max_p_adj"] == 0.05


def test_settings_import_controls_are_available() -> None:
    """The app should expose settings upload and application controls."""
    app = AppTest.from_file(APP_PATH).run()
    app.radio(key="workspace").set_value("Marker finder").run()
    app.checkbox(key="use_example_data").check().run()

    assert any(
        item.label == "Import analysis settings" for item in app.file_uploader
    )
    apply_button = next(
        item for item in app.button if item.label == "Apply imported settings"
    )
    assert apply_button.disabled is True
    assert any(
        item.label == "Download current profile" for item in app.get("download_button")
    )
    assert any(
        item.label == "Reset profile to defaults" for item in app.button
    )


def test_h5ad_negative_source_warning_is_specific_to_selected_matrix(tmp_path, monkeypatch):
    """Warn before analysis without claiming that nonnegative raw is normalized."""
    import io
    import anndata as ad
    import numpy as np
    import pandas as pd
    import streamlit as st

    data = ad.AnnData(np.array([[-1., 1.], [1., -1.]]),
                      obs=pd.DataFrame({'cluster': ['A', 'B']}, index=['a','b']))
    data.raw = ad.AnnData(np.array([[1., 0.], [0., 1.]]), obs=data.obs.copy())
    path = tmp_path / 'source.h5ad'
    data.write_h5ad(path)
    uploaded = io.BytesIO(path.read_bytes())
    uploaded.name = path.name
    monkeypatch.setattr(st, 'file_uploader', lambda label, **kwargs:
                        uploaded if label == 'Upload an expression CSV or H5AD file' else None)
    app = AppTest.from_file(APP_PATH).run()
    app.radio(key="workspace").set_value("Marker finder").run()
    assert not app.exception
    assert any('contains negative values' in item.value for item in app.warning)
    assert any('assume nonnegative expression' in item.value for item in app.warning)
    assert 'marker_results' not in app.session_state
    source = next(item for item in app.selectbox if item.label == 'Expression matrix')
    source.set_value(('raw', None)).run()
    assert not app.exception
    assert not any('contains negative values' in item.value for item in app.warning)


def test_umap_explorer_filters_and_returns_to_finder():
    import pandas as pd

    app = AppTest.from_file(APP_PATH, default_timeout=30).run()
    app.radio(key="workspace").set_value("UMAP explorer").run()
    assert not app.exception
    assert app.metric[0].value == "2,638"
    app.selectbox[0].set_value("CD3D")
    next(r for r in app.radio if r.label == "Color cells by").set_value("Expression")
    app.multiselect[0].set_value(["B cells", "NK cells"]).run()
    assert not app.exception
    cells = pd.read_csv(APP_PATH.parent / "data/pbmc_umap.csv")
    subset = cells[cells.Cluster.isin(["B cells", "NK cells"])]
    assert app.metric[0].value == "496"
    assert app.metric[1].value == f"{(subset.CD3D > 0).mean():.1%}"
    app.radio(key="workspace").set_value("Marker finder").run()
    assert app.info[0].value == "Upload a CSV or H5AD file to begin."


def test_expression_panel_selection_and_metrics():
    app = AppTest.from_file(APP_PATH, default_timeout=30).run()
    app.radio(key="workspace").set_value("UMAP explorer").run()
    app.multiselect[0].set_value(["B cells"])
    app.multiselect[1].set_value(["MS4A1"])
    next(r for r in app.radio if r.label == "Heatmap color").set_value("Detection rate").run()
    assert not app.exception
    assert any(title.value == "Heatmap · detection rate" for title in app.subheader)
    assert any(item.label == "Download both plots as PDF" for item in app.get("download_button"))
    app.multiselect[1].set_value([]).run()
    assert not app.exception


def test_expression_panel_preserves_order_and_zeros():
    import pandas as pd
    from marker_gene_finder._expression_panel import panel_data

    cells = pd.DataFrame({"Cluster": ["B", "A", "B"], "X": [0, 0, 4], "Y": [0, 0, 0]})
    result = panel_data(cells, ["Y", "X"])
    assert list(result.gene) == ["Y", "X", "Y", "X"]
    assert list(result.mean_expression) == [0, 0, 0, 2]
    assert list(result.fraction_expressing) == [0, 0, 0, 0.5]
    assert list(result.expressing_cells) == [0, 0, 0, 1]
    assert list(result.cells) == [1, 1, 2, 2]


def test_quality_overlap_and_inclusive_limits():
    import pandas as pd
    from marker_gene_finder._quality_view import assess_quality

    cells = pd.DataFrame({
        "cell": ["a", "b", "c"], "cluster": ["X", "X", "Y"],
        "genes": [500, 300, 600], "counts": [1000, 900, 1200],
        "mito_fraction": [0.04, 0.05, 0.01],
    })
    result, summary = assess_quality(cells, 500, 1000, 4.0)
    assert result.flagged.tolist() == [False, True, False]
    assert summary.loc["X"].to_dict() == {
        "cells": 2, "flagged": 1, "low_genes": 1, "low_counts": 1,
        "high_mito": 1, "flagged_fraction": 0.5,
    }
    assert summary.loc["Y", "flagged"] == 0


def test_quality_workspace_extremes():
    app = AppTest.from_file(APP_PATH, default_timeout=30).run()
    app.radio(key="workspace").set_value("Data quality").run()
    assert not app.exception
    assert [metric.value for metric in app.metric] == ["2,638", "253", "2,385", "9.6%"]
    app.slider[0].set_value(2500).run()
    assert app.metric[3].value == "100.0%"
    app.slider[0].set_value(0)
    app.slider[1].set_value(0)
    app.slider[2].set_value(5.0).run()
    assert app.metric[1].value == "0"
    app.radio(key="workspace").set_value("Marker finder").run()
    assert not app.slider and not app.exception
