"""H5AD map selection and Streamlit integration."""
from io import BytesIO
from pathlib import Path

import anndata as ad
import numpy as np
import pytest
from scipy import sparse
from streamlit.testing.v1 import AppTest

from marker_gene_finder._umap_upload import embedding, read_panel


@pytest.fixture
def sample():
    data = ad.AnnData(np.array([[1., 2.], [3., 4.]]))
    data.var_names = ["A", "B"]
    data.obs["cluster"] = ["one", "two"]
    data.obsm["X_umap"] = np.array([[1., 2., 3.], [4., 5., 6.]])
    data.layers["counts"] = sparse.csr_matrix(data.X * 2)
    raw = ad.AnnData(sparse.csr_matrix([[0., 7., 8.], [1., 9., 10.]]))
    raw.var_names = ["A", "B", "C"]
    data.raw = raw
    return data


@pytest.mark.parametrize("source,genes,expected", [
    ("X", ["B", "A"], [[2, 1], [4, 3]]),
    ("Layer: counts", ["B", "A"], [[4, 2], [8, 6]]),
    ("raw.X", ["C", "A"], [[8, 0], [10, 1]]),
])
def test_backed_panel(tmp_path, sample, source, genes, expected):
    path = tmp_path / "sample.h5ad"
    sample.write_h5ad(path)
    data = ad.read_h5ad(path, backed="r")
    try:
        panel = read_panel(data, embedding(data), "cluster", source, genes)
        assert panel.columns.tolist() == ["UMAP1", "UMAP2", "Cluster", *genes]
        assert panel.UMAP2.tolist() == [2, 5]
        assert panel.Cluster.tolist() == ["one", "two"]
        np.testing.assert_array_equal(panel[genes], expected)
    finally:
        data.file.close()


def test_bad_embeddings(sample):
    sample.obsm["X_umap"][0, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        embedding(sample)
    sample.obsm["X_umap"] = np.zeros((2, 1))
    with pytest.raises(ValueError, match="two coordinate"):
        embedding(sample)
    del sample.obsm["X_umap"]
    with pytest.raises(ValueError, match="saved UMAP"):
        embedding(sample)


def test_invalid_selection(sample):
    sample.X[0, 0] = -1
    with pytest.raises(ValueError, match="nonnegative"):
        read_panel(sample, embedding(sample), "cluster", "X", ["A"])
    sample.obs["cluster"] = ["one", None]
    with pytest.raises(ValueError, match="complete"):
        read_panel(sample, embedding(sample), "cluster", "X", ["B"])


def test_uploaded_workspace(sample, tmp_path, monkeypatch):
    path = tmp_path / "sample.h5ad"
    sample.write_h5ad(path)
    upload = BytesIO(path.read_bytes())
    upload.name = path.name
    monkeypatch.setattr("streamlit.file_uploader", lambda *args, **kwargs: upload)
    app = AppTest.from_file(Path(__file__).resolve().parents[1] / "app.py", default_timeout=30)
    app.session_state["workspace"] = "UMAP explorer"
    app.run()
    app.selectbox[1].set_value("raw.X").run()
    app.multiselect[0].set_value(["C", "A"]).run()
    assert not app.exception and not app.error
    assert app.metric[0].value == "2"
    assert app.metric[1].value == "100.0%"
    assert "raw.X" in app.text[0].value
    app.toggle[0].set_value(True).run()
    assert not app.exception and not app.error
    assert app.metric[0].value == "100.0% above zero"
    assert app.metric[1].value == "50.0% above zero"
