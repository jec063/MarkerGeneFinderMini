"""Read a small expression panel from an H5AD with an existing embedding."""
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
import streamlit as st


def embedding(data):
    if not 1 <= data.n_obs <= 20_000:
        raise ValueError("Choose a file with 1 to 20,000 cells for the interactive map.")
    if "X_umap" not in data.obsm:
        raise ValueError("This file needs saved UMAP coordinates in obsm['X_umap'].")
    coords = data.obsm["X_umap"]
    if coords.ndim != 2 or coords.shape[1] < 2:
        raise ValueError("UMAP needs at least two coordinate columns.")
    coords = coords.iloc[:, :2] if isinstance(coords, pd.DataFrame) else coords[:, :2]
    values = coords.toarray() if sparse.issparse(coords) else np.asarray(coords)
    if values.dtype.kind not in "iuf" or not np.isfinite(values).all():
        raise ValueError("UMAP coordinates must be finite numbers.")
    return pd.DataFrame(values, columns=["UMAP1", "UMAP2"])


def read_panel(data, frame, column, source, genes):
    labels = data.obs[column]
    if labels.isna().any() or labels.astype(str).str.strip().eq("").any() or not 1 <= labels.nunique() <= 20:
        raise ValueError("Choose a cluster column with complete labels and at most 20 groups.")
    if not 1 <= len(genes) <= 12 or set(genes).intersection(frame.columns) or "Cluster" in genes:
        raise ValueError("Select 1–12 genes. UMAP1, UMAP2 and Cluster are reserved plot labels.")
    owner = data.raw if source == "raw.X" else data
    matrix = data.layers[source[7:]] if source.startswith("Layer: ") else owner.X
    positions = owner.var_names.get_indexer(genes)
    if (positions < 0).any():
        raise ValueError("Choose genes from the selected expression source.")
    # HDF5 fancy indexing requires increasing indices. Restore the user's order.
    order = np.argsort(positions)
    block = matrix[:, positions[order]]
    values = block.toarray() if sparse.issparse(block) else np.asarray(block)
    if values.dtype.kind not in "iuf" or not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Selected genes need finite, nonnegative expression. Check preprocessing or choose another source.")
    result = frame.copy()
    result["Cluster"] = labels.astype(str).to_numpy()
    result[genes] = values[:, np.argsort(order)]
    return result


def uploaded_panel(upload):
    with TemporaryDirectory() as folder:
        path = Path(folder) / "input.h5ad"
        path.write_bytes(upload.getbuffer())
        data = ad.read_h5ad(path, backed="r")
        try:
            frame = embedding(data)
            columns = list(data.obs.columns)
            if not columns:
                raise ValueError("This file needs a cluster label column in obs.")
            preferred = next((c for c in ("leiden", "louvain", "cluster") if c in columns), columns[0])
            column = st.selectbox("Cluster labels", columns, index=columns.index(preferred))
            sources = ["X"] if data.X is not None else []
            if data.raw is not None:
                sources.append("raw.X")
            sources.extend(f"Layer: {key}" for key in data.layers)
            if not sources:
                raise ValueError("No expression matrix is available.")
            source = st.selectbox("Expression matrix", sources)
            names = data.raw.var_names if source == "raw.X" else data.var_names
            if not names.is_unique:
                raise ValueError("The selected source needs unique gene names.")
            genes = st.multiselect("Map genes", names.tolist(), max_selections=12,
                                   placeholder="Search for 1–12 genes")
            if not genes:
                st.info("Select at least one gene to display the uploaded map.")
                return None
            return read_panel(data, frame, column, source, genes), source, column
        finally:
            data.file.close()
