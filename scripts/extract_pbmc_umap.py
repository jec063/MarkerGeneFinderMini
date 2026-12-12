"""Regenerate the explorer CSV from the pinned CELLxGENE PBMC3k example."""
import hashlib
from pathlib import Path
import sys

import anndata
import pandas as pd

SOURCE_SHA256 = "0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc970025fe38"
GENES = "MS4A1 CD79A CD3D IL7R CD8A NKG7 GNLY LST1 FCGR3A S100A8 CST3 PPBP".split()


def extract(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("Unexpected PBMC3k input checksum")
    data = anndata.read_h5ad(path)
    cells = pd.DataFrame(data.obsm["X_umap"], columns=["UMAP1", "UMAP2"])
    cells["Cluster"] = data.obs["louvain"].to_numpy()
    cells[GENES] = data.raw[:, GENES].X.toarray()
    return cells


if __name__ == "__main__":
    extract(Path(sys.argv[1])).to_csv(Path(__file__).resolve().parents[1] / "data/pbmc_umap.csv", index=False)
