from pathlib import Path

import pandas as pd
import pytest

from marker_gene_finder._sensitivity import sensitivity


ROOT = Path(__file__).resolve().parents[1]


def test_case_study_reproduces_all_counts():
    cells = pd.read_csv(ROOT / "data/pbmc_quality.csv")
    study = sensitivity(cells)
    pd.testing.assert_frame_equal(study, pd.read_csv(ROOT / "docs/pbmc-sensitivity.csv"),
                                  check_dtype=False, rtol=1e-8)
    for limit, total, exclusive in [(3, 522, 334), (4, 253, 65), (5, 188, 0)]:
        s = study[study.max_mito_pct == limit].set_index("cluster")
        assert s.flagged.sum() == total
        assert s.mito_only.sum() == exclusive
        assert s.shift_pp.sum() == pytest.approx(0)
        for name, group in cells.groupby("cluster"):
            retained = group.query("genes >= 500 and counts >= 1000 and mito_fraction <= @limit / 100")
            assert len(retained) == s.loc[name, "retained"]
            assert s.loc[name, "shift_pp"] == pytest.approx(
                100 * (len(retained) / (2638 - total) - len(group) / 2638))


def test_threshold_equality_and_empty_denominator():
    cells = pd.DataFrame({"cell": ["a"], "cluster": ["x"], "genes": [500],
                          "counts": [1000], "mito_fraction": [0.04]})
    study = sensitivity(cells)
    assert study.flagged.tolist() == [1, 0, 0]
    assert pd.isna(study.shift_pp.iloc[0])
    assert study.shift_pp.iloc[1] == 0
    with pytest.raises(ValueError):
        sensitivity(pd.concat([cells, cells]))
