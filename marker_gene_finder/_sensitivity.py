"""Descriptive sensitivity analysis of precomputed PBMC3k quality summaries."""
import pandas as pd


def assess_quality(cells, min_genes, min_counts, max_mito_pct):
    result = cells.assign(
        low_genes=cells.genes < min_genes,
        low_counts=cells.counts < min_counts,
        high_mito=cells.mito_fraction > max_mito_pct / 100,
    )
    result["flagged"] = result.low_genes | result.low_counts | result.high_mito
    summary = result.groupby("cluster").agg(
        cells=("cell", "size"), flagged=("flagged", "sum"),
        low_genes=("low_genes", "sum"), low_counts=("low_counts", "sum"),
        high_mito=("high_mito", "sum"),
    )
    summary["flagged_fraction"] = summary.flagged / summary.cells
    return result, summary.sort_values("flagged_fraction", ascending=False, kind="stable")


def sensitivity(cells, min_genes=500, min_counts=1000):
    """Compare three illustrative limits while preserving the original denominators."""
    if cells.empty or cells.cell.duplicated().any() or cells.isna().any().any():
        raise ValueError("Expected complete observations with unique cell IDs.")
    frames = []
    for limit in (3, 4, 5):
        flags, summary = assess_quality(cells, min_genes, min_counts, limit)
        summary = summary.sort_index().copy()
        summary["retained"] = summary.cells - summary.flagged
        retained = int(summary.retained.sum())
        summary["initial_share"] = summary.cells / len(cells)
        summary["retained_share"] = summary.retained / retained if retained else float("nan")
        summary["shift_pp"] = 100 * (summary.retained_share - summary.initial_share)
        only_mito = flags.high_mito & ~(flags.low_genes | flags.low_counts)
        summary["mito_only"] = only_mito.groupby(flags.cluster).sum()
        frames.append(summary.assign(min_genes=min_genes, min_counts=min_counts, max_mito_pct=limit))
    return pd.concat(frames).reset_index()
