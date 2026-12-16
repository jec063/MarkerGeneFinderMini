# Can a cell population shrink and still gain share?

In the public PBMC3k example, CD4 T cells lose 159 observations under one quality screen, yet their share of the remaining sample rises by 3.18 percentage points. The difference matters when interpreting a plot of relative abundance. A change in which observations qualify for the plot can change the apparent composition even when the underlying sample is identical.

![Changes in cluster share across three mitochondrial limits, in percentage points](images/pbmc-sensitivity.png)

[Inspect the 24 results](pbmc-sensitivity.csv) · [Open Studio](https://cellcopilot-marker-finder.streamlit.app/) · [Analysis code](../scripts/pbmc_sensitivity.py)

## What stayed fixed?

The [bundled table](../data/pbmc_quality.csv) contains 2,638 unique cell IDs, eight existing cluster labels and three quality measurements per cell. All three measurements are present for every cell. The [extraction script](../scripts/extract_pbmc_umap.py) uses the public [CELLxGENE PBMC3k example](https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad). It reads the supplied labels and quality fields. The analysis uses no expression matrix and never reassigns cluster membership.

| Source field | Table column | Interpretation |
| --- | --- | --- |
| louvain | cluster | Original group label |
| n_genes | genes | Detected genes |
| n_counts | counts | Total counts |
| percent_mito | mito_fraction | Fraction on a 0–1 scale, so 0.03 means 3% |

The source URL can change. The [source check](../experiments/pbmc_h5ad_source_check/README.md) records the H5AD digest. The reproduction script checks the bundled CSV against SHA-256 `ac4a15a4bc72957eb5b1afa2edfeccef42f4ff3f598ba9e560e6988e754bce29`.

## What varied?

For each illustrative limit, flag a cell if it has fewer than 500 detected genes, fewer than 1,000 counts or a mitochondrial fraction above the limit. Equality passes. A cell meeting multiple conditions counts once. “Retained” means unflagged in a hypothetical subset. Studio leaves the data intact.

| Limit | Above limit | Above limit only | Flagged by any rule | Retained |
| --- | ---: | ---: | ---: | ---: |
| 3% | 381 | 334 | 522 (19.79%) | 2,116 |
| 4% | 80 | 65 | 253 (9.59%) | 2,385 |
| 5% | 0 | 0 | 188 (7.13%) | 2,450 |

The two minimums flag 187 and 127 cells respectively, with 126 in common. Their union is 188. Adding the “above limit only” column recovers each total. Tightening the limit from 4% to 3% adds 269 flagged cells. The largest observed mitochondrial fraction is just under 5%, so the 5% scenario isolates the two minimums in this sample.

## Read the denominator

For each group, subtract its share of all cells from its share of all retained cells and multiply by 100. The result is a change in percentage points. If nothing remains, the retained share and change are undefined.

* **CD4 T cells** go from 1,144 / 2,638 (43.37%) to 985 / 2,116 (46.55%) at 3%. Their count falls by 13.9%, while the overall count falls by 19.8%. That difference explains the increase in share.
* **CD14+ Monocytes** go from 480 to 349, losing 1.70 percentage points of sample share.
* **Megakaryocytes** lose 12 of 15 observations. An 80% flag rate moves the overall share by just −0.43 percentage points. One cell changes this small group's flag rate by 6.67 percentage points.

These measures answer different questions. To see which groups lose the most observations proportionally, read the within-group flag rate. To see how the remaining sample looks, read the change in share.

## Limitations and next test

This is one processed sample with fixed labels and no independent quality verdict for each cell. The comparison cannot identify an optimal cutoff, infer a biological change or establish that these patterns generalize. The three scenarios reuse the same cells.

A follow-up could fix the comparison in advance and repeat it separately for independent donors with comparable labels. Report the direction and spread of each group's change across donors, including groups with few observations. The unit for assessing reproducibility across people would be the donor.

## Reproduce the comparison

In Studio choose **Home → Review quality**. Keep the default minimums and choose **Download sensitivity table**. The three fixed limits in the comparison are independent of the single-scenario mitochondrial slider.

From the [source checkout](../README.md#run-locally) with requirements installed, run

```bash
python scripts/pbmc_sensitivity.py
python -m pytest -q tests/test_sensitivity.py
```

The script rebuilds the chart and CSV offline. Each of eight groups appears once per limit. Sum counts within a single limit to avoid counting the same cells three times.
