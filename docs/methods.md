# Input formats and analysis methods

[Studio home](../README.md) · [Documentation index](../README.md#documentation)

The program compares gene expression inside each cluster with all other cells and by default ranks genes using log2 fold change.

## Input

The program accepts `.csv` and `.h5ad` expression files.

A CSV file contains:

- one row per cell
- an optional cell-identifier column
- a cluster-label column
- numeric gene-expression columns

See `data/example_expression.csv` for an example.

An H5AD file uses:

- `AnnData.X` by default, a named layer, or `AnnData.raw.X` for the cell-by-gene expression matrix
- `AnnData.obs_names` for cell identifiers
- a selected `AnnData.obs` column for cluster labels
- `AnnData.var_names` for X and layers, or `AnnData.raw.var_names` when selecting raw

Dense and sparse expression matrices are supported. The native
engine converts the expression matrix to an in-memory dense table.
The Scanpy engine works directly with the AnnData object and preserves
sparse matrices, so it is recommended for larger sparse H5AD datasets.

Before the Native engine materializes an H5AD expression matrix, it estimates
the dense matrix size from its shape and numeric data type. Conversion stops
when the estimate exceeds the default 2,048 MiB safety limit, avoiding a large
unexpected allocation. Use Scanpy to preserve sparse storage, change the CLI
limit with `max_dense_memory_mb`, or explicitly set it to `null` to disable the
guard. CSV inputs and Scanpy analysis are not subject to this dense-conversion
limit. Negative, non-finite, Boolean, and non-numeric limits are rejected.

The Native engine also calculates gene statistics in chunks of 1,000 genes to
limit temporary per-cluster arrays. Use `gene_chunk_size` in the configuration to tune this for
the available memory. Benjamini-Hochberg correction is still applied across
all tested genes in a cluster, so changing the chunk size does not change
marker values, ordering, or adjusted p-values.

The subcommand CLI prints a final summary. Library callers can supply a
`progress_callback` to `find_markers()`, `find_markers_scanpy()`, or `run()`;
the callback receives the completed count, total count, and cluster label.

Native command-line analysis can process independent target clusters
concurrently with `workers` in the configuration. The default is one worker, which preserves the
lowest peak-memory behavior. Multiple workers preserve cluster ordering and
marker results, but each active worker needs its own temporary gene-chunk
arrays, so increase the value only when additional memory is available. Scanpy
already performs its ranking in one engine call and therefore requires one
worker.

Before committing to an analysis, use `marker-gene-finder inspect INPUT --output REPORT` to scan an input and
write a machine-readable preflight report without calculating markers. The
report includes the application version, expression source, cell, gene, and
cluster counts, storage type, estimated dense expression size, configured
Native safety limit, and an operational engine recommendation with its
reasons. Sparse H5AD inputs and H5AD inputs that exceed the Native limit
recommend Scanpy; CSV and dense H5AD inputs within the limit recommend Native.
This is resource guidance, not a claim that the engines use identical
statistics. H5AD inspection opens the file in backed mode; CSV inspection reads bounded
10,000-row chunks rather than loading the entire table solely for preflight.
Inspection reports normalize the configured memory limit to a regular JSON
number, including when library callers provide a NumPy numeric scalar.

Use `marker-gene-finder plan INPUT --output REPORT` to turn the same preflight data into a versioned execution
plan without calculating markers. Plans keep `requested_engine`,
`recommended_engine`, and `resolved_engine` separate, record resolved Native
chunk and worker settings, and report conflicts through `can_execute` and
`warnings`. Explicit engine choices are never silently replaced.

The opt-in `"engine": "auto"` configuration mode follows the preflight resource recommendation
for each input: CSV uses Native, sparse H5AD uses Scanpy, and dense H5AD uses
Native unless its estimated dense representation exceeds the configured
safety limit. The default remains `native`, and automatic selection is
resource-based rather than a guarantee of statistically identical results.

## Analysis engines

MarkerGeneFinderMini provides two analysis engines:

- **Native:** the original CellCoPilot implementation for CSV and H5AD input.
- **Scanpy:** an H5AD-only engine using `scanpy.tl.rank_genes_groups()` with the Wilcoxon method and Benjamini-Hochberg correction.

The native engine remains the default. Scanpy works directly with AnnData and reports its own approximate log2 fold changes.

Select one or more **Clusters to analyze** in the web interface to limit the
reported groups. Each selected cluster is still compared with every other cell.
In the CLI configuration, set `"target_clusters": ["0", "2"]`, for example.
Omitting it analyzes every cluster.
Set **Minimum cells per target cluster** or use `min_cluster_size` in the configuration to avoid
testing undersized groups. Small clusters remain part of the one-versus-rest
reference population; they are only excluded as analysis targets. The default
of `1` preserves the previous behavior.

Exact genes and gene-name prefixes can be excluded before testing. In the web
interface, enter comma-separated values under **Exclude genes** or **Exclude
gene prefixes**. In the CLI configuration, set the `excluded_genes` or `excluded_prefixes` arrays.
No exclusions are applied by default; organism-specific naming conventions
remain under the user's control.

The web interface provides **Permissive**, **Balanced**, and **High
specificity** filter presets. A preset supplies starting values for the core
expression-fraction, fold-change, and adjusted-p-value filters without changing
cluster selection, gene exclusions, or the remaining advanced controls. Editing
one of those core thresholds marks the configuration as **Custom**. The selected
preset name and the resulting individual thresholds are retained in exported
analysis settings.

## Method

For each cluster and gene, the program calculates:

1. Number of cells inside the target cluster and in the reference population
2. Mean expression inside the cluster
3. Mean expression outside the cluster
4. Difference between target-cluster and reference mean expression
5. Fraction of cells expressing the gene inside and outside the cluster
6. Number of cells expressing the gene inside and outside the cluster
7. Difference between the inside and outside expression fractions
8. Log2 fold change
9. One-sided Wilcoxon-Mann-Whitney p-value
10. Benjamini-Hochberg adjusted p-value

```text
log2FC = log2(
    (cluster_mean + pseudocount)
    /
    (other_mean + pseudocount)
)
```

The native engine default pseudocount is `0.1`.

The `cluster_size` and `reference_size` result columns record the sample sizes
used for each one-versus-rest comparison. They are included in the results CSV
and analysis bundle so statistical context remains attached to every marker.

By default, genes with negative log2 fold change are excluded. A higher minimum log2 fold-change threshold can be used to require stronger enrichment.

Statistical testing uses a one-sided Mann-Whitney U test, which is the Wilcoxon rank-sum test for independent samples. The alternative hypothesis is that expression is higher inside the cluster than outside it. For each cluster, p-values for all genes are adjusted together using the Benjamini-Hochberg false-discovery-rate procedure.

Results are ranked after applying the selected thresholds. Choose log2 fold
change (the default), target-cluster mean expression, target-cluster expressing
cell count, outside-cluster expressing-cell count, mean-expression difference,
expression-fraction difference, or adjusted p-value in the web interface or
with `rank_by` in the configuration. Ranking by
`cells_expressing_in` prioritizes markers supported by the largest absolute
number of target cells. Ranking by `cells_expressing_out` prioritizes genes
detected in the fewest reference-population cells. The existing fold-change
and gene-name tie-breakers keep both orderings deterministic. The output
includes raw p-values in `p_value` and adjusted p-values in `p_adj`.
The one-based `rank` column records each gene's position within its cluster
after filtering, so ranks restart at 1 for every cluster.
Use the minimum expression-fraction difference to require markers to be
expressed in a larger share of target-cluster cells than other cells.
Use the maximum outside-cluster expression fraction to exclude broadly
expressed genes even when they are enriched in the target cluster. Its default
of `1.0` preserves the previous behavior.
Use the minimum target-cluster expressing-cell count to require evidence from
a specific number of cells in addition to the fractional expression threshold.
Set **Minimum target-cluster cells expressing gene** in the web interface or
use `min_cells_expressing` in the CLI configuration. Its default of `0` preserves the
previous behavior.
Use the minimum target-cluster mean-expression threshold to remove genes whose
average expression inside the target cluster is too low on the input matrix's
existing scale. Set **Minimum target-cluster mean expression** in the web
interface or use `min_cluster_mean` in the CLI configuration. Its default of `0.0`
preserves the previous behavior.
Use the optional maximum outside-cluster mean-expression threshold to exclude
genes with excessive average expression in the reference population. Enable
**Limit outside-cluster mean expression** in the web interface or pass
`max_other_mean` in the CLI configuration. The value uses the input matrix's existing
scale, and omitting it preserves the previous behavior.
Use the optional maximum outside-cluster expressing-cell count to cap the
absolute number of reference cells in which a marker is detected. Enable
**Limit outside-cluster cells expressing gene** in the web interface or pass
`max_cells_expressing_out` in the CLI configuration. Omitting it preserves the previous
behavior.
Use the minimum mean-expression difference to require a marker's target-cluster
mean to exceed its reference mean by a chosen absolute amount on the input
matrix's existing scale. The `mean_difference` output column records this
target-minus-reference value. Set **Minimum mean-expression difference** in the
web interface or use `min_mean_difference` in the CLI configuration. Its default of `0.0`
preserves the previous behavior.

The default maximum adjusted p-value is `1.0`, which preserves all otherwise eligible markers. Set a lower value, such as `0.05`, to retain only markers that pass the selected false-discovery-rate threshold.

See [CLI workflows](cli.md) for file examples and [Engine plugins](engine-plugins.md) for custom integrations.
