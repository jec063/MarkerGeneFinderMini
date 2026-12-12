# CellCoPilot Studio · Marker Gene Finder Mini

Find candidate marker genes in clustered expression data, explore human blood cells on an interactive map, and compare ranked gene lists. Marker Gene Finder Mini is the first working component of CellCoPilot.

**[Open the Streamlit app](https://cellcopilot-marker-finder.streamlit.app/)** · [Compare two runs](https://cellcopilot-compare-runs.streamlit.app/) · [Run locally](#run-locally) · [Get v5.0.0](https://github.com/jec063/MarkerGeneFinderMini/releases/tag/v5.0.0)

[![CellCoPilot Studio home with a preview of the bundled PBMC3k map and shortcuts to each workspace](docs/images/studio.png)](https://cellcopilot-marker-finder.streamlit.app/)

## Try Studio in a minute

1. Open **Home** → **Load example data**. Click **Find marker genes**, then **Save snapshot** under the results.
2. Choose **Home** → **Resume project**. In **Projects**, download the project JSON before closing the session.
3. For a visual tour, select **UMAP explorer** or **Data quality** in the sidebar. On a phone, use the top-left chevron to open the sidebar.

Save a snapshot before switching workspaces. Unsaved results and file selections close when you leave the finder. Studio follows your light or dark theme on recent Streamlit releases. You can also select **Settings** → **Theme** in the Streamlit menu.

<details>
<summary>Preview dark mode</summary>

![Studio home in dark mode](docs/images/studio-dark.png)

</details>

**Upgrading from v4?** The app now opens on Home. Choose **Marker finder** in the sidebar for the previous starting screen. Existing project JSON files still open. For a private installation, [set up a local library](#private-local-library) to keep revisions across restarts.

## Review a project timeline

[![Printable comparison of two v4.7 snapshots in v4.8 showing the row count falling from eight to four, a review note, file hashes and two changed fields](docs/images/project-audit.png)](https://cellcopilot-marker-finder.streamlit.app/)

Open **Projects** and [save or load a project](#save-and-compare-projects). The chart shows result rows in save order. Hover over a bar for its timestamp, source filename and note.

- **Edit snapshot notes** → choose a snapshot → enter up to 500 characters → **Save note**. Download the updated project JSON to keep the change. Saving an empty note removes it.
- **Search open projects** checks project names, snapshot names, input filenames and notes. It searches the current session only.
- With two or more snapshots, pick **Before** and **After** → **Download audit report**. Open the HTML offline or print to PDF. The report includes the full project timeline and details for the selected pair. Review notes, labels and settings before sharing.

The preview shows snapshots originally saved in v4.7. Unannotated projects keep the v1 archive format. Projects with notes use v2 and require v4.8 or later. Removing all notes returns the project to v1.

### Verify a downloaded project offline

Use Python 3.10–3.12 and the [standalone verifier](marker_gene_finder/verify_project.py) from the source archive. No package installation is needed. Run these examples from the repository root, replacing filenames and snapshot names as needed.

```bash
python marker_gene_finder/verify_project.py cellcopilot-project.json
python marker_gene_finder/verify_project.py cellcopilot-project.json --snapshot "Run 1" --input data/example_expression.csv
```

The first command checks the archive checksum, snapshot structure and CSV row counts. It prints JSON with CSV hashes and marks the input as unchecked. The second also hashes the source file and compares it with the selected snapshot. Omit `--snapshot` to require a match for every snapshot. A failed check exits with a nonzero status. Checksums cannot establish authorship or validate scientific conclusions.

## Save and compare projects

[![Projects workspace showing two snapshots of the same file, changed settings and four fewer result rows](docs/images/projects.png)](https://cellcopilot-marker-finder.streamlit.app/)

1. In **Marker finder**, select **Use example data** → **Find marker genes**. Under **Save a project snapshot**, name your project and click **Save snapshot**.
2. Change **Markers per cluster** from 5 to 1, run again and save a second snapshot in the same project.
3. Open **Projects**. The example goes from eight rows to four. The input fingerprint stays the same, and the table shows which recorded fields changed.
4. Choose **Download project JSON** before closing the session. Later, use **Projects** → **Open a project file** → **Open project**. Expand **Inspect and export a snapshot** for its original CSV and settings JSON.

**What travels with the file?** A project contains named snapshots, UTC times, result CSVs, source filenames, settings, versions and SHA-256 fingerprints. The original input file stays separate. Keep it to rerun the analysis. A matching archive checksum checks for accidental changes and cannot prove authorship. Open trusted files only and review the contents before sharing.

By default, projects live in the current Streamlit session. Keep up to five open, with up to 20 snapshots and 16 MiB per project. Use a different name to open a second copy. Comparisons use exact input and CSV bytes, so a formatting change can also change a fingerprint.

## Build an offline dashboard

[![CellCoPilot dashboard with two UMAPs, detection percentages, mean expression and counts for eight clusters](docs/images/dashboard.png)](https://cellcopilot-marker-finder.streamlit.app/)

1. In **UMAP explorer**, turn on **Compare two genes**. For the example above choose **MS4A1**, **CD3D** and **Plasma**.
2. Turn on **Build dashboard**. Add **Cell counts**, edit the title and choose one or two columns. To move a panel to the end, remove it and select it again.
3. Click **Present** in the preview or **Download dashboard HTML** to open it offline. Use **←** and **→** to change slides and **Esc** to return. Printing from either view includes all selected panels.

**Save dashboard settings** downloads a JSON file. Under **Compare two genes**, expand **Restore a saved comparison**, upload the JSON and click **Apply settings**. Reopen the same data first. The file stores the layout and comparison settings, including labels and title, without cell measurements. The HTML contains the displayed results, so review it before sharing.

## Compare two genes on the same map

[![MS4A1 and CD3D across the same 2,638 cells with a shared Plasma color scale](docs/images/paired-maps.png)](https://cellcopilot-marker-finder.streamlit.app/)

**Try it in 30 seconds.** Open **UMAP explorer** → **Compare two genes**.
Choose **MS4A1** and **CD3D**, then select **Plasma**. Filter to **B cells**.
Of the 342 cells shown, 294 have MS4A1 above zero and 20 have CD3D above zero.

- Both maps keep the same coordinates. The shared color scale runs from zero to the highest displayed value across both genes, with a fallback maximum of one for all-zero selections. Check the legend after filtering.
- **Download paired PDF** saves both maps. The dot plot, heatmap and CSV below follow the same cluster filter.
- **Save comparison settings** stores the two genes, palette, cluster selection and source labels in JSON. Open **Restore a saved comparison**, upload the JSON and click **Apply settings** to reuse it.
- For uploaded H5AD files, select at least two map genes first. Settings contain no cell measurements and do not verify file identity. Reopen the original dataset and expression source to reproduce a view.

## Explore a single gene

[![PBMC3k UMAP explorer showing eight colored cell clusters, the MS4A1 expression distribution and a 12-gene heatmap](docs/images/umap.png)](https://cellcopilot-marker-finder.streamlit.app/)

**Try the view above.** Open the app and select **UMAP explorer** under **Workspace**. Keep **MS4A1** selected and switch **Color cells by** to **Expression**. Choose **B cells** under **Clusters** to narrow the view from 2,638 cells to 342. The histogram and heatmap update with your selection.

## Explore your own UMAP

1. Open **UMAP explorer** and upload a trusted H5AD with saved coordinates in `obsm["X_umap"]`. For sensitive files, [run locally](#run-locally).
2. Pick a cluster label from `obs`, then choose **X**, **raw.X** or a named layer. Search **Map genes** for names in that matrix.
3. Filter clusters to update the map, histogram, dot plot and heatmaps. Download the selected figures as PDF or the summaries as CSV.

<details>
<summary>See the uploaded PBMC3k file in Streamlit</summary>

![Streamlit showing the PBMC3k H5AD upload, louvain labels, raw.X and MS4A1 across 2,638 cells](docs/images/umap-upload.png)

To reproduce this view, use the [original example file](experiments/pbmc_h5ad_source_check/README.md) with **louvain**, **raw.X** and **MS4A1**. Choose **B cells** to see 294 of 342 cells above zero.

</details>

## Save an offline report

| In Streamlit | What the HTML report contains |
| --- | --- |
| **Marker finder** → **Use example data** → **Find marker genes** → **Download marker report** | The highest-ranked candidate per cluster with passing rows, adjusted p-values, detection bars, settings, provenance and the SHA-256 digest of the full results CSV |
| **Data quality** → adjust the sliders → **Download quality report** | Active limits, counts by rule, flagged shares for each cluster and the bundled quality CSV checksum |

Open either download in a browser and choose **Print → Save as PDF**.
The marker report includes the original input filename and run metadata.
The quality report summarizes the bundled PBMC3k sample independently of uploaded analyses.

<details>
<summary>Preview the quality report</summary>

![Offline quality report showing the three thresholds, 253 flagged cells and all eight cluster summaries](docs/images/quality-report.png)

</details>

## Preview data quality

Choose **Data quality** in the [live app](https://cellcopilot-marker-finder.streamlit.app/).
Adjust minimum detected genes, minimum total counts and maximum mitochondrial
share. The scatter plot highlights flagged cells in orange. The bar chart
shows how the same thresholds affect each cluster.

[![PBMC3k quality dashboard showing 253 flagged cells and the flagged share within each cluster](docs/images/data-quality.png)](docs/images/data-quality.png)

The example limits of 500 genes, 1,000 counts and 4% mitochondrial share flag
253 of 2,638 cells (9.6%). A cell at a limit passes that rule. A cell that
crosses multiple limits contributes once to the total and once per applicable
rule in the breakdown. These illustrative settings apply only to the preview.

Download **cell flags** or the **cluster review** to save the active limits
alongside the results. The dashboard uses the bundled PBMC3k observation
fields `n_genes`, `n_counts`, `percent_mito` (a fraction) and `louvain`.
The extraction script below rebuilds both sample CSVs from the pinned H5AD.

## Compare expression across clusters

In **UMAP explorer**, scroll to **Expression across clusters**. Select genes
in **Genes to compare** or leave it empty for all 12. Use **Clusters** above
the map to filter both views. Dot color shows mean expression including zeros.
Dot area shows the fraction of cells above zero. Switch **Heatmap color** to
**Detection rate** to compare that fraction directly, including zero values.

[![Expression dot plot and detection heatmap for all eight PBMC3k clusters](docs/images/expression-panel.png)](docs/images/expression-panel.png)

Try **MS4A1** in **B cells**. The source matrix records positive values in
294 of 342 cells (86.0%). Hover for counts and means, then download the
selected rows as CSV or both plots together as a vector PDF.

## Two more demos you can try without uploading data

| [Find marker genes](https://cellcopilot-marker-finder.streamlit.app/) | [Compare exported runs](https://cellcopilot-compare-runs.streamlit.app/) |
| --- | --- |
| [![Cluster 0 marker chart with CD3D and CD3E bars](docs/images/markers.png)](docs/images/markers.png) | [![Muraro beta cluster agreement curve with seven shared genes at rank ten](docs/images/agreement.png)](docs/images/agreement.png) |
| In **Marker finder**, check **Use example data** and click **Find marker genes**. Scroll to **Marker visualization** and choose cluster **0**. | In the comparison demo, click **Try sample comparison** and choose **beta** under **Shared cluster**. Set **Inspect rank cutoff** to **10**. |
| Look for **CD3D** and **CD3E**. The bars show log2 fold change against all other cells. Download the results as CSV or save the analysis bundle. | The two lists share **7 of their top 10 genes**. Check **Show genes at this cutoff** to see their ranks in each run. |

## Run locally

For a fresh copy, use Python 3.10–3.12 in a virtual environment. You can also [download the v5.0.0 ZIP](https://github.com/jec063/MarkerGeneFinderMini/archive/refs/tags/v5.0.0.zip), extract it and start at the install step in the folder containing `app.py`.

```bash
git clone https://github.com/jec063/MarkerGeneFinderMini.git
cd MarkerGeneFinderMini
python -m pip install -r requirements.txt
python -m marker_gene_finder --version
python -m streamlit run app.py
```

Open the local URL printed by Streamlit. For v5.0.0, look for **Version 5.0.0** and the **Marker finder**, **UMAP explorer**, **Data quality** and **Projects** options.

<details>
<summary>Seeing an older version or missing the workspace selector?</summary>

Streamlit runs the local copy of `app.py`. Stop the server with Ctrl+C and check `git status` in your project folder. If you have local changes, save them before switching branches or use the fresh ZIP above. To update a clean Git checkout, run

```bash
git switch main
git pull --ff-only origin main
python -m pip install -r requirements.txt
python -m marker_gene_finder --version
python -m streamlit run app.py
```

</details>

### Try the same example from the command line

```bash
python -m marker_gene_finder analyze data/example_expression.csv markers.csv
```

Expect eight rows across four clusters in `markers.csv`. Compare the first two rows with the cluster 0 chart above.

## Reference

[Input formats](#input) · [Analysis engines](#analysis-engines) · [Method](#method) · [Installation](#installation) · [Python API](#public-api-and-cli) · [CLI workflows](#command-line-workflows) · [Web interface](#web-interface) · [Analysis bundles](#download-an-analysis-bundle) · [Tests](#test)

Current application version: **5.0.0**. The version is shown in the web
interface, available from the CLI with `--version`, and recorded in new
analysis-settings exports and reproducibility bundles.

### UMAP data and downloads

Choose **UMAP explorer** in the live app to explore 2,638 human blood cells
across eight clusters. Select a gene, switch to **Expression**, and filter
clusters to update the map, detection fraction, histogram and 12-gene heatmap.
Download the full selected map as a vector PDF or the cluster means as CSV.

Clear the explorer upload to restore PBMC3k. The explorer reads the first two
saved UMAP dimensions and does not calculate an embedding. It accepts 1–20,000
cells, up to 20 complete cluster labels and 1–12 genes with finite, nonnegative
values. Gene names must be unique in the selected matrix. The plot reserves
`Cluster`, `UMAP1` and `UMAP2`. Large layers can require additional memory.
Marker finder uploads and the sample quality dashboard remain separate.

The [CELLxGENE PBMC3k source](experiments/pbmc_h5ad_source_check/README.md)
supplies the existing UMAP coordinates, Louvain labels and values from
`raw.X`. Detection counts values above zero and means include zeros.
Rebuild the panel with `python scripts/extract_pbmc_umap.py /path/to/pbmc3k.h5ad`.
The script checks the source SHA-256 before writing the CSV.

### Experimental comparison demo

[Compare exported marker runs](https://cellcopilot-compare-runs.streamlit.app/) using the Muraro sample, three PBMC3k scenarios, or two uploaded bundles. Compare PBMC ranks side by side and filter genes by the number of exports they appear in. See how much each cluster’s shortlists overlap and look up a gene’s earlier and later ranks across shared clusters. Explore how agreement changes from the top gene to the full common ranking depth, inspect the genes behind each cutoff, and download the results. Check which clusters appear in each export and download a receipt and an offline Python verifier to check both ZIPs and the comparison JSON. [Launch and verification instructions](experiments/compare_marker_runs/DEPLOYMENT.md).

The program compares gene expression inside each cluster with all other cells and ranks genes using log2 fold change.

## Private local library

The public app keeps projects in the current session. For a **private, single-user installation**, you can also keep revisions in SQLite. From the repository folder, after installing the dependencies, start Streamlit with a directory outside the checkout.

**macOS or Linux**

```bash
CELLCOPILOT_LIBRARY="$HOME/CellCoPilotLibrary" python -m streamlit run app.py --server.address 127.0.0.1
```

**Windows PowerShell**

```powershell
$env:CELLCOPILOT_LIBRARY = Join-Path $HOME "CellCoPilotLibrary"
python -m streamlit run app.py --server.address 127.0.0.1
```

- In **Projects**, click **Save local revision**. Identical saves reuse the same revision. Editing a note or adding a snapshot and saving creates another revision.
- Start Studio with the same folder, open **Projects** → **Local library**, choose a revision and click **Restore revision**. Use a copy name if the project is already open.
- Changes stay in the session until you save again. You can still download JSON for a portable backup.

The folder contains an unencrypted `studio.sqlite3` database. It stores project archives with filenames, results and settings. Keep the original input files separately. Anyone who can access this Streamlit server can open the same library. Leave `CELLCOPILOT_LIBRARY` unset on shared or hosted servers.

## v5.0.0 stable release

Version 5.0 introduces Studio Home, sidebar navigation, light and dark themes and optional local project revisions.
Version 4.8 added a project timeline, searchable notes, offline comparison reports and a standalone verifier.
Version 4.7 added named projects, snapshot history, file fingerprints and downloadable project archives.
Version 4.6 added customizable dashboards with offline slides, printable reports and saved layouts.
Version 4.5 added paired UMAPs with synchronized filters, four palettes, PDF export and reusable JSON settings.
Version 4.4 added uploaded H5AD maps, expression source selection and linked exports.
Version 4.3 added printable HTML reports for marker analysis and PBMC quality review.
Version 4.2 added a PBMC3k quality dashboard and downloadable cell and cluster reports.
Version 4.1 added linked expression dot plots and heatmaps to the main Streamlit app.
The separate comparison demo supports cross-run rank inspection, PBMC
scenarios and offline receipt verification. The Python API, CLI,
statistical defaults and saved-file schemas remain compatible with v3.
Use the source archive for the Streamlit app and its bundled data.
The wheel provides the Python package and CLI.

## v3 release history

<details>
<summary>Earlier releases, migration guide and validation records</summary>

v3.0.2 warns before analysis when the selected H5AD expression matrix contains
negative values. Scaling or centering can produce negatives; `.raw` is a
selectable storage location whose contents depend on the input file. See the
[PBMC source-selection QA report](experiments/pbmc_h5ad_source_check/README.md).
Statistical defaults and source selections are unchanged.

v3.0.1 adds repeatable PBMC biological regression checks to CI, updates the
Python setup action, and generates verified SHA-256 checksums for release archives.
Analysis behavior and statistical defaults are unchanged.

Version 3.0.0 stabilized the supported API and subcommand CLI. Use `marker-gene-finder` or `python -m marker_gene_finder` and the
public `marker_gene_finder` Python API. Deprecated `src.*` imports, the `_core`
compatibility facade, and the historical flat CLI have been removed from the
source tree and distributions.

v3 improves malformed-configuration errors and prevents CLI reports from
overwriting their source files, configurations, or batch recovery files.

The [migration guide](docs/migration.md) maps every former public import and
flat option to its supported replacement. The [v3 public contract](docs/public-api-v3.md)
retains the API, configuration defaults, result columns, and engine contracts
frozen in v2.9. Statistical defaults and saved-artifact schemas are unchanged.

The [promotion validation record](docs/validation/v3/STATUS.md) records scientific
regression, real biological data, installation, compatibility, and performance
checks. The [release validation guide](docs/release-candidate.md) lists the required
checks. The last v2 release is
[MarkerGeneFinderMini v2.9.0](https://github.com/jec063/MarkerGeneFinderMini/releases/tag/v2.9.0).

CSV, JSON, configuration, ZIP, and batch outputs use atomic per-file replacement.
This protects destinations from partial writes but is not a batch transaction
or a power-loss guarantee. Native and Scanpy progress callbacks preserve cluster
order and caller-thread execution. The [v2.8 validation record](benchmarks/README.md)
retains the independent engine fixtures and numerical tolerances.

</details>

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

## Installation

```bash
git clone https://github.com/jec063/MarkerGeneFinderMini.git
cd MarkerGeneFinderMini

python3 -m venv .venv
source .venv/bin/activate

python -m pip install -r requirements.txt
```

To install the analysis library and command-line entry point directly from the
repository, use:

```bash
python -m pip install .
marker-gene-finder --version
```

Install the optional Streamlit interface with `python -m pip install '.[web]'`
or the test dependencies with `python -m pip install '.[test]'`.

## Public API and CLI

The application provides a stable `marker_gene_finder` Python package, a validated
`AnalysisConfig`, a typed `MarkerResult`, documented public exceptions, and an
explicit subcommand CLI. The established analysis engines remain available
behind this interface, so the release changes orchestration without changing
the marker calculations.

Version 2.1 moves the analysis, inspection, batch, and benchmark services into
the `marker_gene_finder` package. The historical `src.marker_finder` module was retained during v2 and is now
removed; use the public replacements in the migration guide.

Version 2.2 moves profiles, presets, expression summaries, settings import,
and report bundles into the public package. New exports use analysis-settings
schema 2, while schema-1 JSON and ZIP bundles are migrated automatically on
import. The Streamlit application now imports only public
`marker_gene_finder` services.

Version 2.3 adds a formal `AnalysisEngine` protocol, normalized `EngineOutput`,
and a validated `EngineRegistry`. The public API dispatches Native, Scanpy, and
automatic file analysis through this interface, and callers can inject a
registry for controlled integrations and tests. Legacy `src.*` imports were deprecated in v2 and have been removed in v3.

Version 2.3.1 completes the custom-engine contract: portable configurations
may name registered third-party engines, unknown engines remain configuration
errors, and public API calls validate custom `EngineOutput` objects before
building a result. Engine identifiers use lowercase letters, digits,
underscores, and hyphens.

Version 2.4 adds opt-in engine plugin discovery through Python entry points.
Plugins register under the `marker_gene_finder.engines` group and must expose
an engine whose name matches its entry-point name. Library callers use
`load_engine_plugins()`; the `analyze` command enables discovery with
`--load-engine-plugins`. Discovery returns an independent registry and never
mutates the built-in global registry.

Plugin packages declare their engine class or zero-argument factory in
`pyproject.toml`:

```toml
[project.entry-points."marker_gene_finder.engines"]
my-engine = "my_package.engine:MyEngine"
```

The object must implement `AnalysisEngine` and report `name = "my-engine"`.
Use it with an analysis configuration whose `engine` is `my-engine`, then run
`marker-gene-finder analyze input.csv output.csv --config config.json
--load-engine-plugins`.

Version 2.5 adds plugin diagnostics and contract validation. Run
`marker-gene-finder list-engines` to list built-ins, or add `--load-plugins`
to inspect installed entry points without stopping at the first broken plugin.
The command prints JSON by default and accepts `--output engines.json` for
automation. Plugin authors can use the public `validate_engine()` helper to
check the engine protocol and its advertised name.

```python
import pandas as pd

from marker_gene_finder import AnalysisConfig, analyze

expression = pd.read_csv("expression.csv")
result = analyze(expression, AnalysisConfig(top_n=10, min_log2fc=1.0))
result.to_csv("markers.csv")
print(result.metadata)
```

Run a file analysis with the installed command:

```bash
marker-gene-finder analyze expression.csv markers.csv \
  --config analysis-config.json
```

The versioned configuration schema is shared by the API and every analysis
subcommand. Unknown fields and unsupported schema versions are rejected rather
than silently ignored. A minimal configuration is:

```json
{
  "schema_name": "marker-gene-finder.analysis-config",
  "schema_version": 2,
  "engine": "native",
  "cluster_column": "cluster",
  "cell_column": "cell",
  "top_n": 10
}
```

The supported commands are `analyze`, `inspect`, `plan`, `batch`, `batch-plan`,
`verify`, `benchmark`, and `compare-benchmarks`. For example:

```bash
marker-gene-finder inspect expression.h5ad --output inspection.json \
  --config analysis-config.json
marker-gene-finder plan expression.h5ad --output plan.json \
  --config analysis-config.json
marker-gene-finder batch inputs outputs --config analysis-config.json --resume
```

### Migrating from v1

The installed command now requires a subcommand and moves analysis settings
into a reusable JSON configuration. For example, replace
`marker-gene-finder --input expression.csv --output markers.csv --top-n 10`
with the `analyze` command above and set `top_n` to `10` in the configuration.
The original flat parser and `python src/marker_finder.py` are removed in v3.
Use the supported subcommands and public package.

Analysis profiles and bundle settings now use a named envelope:

```json
{
  "schema_name": "marker-gene-finder-analysis-settings",
  "schema_version": 2,
  "app_version": "2.4.0",
  "settings": {"top_n": 10, "min_pct": 0.25}
}
```

Imports still accept the flat schema-1 document and migrate it in memory.
Unsupported future schemas and malformed schema-2 envelopes are rejected.

## Command-line workflows

All workflows use the installed subcommand CLI. Analysis settings belong in
`analysis-config.json`; see the [migration guide](docs/migration.md) for the
complete legacy-to-public mapping.

Inspect a dataset without creating marker results:

```bash
cat > analysis-config.json <<'JSON'
{
  "cluster_column": "leiden"
}
JSON
marker-gene-finder inspect expression.h5ad --output inspection.json --config analysis-config.json
```

The inspection respects the `layer`, `use_raw`, and
`max_dense_memory_mb` configuration fields. The report records `storage`,
`native_within_limit`, `recommended_engine`, and `recommendation_reasons` so
automation can select an engine before analysis. It cannot be combined with an
analysis output, batch input, or runtime diagnostics.

Create a reviewable execution plan without running marker analysis:

```bash
cat > analysis-config.json <<'JSON'
{
  "cluster_column": "leiden",
  "engine": "auto"
}
JSON
marker-gene-finder plan expression.h5ad --output analysis-plan.json --config analysis-config.json
```

After reviewing the plan, set `engine` to `"auto"` in the configuration to use its resource-based
engine resolution. Runtime diagnostics record both the requested and resolved
engine. For batch input, auto resolution is performed independently per file.

Use the `batch` input and output directory arguments to apply one configuration to every CSV
or H5AD file directly inside a directory:

```bash
cat > analysis-config.json <<'JSON'
{
  "min_log2fc": 1.0,
  "max_p_adj": 0.05
}
JSON
marker-gene-finder batch batch_inputs batch_outputs --config analysis-config.json
```

Each input receives its own `<input-name>.markers.csv` output. The output
directory also contains `batch_manifest.json`, which records the application
version, output path, marker-row count, and success or error for every input.
Inputs are processed in filename order. A failed input is recorded without
preventing later files from running, and the command exits with a nonzero
status after the batch finishes if any input failed. Batch mode intentionally
uses the same analysis options as single-file mode.

Successful batch records also include cells, genes, clusters, marker rows, and
load, analysis, output, and total durations. The manifest records the overall
batch duration. For a single input, pass `--metadata diagnostics.json`
to write the same runtime and dataset metadata to a standalone JSON file:

```bash
cat > analysis-config.json <<'JSON'
{
  "cluster_column": "leiden",
  "gene_chunk_size": 500,
  "workers": 2
}
JSON
marker-gene-finder analyze expression.h5ad markers.csv --metadata diagnostics.json --config analysis-config.json
```

The subcommand CLI emits a final summary without per-cluster progress messages.

Durations use a monotonic high-resolution clock and are intended for runtime
comparison and troubleshooting, not as stable performance assertions. Native
diagnostics also record the resolved gene chunk size.

Batch output is written atomically. Use `--resume` to skip unchanged completed
inputs, `--retry-failed` to retry failures while retaining unchanged successes,
or `--fail-fast` to stop after the first error. The versioned manifest records
input size and modification-time fingerprints, a settings fingerprint, and
`complete`, `skipped`, `failed`, or `pending` status for every input. Changing
an input, analysis setting, or missing output invalidates the saved success and
causes that input to run again.

Benchmark a complete single-input analysis without retaining marker output:

```bash
cat > analysis-config.json <<'JSON'
{
  "engine": "auto"
}
JSON
marker-gene-finder benchmark expression.h5ad --output benchmark.json --repeats 3 --config analysis-config.json
```

The versioned benchmark report records the platform, Python and application
versions, per-repeat runtime diagnostics, and minimum, median, and maximum
total durations. Benchmarks are intended for comparing configurations on the
same machine; shared-runner timings should not be treated as strict performance
guarantees.
They also record the configured worker count.

Compare a candidate benchmark with a baseline and fail when its median runtime
regresses by more than an allowed percentage:

```bash
marker-gene-finder compare-benchmarks baseline.json candidate.json --output comparison.json --max-regression-percent 10.0
```

The comparison records the median ratio and percentage change. It also warns
when the platform, Python version, or input differs, since those differences
can make timings unsuitable for direct comparison. A detected regression is
written to JSON before the command exits with a nonzero status.

Batch manifests now record SHA-256 digests for every input and successful
marker output. Verify that a completed batch still matches those recorded
artifacts without rerunning the analysis:

```bash
marker-gene-finder verify batch_outputs/batch_manifest.json --output batch-verification.json
```

Verification reports missing or modified inputs and outputs and exits nonzero
after writing its JSON report when any completed record is invalid. Resume mode
also reruns an input when its prior marker output no longer matches its digest.

Select a batch subset with repeatable filename globs. Include patterns are
combined with OR logic, then matching exclude patterns are removed:

```bash
marker-gene-finder batch batch_inputs batch_outputs --include-pattern 'sample-*.csv' --include-pattern '*.h5ad' --exclude-pattern '*-draft.csv'
```

Preview the exact selected files and whether resume mode would run or skip each
one without executing marker analysis or changing the batch manifest:

```bash
marker-gene-finder batch-plan batch_inputs batch_outputs --output batch-plan.json --resume --include-pattern 'sample-*.csv'
```

The versioned plan records input fingerprints, the settings fingerprint, run or
skip actions, and explicit reasons such as `new_input`, `input_changed`,
`settings_changed`, `output_missing`, `output_changed`, or `unchanged_success`.

## Web interface

Launch the Streamlit interface:

```bash
python -m streamlit run app.py
```

To capture a local screenshot, install Playwright and its Chromium browser,
start Streamlit, and run the screenshot helper from a second terminal:

```bash
python -m pip install playwright
python -m playwright install chromium
python screenshot_app.py --output marker-gene-finder.png
```

Use `--url` when Streamlit is running somewhere other than
`http://localhost:8501`.

For H5AD uploads, select either **Native** or **Scanpy** from the analysis-engine control. CSV uploads use the native engine.

## Try example data

Select **Use example data** in the Streamlit app to load the bundled
example CSV without uploading a file. Click **Find marker genes** to
explore the results table, marker chart, dot plot, and heatmap.

The example uses the Native engine. Uncheck **Use example data** to
return to uploaded-file analysis. Switching between example data and
uploaded data clears previous marker results.

## Analysis progress

Before running analysis, expand **Cluster sizes** to review each cluster's
cell count and percentage of the dataset. The app warns when a cluster has
fewer than 10 cells because marker statistics may be unstable. Use **Download
cluster summary as CSV** to save this table before or after analysis.

When marker analysis starts, the Streamlit app displays the selected
engine and the number of cells, genes, and clusters being analyzed.
The status panel remains active while marker testing is running.

After completion, it reports the elapsed time and the number of marker
rows retained after filtering. If analysis fails validation, the panel
changes to an error state and displays the error message.

## Marker visualization

After finding markers in Streamlit, use **Cluster to visualize**
to display a horizontal bar chart for one cluster.
The chart shows up to 20 markers with the highest log2 fold changes
from the filtered results and identifies the analysis engine used.

Bar length represents log2 fold change, not statistical significance.
Switching the displayed cluster does not rerun the analysis.
The full results table and CSV download remain available.

## Expression dot plot

After finding markers, select up to 20 genes from the results using
**Genes to compare**. The dot plot compares them across all clusters.

- Dot area represents the fraction of cells with expression greater than zero.
- Color represents mean expression across all cells in the cluster, including zeros.
- No dot is drawn when the fraction expressing is zero.
- Hover over a dot to inspect its expression summary.

The plot supports CSV input and H5AD X, named layers, and raw expression
with both Native and Scanpy analysis. It uses the selected expression
matrix without additional normalization, log transformation, or scaling.
Changing the gene selection does not rerun marker analysis.

## Expression heatmap

The heatmap shares the **Genes to compare** selection with the dot plot
and displays mean expression for each selected gene across all clusters.

- Color represents mean expression across all cells in each cluster, including zeros.
- Hover over a tile to inspect the gene, cluster, mean expression, and fraction expressing.
- Values use the selected matrix's existing scale without additional normalization,
  log transformation, or gene-wise scaling.

The heatmap supports CSV input and H5AD X, named layers, and raw expression
with both Native and Scanpy analysis. Changing the gene selection updates
both expression plots without rerunning marker analysis.

## Download expression summaries

After finding markers, choose genes under **Genes to compare**, then click
**Download expression summary as CSV** below the heatmap.

The CSV contains one row per selected gene and observed cluster:

- `cluster`: cluster label.
- `gene`: selected gene name.
- `mean_expression`: mean across all cells in the cluster, including zeros.
- `fraction_expressing`: fraction of cells with expression greater than zero, from 0 to 1.

The export uses the same expression summary as the dot plot and heatmap,
on the selected matrix's existing scale. Changing the gene selection
updates the export. The download is hidden when no genes are selected.

## Download analysis settings

After a successful analysis, click **Download analysis settings as JSON**
to save the settings associated with the results.

The export records the input filename, example-data status, analysis
engine, expression source, layer or raw selection, cluster and cell-ID
settings, filtering thresholds, dataset dimensions, and marker-row count.
The pseudocount is recorded for Native analysis and is null for Scanpy.

Settings are captured when analysis succeeds, including runs where no
markers pass filtering. Changing an input or analysis setting clears
both the previous results and their settings download.

The JSON records analysis settings; it does not contain the expression
data. Use **Import analysis settings** in the Streamlit sidebar to restore
portable thresholds, ranking, exclusions, and preset selection from either the
standalone JSON file or a previously downloaded analysis-bundle ZIP.
Dataset-specific choices—including the input file, expression source, cluster
column, target clusters, and cell-ID column—are intentionally left unchanged
and must match the current dataset. Review the restored controls before running
the analysis.

## Saved analysis profiles

Use **Download current profile** to save the portable controls at any time after
loading a dataset; running marker analysis is not required. Give the profile a
descriptive name before downloading it. Profiles use the same validated JSON
schema as exported analysis settings and can be imported from a standalone JSON
file or an analysis-bundle ZIP.

Selecting a profile displays a before-and-after table of settings that would
change. The app warns when a profile was created by a newer application version,
and no values change until **Apply imported settings** is clicked. Use **Reset
profile to defaults** to restore every portable control to the stable defaults.
Dataset-specific selections are deliberately excluded from profiles.

## Download an analysis bundle

After a successful analysis, click **Download analysis bundle as ZIP** to save
the marker-results CSV, analysis-settings JSON, and a short README together.
The bundle includes `cluster_summary.csv` with cluster counts and percentages.
When genes are selected for the expression plots, it also contains the current
`expression_summary.csv`. The archive does not contain the uploaded expression
matrix.

## Run

```bash
cat > analysis-config.json <<'JSON'
{
  "top_n": 2
}
JSON
marker-gene-finder analyze data/example_expression.csv outputs/top_markers.csv --config analysis-config.json
```

For H5AD input, select the `AnnData.obs` column containing
cluster labels:

```bash
cat > analysis-config.json <<'JSON'
{
  "cluster_column": "leiden",
  "engine": "scanpy"
}
JSON
marker-gene-finder analyze path/to/expression.h5ad outputs/top_markers.csv --config analysis-config.json
```
The example should identify:

- Cluster 0: `CD3D`, `CD3E`
- Cluster 1: `MS4A1`, `CD79A`
- Cluster 2: `LST1`, `S100A8`
- Cluster 3: `PECAM1`, `VWF`

## H5AD expression layers

Both Native and Scanpy use `AnnData.X` by default. To analyze a named
matrix in `AnnData.layers`, set `layer` in the configuration:

```bash
cat > analysis-config.json <<'JSON'
{
  "cluster_column": "leiden",
  "engine": "scanpy",
  "layer": "lognormalized"
}
JSON
marker-gene-finder analyze expression.h5ad outputs/markers.csv --config analysis-config.json
```

Replace `lognormalized` with a layer name present in your file.
The same option works with `"engine": "native"`. CSV input does not support
layer selection, and missing layer names produce an error.

In Streamlit, use the **Expression matrix** dropdown after uploading an
H5AD file. Changing the selected expression matrix clears previous results.

Layer selection does not normalize or log-transform expression. For
Scanpy, select appropriately normalized, log-transformed data. Layer
names alone do not establish how the data were processed.


## AnnData.raw expression

Both engines support expression stored in `AnnData.raw`:

```bash
cat > analysis-config.json <<'JSON'
{
  "cluster_column": "leiden",
  "engine": "scanpy",
  "use_raw": true
}
JSON
marker-gene-finder analyze expression.h5ad outputs/raw_markers.csv --config analysis-config.json
```

The same option works with `"engine": "native"`. Raw selection uses
`AnnData.raw.X` and its own gene names, which may differ from X.
Cell identifiers and cluster labels use the current observations.
The input file is not modified.

`use_raw` and `layer` are mutually exclusive. Raw selection
requires H5AD input and reports an error if raw expression is missing.
Omitting both options continues to use `AnnData.X`.

In Streamlit, choose **AnnData.raw** from **Expression matrix**.
This option appears only when raw expression is available.
Changing the selection clears previous results. For Scanpy,
the displayed gene count reflects the selected matrix.

Raw selection does not normalize or log-transform expression.
The name `raw` does not establish how the data were processed.
For Scanpy, use appropriately normalized, log-transformed expression.

## Test

```bash
python -m pytest -q
```

The suite checks the actual source tree with legacy modules physically absent.
CI also checks wheel and source archives, installs the wheel on each supported
Python version, and tests it outside the checkout, including Streamlit and the
executable migration examples.

## Version 2.6 engine workflows

Plugins can now be used with `analyze`, `plan`, `batch-plan`, `batch`, and
`benchmark`: pass `--load-engine-plugins` and a `--config` file naming the
engine. Python callers can pass `registry=...` to `analyze`, `analyze_file`,
`build_analysis_plan`, `build_batch_plan`, `run_batch`, and `benchmark_analysis`.
Registries remain local to the call; discovery never modifies built-in defaults.

Engines may declare an optional `capabilities = EngineCapabilities(...)`:

| Capability | Default | Meaning |
| --- | --- | --- |
| `input_formats` | `("csv", "h5ad", "dataframe")` | Accepted input kinds |
| `supports_layers` | `True` | Named H5AD layers |
| `supports_raw` | `True` | H5AD raw expression |
| `supports_workers` | `True` | Worker counts greater than one |

Import `EngineCapabilities` from `marker_gene_finder`. Scanpy declares H5AD-only
input and one worker. Unsupported declared combinations are rejected before
engine execution. Plans report capability conflicts through `can_execute` and
`warnings`; a CLI batch plan exits unsuccessfully if any input cannot execute.
Resource recommendations still describe Native versus Scanpy, not plugin
performance. Plugins without declarations retain the permissive v2 contract;
they must validate any additional engine-specific restrictions themselves.

Plugin marker tables must have unique columns including non-null `cluster` and
`gene`. Additional statistical columns remain optional for v2 compatibility,
but known numeric columns must be finite, probabilities and expression fractions
must be in [0, 1], and counts/ranks must be valid integers. Diagnostics must be
JSON-compatible with finite numbers. Batch execution validates results before
promoting temporary output to a successful artifact, and benchmarks measure
elapsed time independently of plugin diagnostics. Built-in statistical defaults
are unchanged.

## Version 2.7 reproducibility exports

Python API results now capture versioned provenance in `result.metadata["provenance"]`:
requested and resolved engines, engine version, effective configuration, expression
source/layer, Python and scientific dependency versions, and an optional input
SHA-256. Native reports the application version; Scanpy reports its installed
version. Plugins may expose a string `version` attribute; unknown versions are
recorded as null. Effective settings mark unused Scanpy controls as null.

```bash
marker-gene-finder analyze data/example_expression.csv markers.csv \
  --bundle analysis.zip --metadata metadata.json --hash-input
```

```python
from marker_gene_finder import AnalysisConfig, analyze_file
result = analyze_file("expression.h5ad", "markers.csv",
                      AnalysisConfig(engine="auto"), hash_input_file=True)
result.to_bundle("analysis.zip")
```

Hashing is opt-in to avoid an additional full read of large inputs. It records
file bytes at analysis start; callers must keep the input unchanged during a run.
In-memory and web analyses do not hash inputs. Captured metadata describes the
execution environment; matching versions does not guarantee bitwise-identical
results across platforms.

API, CLI, and web bundles share `marker_gene_results.csv`, `analysis_settings.json`,
`analysis_config.json`, and `provenance.json`. The config file preserves requested
settings and can be passed back to `--config`; provenance records effective
settings and actual engine selection. Web bundles retain their optional cluster
and expression summaries. Existing settings schemas, older bundles, and batch
manifests remain supported. Legacy calls to `build_analysis_bundle` without
provenance or configuration retain their existing archive layout.
