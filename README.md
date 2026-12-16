# CellCoPilot Studio · Marker Gene Finder Mini

**Find candidate marker genes for each cluster in single-cell gene expression data.**
Upload a CSV or H5AD file with cluster labels. Studio compares each cluster with all other cells and ranks genes by how much higher their expression is in that cluster. You can inspect the rankings in plots, export the table or compare saved runs.

Run the analysis in the Streamlit app, in Python or from the command line. Start with clusters you have already defined. Studio does not assign cell types automatically.

**[Open Studio](https://cellcopilot-marker-finder.streamlit.app/)** · [Try the example](#quickstart) · [Use your data](#analyze-your-own-data) · [Run locally](#run-locally) · [Python and CLI](#python-and-command-line) · [Architecture](#architecture) · [Documentation](#documentation)

## Quickstart

Try a complete analysis in the browser without uploading a file.

1. Open [Studio](https://cellcopilot-marker-finder.streamlit.app/) and select **Load example data** on Home.
2. In **Marker finder**, leave the defaults in place and select **Find marker genes**.
3. In the results, select cluster **0** under **Cluster to visualize**. Compare the two bars for CD3E and CD3D.
4. Select **Download results as CSV** for the full table, or **Save snapshot** to compare this run with another.

The [example CSV](data/example_expression.csv) has 12 cells, eight genes and four clusters. Expect eight result rows.

| Cluster | First by log2 fold change | Second by log2 fold change |
| --- | --- | --- |
| 0 | CD3E | CD3D |
| 1 | CD79A | MS4A1 |
| 2 | LST1 | S100A8 |
| 3 | PECAM1 | VWF |

![Studio shows the log2 fold change for CD3E and CD3D in cluster 0](docs/images/markers.png)

Longer bars indicate higher log2 fold change. The dot plot below the chart shows how often each gene appears in each cluster.

## Studio workspaces

Choose a workspace in the sidebar. On a phone, tap the top-left chevron to open it.

| Workspace | Start with | What you can do |
| --- | --- | --- |
| [Marker finder](#analyze-your-own-data) | Clustered CSV, H5AD or example CSV | Rank genes, inspect expression and export a report |
| [UMAP explorer](#explore-expression-on-a-map) | PBMC3k sample or H5AD with saved coordinates | Compare two genes on the same cells and build a dashboard |
| [Projects](#save-and-compare-runs) | Saved snapshots or a project JSON file | Review changes in settings, add notes and compare runs |
| [Data quality](#data-quality-example) | Bundled PBMC3k sample only | Explore how quality thresholds affect the composition of the sample |

Save a snapshot before you change inputs or switch workspaces. Leaving Marker finder clears unsaved results and file selections.

## Analyze your own data

For sensitive files, [run Studio locally](#run-locally). Open **Marker finder**, clear **Use example data** if selected, and upload a file.

### Prepare the input

| Format | Expression values | Cluster labels | Cell identifiers |
| --- | --- | --- | --- |
| CSV | One row per cell and one numeric column per gene | A column such as `cluster` | Optional column such as `cell` |
| H5AD | `X`, a named layer or `raw.X` | A column in `obs` | `obs_names` |

The first three rows of the example CSV show the layout. The complete file also includes cells from clusters 1, 2 and 3.

```csv
cell,cluster,CD3D,CD3E,MS4A1,CD79A,LST1,S100A8,PECAM1,VWF
cell1,0,5.0,4.8,0.0,0.0,0.2,0.1,0.0,0.0
cell2,0,4.7,5.0,0.1,0.0,0.1,0.2,0.0,0.0
cell3,0,5.2,4.9,0.0,0.1,0.0,0.1,0.0,0.0
```

Keep unrelated metadata out of the CSV expression columns. Include at least two clusters so each target has a reference group.

### Configure the run

1. Set **Cluster column** to the labels you want to compare. For CSV, identify the **Cell-ID column** if present.
2. For H5AD, select the analysis engine and expression matrix. Check how the matrix was processed before choosing it.
3. Review the cluster counts. Use **Clusters to analyze** to limit the output. Each selected cluster still uses all other cells as its reference.
4. Set **Markers per cluster** and **Rank markers by**. Start with log2 fold change to see genes with the largest relative differences.
5. Select **Find marker genes**. Inspect the table, then choose up to 20 result genes under **Genes to compare**.

| Engine | Best fit | How it handles the data |
| --- | --- | --- |
| Native, the default | CSV and H5AD | Converts H5AD expression to a dense table. The default conversion limit is 2,048 MiB. |
| Scanpy | Larger sparse H5AD files | Preserves sparse storage and uses Scanpy's Wilcoxon ranking. It expects normalized, log-transformed expression. |

Selecting a matrix does not normalize or transform it. The two engines estimate fold change differently, so record the engine and matrix when comparing runs.

## Read the results

Each row describes one gene in one target cluster. Ranks restart at 1 for each cluster.

| Column | Meaning |
| --- | --- |
| `cluster_mean`, `other_mean` | Mean expression in the target and reference groups, including zeros |
| `mean_difference` | Target mean minus reference mean |
| `log2FC` | Relative expression difference on a log2 scale |
| `pct_in`, `pct_out` | Fractions of cells with positive expression, stored on a scale of 0 to 1 |
| `cells_expressing_in`, `cells_expressing_out` | Counts behind those fractions |
| `p_value`, `p_adj` | Raw and multiple-testing-adjusted p-values |

In the quickstart, CD3E has positive expression in all three cells in cluster 0 and two of the nine other cells.
Its mean expression is 4.90 inside the cluster and about 0.022 outside. The Native engine reports a log2 fold change of about 5.35.
In cluster 1, CD79A and MS4A1 have equal fold changes. Studio breaks the tie alphabetically.

### Ranking and filters

By default, the Native engine adds a pseudocount of 0.1 to each mean and computes

```text
log2FC = log2((cluster_mean + 0.1) / (other_mean + 0.1))
```

It uses a one-sided Mann-Whitney U test for higher expression in the target cluster.
Benjamini-Hochberg correction adjusts the p-values across tested genes within each cluster.

**Markers per cluster** sets an upper limit. Filters can leave fewer results, as in the bundled example.
You can set minimum detection and mean expression in the target, cap expression outside it, or exclude genes by name or prefix.
To sort by the smallest adjusted p-values first, choose **Adjusted p-value** under **Rank markers by**.

The default adjusted p-value limit is 1. A high rank alone does not establish statistical significance or cell identity.
Cells from the same donor can share sources of variation. Use independent samples to assess whether a finding generalizes.

### Dot plots and heatmaps

In Marker finder, dot area shows the percentage of cells with positive expression. Dot color shows the mean across all cells in the cluster.
A missing dot means no cells in that group have a positive value. The heatmap shows mean expression on the selected matrix's scale.

The UMAP explorer also lets you switch the heatmap to detection rate. This PBMC3k example shows both views for eight clusters.

![Dot plot of mean expression and detection heatmap for the eight PBMC3k clusters](docs/images/expression-panel.png)

## Explore expression on a map

Open **UMAP explorer** to see the bundled PBMC3k sample. The map uses saved two-dimensional coordinates, so the positions stay fixed as you change genes.

1. Turn on **Compare two genes**, choose **MS4A1** and **CD3D**, and select the **Plasma** palette.
2. Compare the maps on their shared color scale. The plots below show all 2,638 cells.
3. Filter **Clusters** to **B cells**. Of the 342 cells that remain, 294 have positive MS4A1 expression and 20 have positive CD3D expression.
4. Select **Download paired PDF** for both maps or **Build dashboard** to add plots and cell counts to an offline HTML presentation.

![Paired UMAP plots of MS4A1 and CD3D with the same cell coordinates and color scale](docs/images/paired-maps.png)

For your own H5AD, supply coordinates in `obsm["X_umap"]`, select a label in `obs` and choose the expression matrix.
The explorer reads the first two dimensions. It accepts up to 20,000 cells, 20 clusters and 12 selected genes with unique names and finite, nonnegative values.
These limits apply to the map workspace.

## Save and compare runs

Use a project to keep related marker results together and record why a setting changed.

1. Run the quickstart and select **Save snapshot**. Give the project a name.
2. Change **Markers per cluster** from 5 to 1. Run the example again and save a second snapshot in the same project.
3. Open **Projects** and select the two snapshots under **Before** and **After**. The row count drops from eight to four while the input fingerprint stays the same.
4. Choose **Edit snapshot notes** to record the change. Download the audit report to review the comparison offline.

**Download project JSON before closing the browser session.** To resume later, open **Projects**, choose **Open a project file** and select **Open project**.
You can search open projects by project name, snapshot name, filename or note.

### Choose a download

| Goal | File | What it contains |
| --- | --- | --- |
| Review the ranked table | Results CSV | One row per candidate gene and cluster |
| Share a summary | Marker report HTML | Leading candidates, detection, settings and input details |
| Reproduce one run | Analysis bundle ZIP | Results, settings, configuration and provenance |
| Reopen saved work | Project JSON | Snapshots, notes, results, settings and fingerprints |
| Explain a change between runs | Audit report HTML | Project timeline and a comparison of two snapshots |
| Present a set of plots | Dashboard HTML | Selected maps, summaries and layout |

Keep the original input separately. The project and analysis bundle omit the expression matrix.
Review filenames, labels, notes and results before sharing any export.

### Reuse settings on another dataset

Select **Download current profile** in Marker finder to save controls before running an analysis.
After a run you can also download the analysis settings as JSON.

Load the new dataset, then use **Import analysis settings** with a profile JSON, settings JSON or analysis ZIP.
Review the proposed changes to ranking, thresholds, exclusions and filter preset.
Save any results you need before selecting **Apply imported settings**. Applying settings clears the current results.

The expression source, cluster column, target clusters and cell ID column stay specific to the open dataset. Check them before running again.

### Compare exported marker lists

The separate [comparison demo](https://cellcopilot-compare-runs.streamlit.app/) compares genes and ranks in two exported shortlists.
Use **Try sample comparison** to explore the Muraro example or upload two analysis bundles.
Choose a shared cluster and vary the rank cutoff to see which genes appear in both lists.
A gene missing from a shortlist may have fallen below the cutoff.

## Data quality example

**Data quality** uses the bundled [CELLxGENE PBMC3k observation table](data/pbmc_quality.csv).
This workspace previews quality filters on a fixed sample. It leaves uploaded analyses and the original cells unchanged.

On Home, choose **Review quality**. The default screen flags cells with fewer than 500 detected genes, fewer than 1,000 counts or a mitochondrial fraction above 4%.
A cell at a limit passes that rule. The total counts each flagged cell once.

![Quality dashboard with 253 flagged cells and a breakdown by cluster](docs/images/data-quality.png)

Use **Download quality report** for the current screen. **Download sensitivity table** compares three mitochondrial limits while keeping the two minimums fixed.

| Mitochondrial limit | Flagged cells | Remaining cells |
| --- | ---: | ---: |
| 3% | 522 | 2,116 |
| 4% | 253 | 2,385 |
| 5% | 188 | 2,450 |

At 3%, the CD4 T cell count falls from 1,144 to 985. The group's share rises from 43.37% to 46.55% because the overall sample shrinks faster.
This example illustrates how the denominator affects a percentage. One processed sample with fixed labels cannot establish an optimal threshold.

[View the chart](docs/images/pbmc-sensitivity.png) · [Inspect all 24 rows](docs/pbmc-sensitivity.csv) · [Read the case study](docs/pbmc-case-study.md) · [Check the data source](experiments/pbmc_h5ad_source_check/README.md)

## Run locally

Use Python 3.10, 3.11 or 3.12. Clone the repository and create a virtual environment.

```bash
git clone https://github.com/jec063/MarkerGeneFinderMini.git
cd MarkerGeneFinderMini
python -m venv .venv
```

On macOS or Linux, activate the environment with `source .venv/bin/activate`.
In Windows PowerShell, use `.\.venv\Scripts\Activate.ps1`.

```bash
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Open the local address printed by Streamlit. Stop the server with Ctrl+C before running another command in the same terminal.
Run the remaining examples from the repository root with the virtual environment active.

## Python and command line

### Analyze a table in Python

```python
import pandas as pd
from marker_gene_finder import AnalysisConfig, analyze

cells = pd.read_csv("data/example_expression.csv")
result = analyze(cells, AnalysisConfig(top_n=2))
print(result.markers[["cluster", "rank", "gene"]])
result.to_csv("markers.csv")
```

The output matches the eight quickstart rows. Use `result.to_bundle("analysis.zip")` to include settings and provenance.
Save the configuration with `result.config.to_json("analysis-config.json")` to reuse it with the command-line option `--config analysis-config.json`.

### Analyze a file from the terminal

```bash
python -m marker_gene_finder analyze data/example_expression.csv results.csv --bundle results.zip --hash-input
```

This writes a CSV and an analysis bundle. The optional `--hash-input` flag records the SHA-256 fingerprint of the source file.
Use `inspect` and `plan` to check an input and review the proposed engine and memory requirements before analysis.

```bash
python -m marker_gene_finder inspect data/example_expression.csv --output inspection.json
python -m marker_gene_finder plan data/example_expression.csv --output plan.json
```

### Process a directory

Place CSV or H5AD files with the same analysis settings directly in `batch_inputs`.
Preview the work, run the batch and verify the completed files against the manifest.

```bash
python -m marker_gene_finder batch-plan batch_inputs batch_outputs --output batch-plan.json --resume
python -m marker_gene_finder batch batch_inputs batch_outputs --resume
python -m marker_gene_finder verify batch_outputs/batch_manifest.json --output verification.json
```

The manifest records the outcome for each input. With `--resume`, the batch skips unchanged successes and reruns work when inputs, settings or outputs change.
Use `benchmark` and `compare-benchmarks` to compare runtimes on the same machine and dataset.

### Verify a project archive

The standalone verifier uses the Python standard library. Replace the filename with your downloaded project.

```bash
python marker_gene_finder/verify_project.py cellcopilot-project.json
```

It checks the archive checksum, snapshot structure and CSV row counts.
Add `--input data/example_expression.csv` to check the original example file against every snapshot in a project made entirely from that file.
Checksums can detect changes to a file. They cannot establish authorship or validate a scientific conclusion.

## Private project storage

The hosted app keeps open projects in the current session. On a private machine, Studio can also keep revisions in SQLite.
Anyone with access to the server can open the same library. Keep the unencrypted database in a private directory and leave this option off on shared servers.

<details>
<summary>Start Studio with a local library</summary>

On macOS or Linux, run

```bash
CELLCOPILOT_LIBRARY="$HOME/CellCoPilotLibrary" python -m streamlit run app.py --server.address 127.0.0.1
```

In Windows PowerShell, run

```powershell
$env:CELLCOPILOT_LIBRARY = Join-Path $HOME "CellCoPilotLibrary"
python -m streamlit run app.py --server.address 127.0.0.1
```

In **Projects**, select **Save local revision**. Start Studio with the same folder and select **Restore revision** under **Local library** to reopen it.
Identical saves reuse the same revision.

</details>

The optional [private REST API](docs/project-api.md) lets scripts save, list and download verified project revisions.
Run it with Python or Docker on loopback. The service requires a bearer token for project access and provides interactive documentation at `/docs`.
The hosted Studio does not expose this API.

## Architecture

```mermaid
flowchart LR
    A[Studio marker finder] --> D[Analysis engines]
    B[Command line] --> C[Python API]
    C --> D
    D --> E[Marker results and metadata]
    E --> F[CSV and analysis bundle]
    E --> G[Studio snapshots]
    G --> H[Project JSON]
    G --> I[Optional local SQLite library]
```

### Where to find the code

| Path | What to inspect |
| --- | --- |
| [`app.py`](app.py) | Streamlit entry point and marker controls |
| [`marker_gene_finder/`](marker_gene_finder/) | [Python API](marker_gene_finder/api.py), [ranking and statistics](marker_gene_finder/statistics.py) and [quality comparisons](marker_gene_finder/_sensitivity.py) |
| [`data/`](data/) | Example expression matrix and PBMC3k observation tables |
| [`experiments/`](experiments/) | Comparisons of marker rankings across runs |
| [`benchmarks/`](benchmarks/) | Performance measurements and benchmark code |
| [`tests/`](tests/) | Expected results, boundary cases and regression tests |
| [`scripts/`](scripts/) | Case study reproduction and package checks |
| [`docs/`](docs/) | Methods, walkthroughs and case study results |

## Testing and validation

Run the main suite and the separate comparison tests with

```bash
python -m pytest -q
python -m pytest -q experiments/compare_marker_runs/test_compare.py experiments/compare_marker_runs/test_page.py
```

[GitHub Actions](https://github.com/jec063/MarkerGeneFinderMini/actions/workflows/tests.yml) runs tests on Python 3.10, 3.11 and 3.12.
It also builds the wheel and source distribution, checks the installed package outside the checkout and tests the project service in Docker.

To reproduce the quality comparison offline, run

```bash
python scripts/pbmc_sensitivity.py
python -m pytest -q tests/test_sensitivity.py
```

The script verifies the bundled input's SHA-256 digest and rewrites the chart and CSV in `docs/`.
The tests independently count retained cells across all eight clusters at each limit.
They also check equality at a threshold and the case where no cells remain.

## Documentation

| Task | Guide |
| --- | --- |
| Explore maps, compare runs or save a report | [Studio walkthrough](docs/studio.md) |
| Check input requirements and interpret rankings | [Methods](docs/methods.md) |
| Analyze a file or run a batch | [Python](docs/python-api.md) · [Command line](docs/cli.md) |
| Record settings and verify results | [Reproducibility](docs/reproducibility.md) · [Project verification](docs/studio.md#verify-a-downloaded-project-offline) |
| Store projects in SQLite or run the REST API with Python or Docker | [Private library](docs/studio.md#private-local-library) · [Project API](docs/project-api.md) |
| Extend the analysis package | [API reference](docs/api-reference.md) · [Engine plugins](docs/engine-plugins.md) |

Current application version: **5.1.0**. [Download the release](https://github.com/jec063/MarkerGeneFinderMini/releases/latest)

## License

The [MIT License](LICENSE) covers this project's original code and documentation.
Third-party datasets, including PBMC3k and Muraro, and dependencies retain their own terms.
