# Studio walkthrough

[Studio home](../README.md) · [Documentation index](../README.md#documentation)

Start on **Home**. Choose a workspace in the sidebar, or use **Load example data** for a guided first run. Save a snapshot before switching workspaces.

[Projects](#save-and-compare-projects) · [Maps](#explore-a-single-gene) · [Dashboards](#build-an-offline-dashboard) · [Quality](#preview-data-quality) · [Marker finder](#web-interface)

## Save and compare projects

[![Projects workspace showing two snapshots of the same file, changed settings and four fewer result rows](images/projects.png)](https://cellcopilot-marker-finder.streamlit.app/)

1. In **Marker finder**, select **Use example data** → **Find marker genes**. Under **Save a project snapshot**, name your project and click **Save snapshot**.
2. Change **Markers per cluster** from 5 to 1, run again and save a second snapshot in the same project.
3. Open **Projects**. The example goes from eight rows to four. The input fingerprint stays the same, and the table shows which recorded fields changed.
4. Choose **Download project JSON** before closing the session. Later, use **Projects** → **Open a project file** → **Open project**. Expand **Inspect and export a snapshot** for its original CSV and settings JSON.

**What travels with the file?** A project contains named snapshots, UTC times, result CSVs, source filenames, settings, versions and SHA-256 fingerprints. The original input file stays separate. Keep it to rerun the analysis. A matching archive checksum checks for accidental changes and cannot prove authorship. Open trusted files only and review the contents before sharing.

By default, projects live in the current Streamlit session. Keep up to five open, with up to 20 snapshots and 16 MiB per project. Use a different name to open a second copy. Comparisons use exact input and CSV bytes, so a formatting change can also change a fingerprint.

## Review a project timeline

[![Printable comparison of two v4.7 snapshots in v4.8 showing the row count falling from eight to four, a review note, file hashes and two changed fields](images/project-audit.png)](https://cellcopilot-marker-finder.streamlit.app/)

Open **Projects** and [save or load a project](#save-and-compare-projects). The chart shows result rows in save order. Hover over a bar for its timestamp, source filename and note.

- **Edit snapshot notes** → choose a snapshot → enter up to 500 characters → **Save note**. Download the updated project JSON to keep the change. Saving an empty note removes it.
- **Search open projects** checks project names, snapshot names, input filenames and notes. It searches the current session only.
- With two or more snapshots, pick **Before** and **After** → **Download audit report**. Open the HTML offline or print to PDF. The report includes the full project timeline and details for the selected pair. Review notes, labels and settings before sharing.

The preview shows snapshots originally saved in v4.7. Unannotated projects keep the v1 archive format. Projects with notes use v2 and require v4.8 or later. Removing all notes returns the project to v1.

### Verify a downloaded project offline

Use Python 3.10–3.12 and the [standalone verifier](../marker_gene_finder/verify_project.py) from the source archive. No package installation is needed. Run these examples from the repository root, replacing filenames and snapshot names as needed.

```bash
python marker_gene_finder/verify_project.py cellcopilot-project.json
python marker_gene_finder/verify_project.py cellcopilot-project.json --snapshot "Run 1" --input data/example_expression.csv
```

The first command checks the archive checksum, snapshot structure and CSV row counts. It prints JSON with CSV hashes and marks the input as unchecked. The second also hashes the source file and compares it with the selected snapshot. Omit `--snapshot` to require a match for every snapshot. A failed check exits with a nonzero status. Checksums cannot establish authorship or validate scientific conclusions.

## Explore a single gene

[![PBMC3k UMAP explorer showing eight colored cell clusters, the MS4A1 expression distribution and a 12-gene heatmap](images/umap.png)](https://cellcopilot-marker-finder.streamlit.app/)

**Try the view above.** Open the app and select **UMAP explorer** under **Workspace**. Keep **MS4A1** selected and switch **Color cells by** to **Expression**. Choose **B cells** under **Clusters** to narrow the view from 2,638 cells to 342. The histogram and heatmap update with your selection.

## Explore your own UMAP

1. Open **UMAP explorer** and upload a trusted H5AD with saved coordinates in `obsm["X_umap"]`. For sensitive files, [run locally](../README.md#run-locally).
2. Pick a cluster label from `obs`, then choose **X**, **raw.X** or a named layer. Search **Map genes** for names in that matrix.
3. Filter clusters to update the map, histogram, dot plot and heatmaps. Download the selected figures as PDF or the summaries as CSV.

<details>
<summary>See the uploaded PBMC3k file in Streamlit</summary>

![Streamlit showing the PBMC3k H5AD upload, louvain labels, raw.X and MS4A1 across 2,638 cells](images/umap-upload.png)

To reproduce this view, use the [original example file](../experiments/pbmc_h5ad_source_check/README.md) with **louvain**, **raw.X** and **MS4A1**. Choose **B cells** to see 294 of 342 cells above zero.

</details>

## Compare two genes on the same map

[![MS4A1 and CD3D across the same 2,638 cells with a shared Plasma color scale](images/paired-maps.png)](https://cellcopilot-marker-finder.streamlit.app/)

**Try it in 30 seconds.** Open **UMAP explorer** → **Compare two genes**.
Choose **MS4A1** and **CD3D**, then select **Plasma**. Filter to **B cells**.
Of the 342 cells shown, 294 have MS4A1 above zero and 20 have CD3D above zero.

- Both maps keep the same coordinates. The shared color scale runs from zero to the highest displayed value across both genes, with a fallback maximum of one for all-zero selections. Check the legend after filtering.
- **Download paired PDF** saves both maps. The dot plot, heatmap and CSV below follow the same cluster filter.
- **Save comparison settings** stores the two genes, palette, cluster selection and source labels in JSON. Open **Restore a saved comparison**, upload the JSON and click **Apply settings** to reuse it.
- For uploaded H5AD files, select at least two map genes first. Settings contain no cell measurements and do not verify file identity. Reopen the original dataset and expression source to reproduce a view.

## Build an offline dashboard

[![CellCoPilot dashboard with two UMAPs, detection percentages, mean expression and counts for eight clusters](images/dashboard.png)](https://cellcopilot-marker-finder.streamlit.app/)

1. In **UMAP explorer**, turn on **Compare two genes**. For the example above choose **MS4A1**, **CD3D** and **Plasma**.
2. Turn on **Build dashboard**. Add **Cell counts**, edit the title and choose one or two columns. To move a panel to the end, remove it and select it again.
3. Click **Present** in the preview or **Download dashboard HTML** to open it offline. Use **←** and **→** to change slides and **Esc** to return. Printing from either view includes all selected panels.

**Save dashboard settings** downloads a JSON file. Under **Compare two genes**, expand **Restore a saved comparison**, upload the JSON and click **Apply settings**. Reopen the same data first. The file stores the layout and comparison settings, including labels and title, without cell measurements. The HTML contains the displayed results, so review it before sharing.

## Compare expression across clusters

In **UMAP explorer**, scroll to **Expression across clusters**. Select genes
in **Genes to compare** or leave it empty for all 12. Use **Clusters** above
the map to filter both views. Dot color shows mean expression including zeros.
Dot area shows the fraction of cells above zero. Switch **Heatmap color** to
**Detection rate** to compare that fraction directly, including zero values.

[![Expression dot plot and detection heatmap for all eight PBMC3k clusters](images/expression-panel.png)](images/expression-panel.png)

Try **MS4A1** in **B cells**. The source matrix records positive values in
294 of 342 cells (86.0%). Hover for counts and means, then download the
selected rows as CSV or both plots together as a vector PDF.

## UMAP data and downloads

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

The [CELLxGENE PBMC3k source](../experiments/pbmc_h5ad_source_check/README.md)
supplies the existing UMAP coordinates, Louvain labels and values from
`raw.X`. Detection counts values above zero and means include zeros.
Rebuild the panel with `python scripts/extract_pbmc_umap.py /path/to/pbmc3k.h5ad`.
The script checks the source SHA-256 before writing the CSV.

## Preview data quality

Choose **Data quality** in the [live app](https://cellcopilot-marker-finder.streamlit.app/).
Adjust minimum detected genes, minimum total counts and maximum mitochondrial
share. The scatter plot highlights flagged cells in orange. The bar chart
shows how the same thresholds affect each cluster.

[![PBMC3k quality dashboard showing 253 flagged cells and the flagged share within each cluster](images/data-quality.png)](images/data-quality.png)

The example limits of 500 genes, 1,000 counts and 4% mitochondrial share flag
253 of 2,638 cells (9.6%). A cell at a limit passes that rule. A cell that
crosses multiple limits contributes once to the total and once per applicable
rule in the breakdown. These illustrative settings apply only to the preview.

Download **cell flags** or the **cluster review** to save the active limits
alongside the results. The dashboard uses the bundled PBMC3k observation
fields `n_genes`, `n_counts`, `percent_mito` (a fraction) and `louvain`.
The [UMAP extraction script](../scripts/extract_pbmc_umap.py) rebuilds both sample CSVs from the pinned H5AD.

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

![Offline quality report showing the three thresholds, 253 flagged cells and all eight cluster summaries](images/quality-report.png)

</details>

## Two more demos you can try without uploading data

| [Find marker genes](https://cellcopilot-marker-finder.streamlit.app/) | [Compare exported runs](https://cellcopilot-compare-runs.streamlit.app/) |
| --- | --- |
| [![Cluster 0 marker chart with CD3D and CD3E bars](images/markers.png)](images/markers.png) | [![Muraro beta cluster agreement curve with seven shared genes at rank ten](images/agreement.png)](images/agreement.png) |
| In **Marker finder**, check **Use example data** and click **Find marker genes**. Scroll to **Marker visualization** and choose cluster **0**. | In the comparison demo, click **Try sample comparison** and choose **beta** under **Shared cluster**. Set **Inspect rank cutoff** to **10**. |
| Look for **CD3D** and **CD3E**. The bars show log2 fold change against all other cells. Download the results as CSV or save the analysis bundle. | The two lists share **7 of their top 10 genes**. Check **Show genes at this cutoff** to see their ranks in each run. |

## Experimental comparison demo

[Compare exported marker runs](https://cellcopilot-compare-runs.streamlit.app/) using the Muraro sample, three PBMC3k scenarios, or two uploaded bundles. Compare PBMC ranks side by side and filter genes by the number of exports they appear in. See how much each cluster’s shortlists overlap and look up a gene’s earlier and later ranks across shared clusters. Explore how agreement changes from the top gene to the full common ranking depth, inspect the genes behind each cutoff, and download the results. Check which clusters appear in each export and download a receipt and an offline Python verifier to check both ZIPs and the comparison JSON. [Launch and verification instructions](../experiments/compare_marker_runs/DEPLOYMENT.md).

## Web interface

Choose **Marker finder** in the sidebar to open the analysis workspace.

Launch the Streamlit interface:

```bash
python -m streamlit run app.py
```

The historical screenshot helper waits for the old Marker finder title. For Studio, capture **Home** directly in your browser. For older checkouts, start Streamlit and run these commands in a second terminal.

```bash
python -m pip install playwright
python -m playwright install chromium
python screenshot_app.py --output marker-gene-finder.png
```

Use `--url` when Streamlit is running somewhere other than
`http://localhost:8501`.

For H5AD uploads, select either **Native** or **Scanpy** from the analysis-engine control. CSV uploads use the native engine.

## Try example data

Select **Use example data** in **Marker finder** to load the bundled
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

For the full bundle layout, see [Reproducibility exports](reproducibility.md).
