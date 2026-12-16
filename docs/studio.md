# Studio walkthrough

[Open Studio](https://cellcopilot-marker-finder.streamlit.app/) · [Run locally](../README.md#run-locally)

Use the sidebar to switch workspaces. On a phone, tap the top-left chevron.
The marker example uses a small CSV. The maps and quality charts use a separate public blood sample called PBMC3k.

## Find candidate markers

1. On Home, choose **Load example data**, then **Find marker genes**.
2. Check for eight rows across four clusters. Each rank compares one cluster with all other cells. A high rank identifies a candidate for review.
3. Select **Download marker report** for an offline summary. Save a snapshot before switching workspaces. Switching clears unsaved results and file selections.

For your own data, open **Marker finder**, clear **Use example data** and upload a [CSV or H5AD](methods.md#input).
Choose the cluster column and check the expression source before running the analysis.

## Which file should I save?

| Goal | Download |
| --- | --- |
| Open the marker table in a spreadsheet | **Download results as CSV** in Marker finder |
| Keep one run with its settings and provenance | **Download analysis bundle as ZIP** in Marker finder |
| Reopen snapshots and notes | **Download project JSON** in Projects |
| Present maps and charts offline | **Download dashboard HTML** in UMAP explorer |

Keep the original input file to rerun the analysis. The [analysis bundle](reproducibility.md) and project JSON both omit the expression matrix.

## Reuse settings on another dataset

In **Marker finder**, load a dataset and choose **Download current profile** to save your controls before running an analysis.
For a completed run, choose **Download analysis settings as JSON**.

1. Load the new dataset. Under **Import analysis settings**, upload the profile JSON, settings JSON or analysis bundle ZIP.
2. Review the proposed changes to ranking, thresholds, gene exclusions and the filter preset. Save any results you need before selecting **Apply imported settings**. Applying settings clears the current results.
3. Check the expression source, cluster column, target clusters and cell ID column before running. Studio keeps those choices from the current dataset.

## Save and compare projects

1. Under **Save a project snapshot**, name the project and select **Save snapshot**.
2. Change **Markers per cluster** from 5 to 1. Run the example again and save a second snapshot in the same project.
3. Open **Projects**. The result shrinks from eight rows to four. The input fingerprint stays the same.
4. Choose **Before** and **After**, then **Download audit report** to keep the comparison as HTML.

Use **Edit snapshot notes** to record why you changed a setting. **Search open projects** searches names, filenames and notes.
Download the updated project JSON before closing the session. To reopen it, choose **Open a project file** in **Projects**, then **Open project**.

A session holds up to five projects. Each project can contain 20 snapshots and up to 16 MiB of data.
The archive includes filenames, results, settings and fingerprints. Keep the original inputs separately and check notes and filenames before sharing.

### Verify a downloaded project offline

Run the [standalone verifier](../marker_gene_finder/verify_project.py) from the repository root. Replace the snapshot name and filenames with yours.

```bash
python marker_gene_finder/verify_project.py cellcopilot-project.json
python marker_gene_finder/verify_project.py cellcopilot-project.json --snapshot "Run 1" --input data/example_expression.csv
```

The first command checks the archive checksum, snapshot structure and result row counts.
The second also compares the original file with the saved input fingerprint.
Even a formatting change can alter the fingerprint. A checksum cannot prove authorship.

## Review sample quality

Choose **Review quality** on Home. The default limits flag 253 of 2,638 cells.
Orange points mark cells that cross at least one limit. The total counts each flagged cell once.

![The quality dashboard shows flagged cells and the fraction flagged in each cluster](images/data-quality.png)

Adjust the sliders to inspect one screen. **Download quality report** saves that screen.
**Download sensitivity table** compares fixed mitochondrial limits of 3%, 4% and 5% using your current gene and count minimums.
The preview leaves the sample intact and applies only to PBMC3k. [See how the denominator changes](pbmc-case-study.md).

## Compare two genes on the same map

1. In **UMAP explorer**, turn on **Compare two genes**. Choose **MS4A1** and **CD3D**.
2. Filter **Clusters** to **B cells**. Of 342 cells, 294 have a positive MS4A1 value and 20 have a positive CD3D value.
3. Check the shared color scale after filtering. Choose **Download paired PDF** to keep both maps.

![The same PBMC3k cells colored by MS4A1 and CD3D expression](images/paired-maps.png)

Under **Expression across clusters**, dot area shows the fraction of cells above zero.
Dot color shows the mean including zeros. Set **Heatmap color** to **Detection rate** to compare fractions.
The [source data](../experiments/pbmc_h5ad_source_check/README.md) supply the coordinates, labels and expression values.

![Dot plot and detection heatmap for eight clusters](images/expression-panel.png)

For an H5AD upload, the explorer reads the first two saved dimensions in `obsm["X_umap"]`.
Choose a label in `obs` and a matrix. Select up to 12 unique genes with finite, nonnegative values.
The explorer accepts up to 20,000 cells and 20 clusters. Clear the upload to restore the sample.

To present the comparison offline, select **Build dashboard**, choose panels and select **Download dashboard HTML**.
**Save dashboard settings** stores the layout and labels. Reopen the same data before restoring settings.

## Private local library

For a single-user installation, set `CELLCOPILOT_LIBRARY` before starting Studio.
Anyone with access to this server can open the same unencrypted SQLite database. Leave the setting unset on shared servers.

```bash
CELLCOPILOT_LIBRARY="$HOME/CellCoPilotLibrary" python -m streamlit run app.py --server.address 127.0.0.1
```

In Windows PowerShell, run

```powershell
$env:CELLCOPILOT_LIBRARY = Join-Path $HOME "CellCoPilotLibrary"
python -m streamlit run app.py --server.address 127.0.0.1
```

In **Projects**, select **Save local revision**. To reopen it, start Studio with the same directory, open **Local library** and choose **Restore revision**.
Save again after edits. Identical saves reuse the same revision.
