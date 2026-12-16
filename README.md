# CellCoPilot Studio · Marker Gene Finder Mini

[Open Studio](https://cellcopilot-marker-finder.streamlit.app/) · [Read the case study](docs/pbmc-case-study.md) · [Run locally](#run-locally) · [View tests](https://github.com/jec063/MarkerGeneFinderMini/actions/workflows/tests.yml)

Explore single-cell gene expression, rank candidate markers for each cluster and check how quality filters affect the mix of cells in a sample.

## How can a group lose cells and gain share?

At a 3% mitochondrial limit, the quality screen flags 159 of 1,144 CD4 T cells in the public PBMC3k blood sample.
Their share rises from **43.37% to 46.55%** among the remaining cells.
The screen excludes 13.9% of CD4 T cells and 19.8% of the sample overall.

![At the 3% mitochondrial limit, the CD4 T cell share rises by 3.18 percentage points. The CD14+ monocyte share falls by 1.70 points.](docs/images/pbmc-sensitivity.png)

Each screen uses the same cluster labels and requires at least 500 detected genes and 1,000 counts.
Only the mitochondrial limit varies. This single processed sample shows how a filter changes the denominator.
It cannot establish which cutoff is best or whether the pattern holds across donors.

[Check the calculations](docs/pbmc-case-study.md) · [Inspect the 24 results](docs/pbmc-sensitivity.csv) · [Rebuild the chart](scripts/pbmc_sensitivity.py)

## Try Studio without an upload

- To reproduce the comparison, choose **Review quality** on Home. Keep the defaults and select **Download sensitivity table**.
- To try marker ranking, choose **Load example data** on Home, then **Find marker genes**. This separate example returns eight rows across four clusters.

[![Two candidate markers for cluster 0 in the example CSV](docs/images/markers.png)](docs/studio.md)

Save a snapshot before switching workspaces. Download the project JSON before closing the session.
For sensitive data, run Studio locally.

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

[Choose a download](docs/studio.md#which-file-should-i-save) · [Reuse settings](docs/studio.md#reuse-settings-on-another-dataset)

## Run locally

Use Python 3.10, 3.11 or 3.12. In Windows PowerShell, replace the activation command with `.\.venv\Scripts\Activate.ps1`.

```bash
git clone https://github.com/jec063/MarkerGeneFinderMini.git
cd MarkerGeneFinderMini
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Open the address Streamlit prints. For a terminal example, run this command in the same environment from the repository root.

```bash
python -m marker_gene_finder analyze data/example_expression.csv markers.csv
```

## Documentation

| Task | Guide |
| --- | --- |
| Explore maps, compare runs or save a report | [Studio walkthrough](docs/studio.md) |
| Check input requirements and interpret rankings | [Methods](docs/methods.md) |
| Analyze a file or run a batch | [Python](docs/python-api.md) · [Command line](docs/cli.md) |
| Record settings and verify results | [Reproducibility](docs/reproducibility.md) · [Project verification](docs/studio.md#verify-a-downloaded-project-offline) |
| Store projects locally | [Private library](docs/studio.md#private-local-library) · [Project API](docs/project-api.md) |
| Extend the analysis package | [API reference](docs/api-reference.md) · [Engine plugins](docs/engine-plugins.md) |

Current application version: **5.1.0**. [Download the release](https://github.com/jec063/MarkerGeneFinderMini/releases/latest)

## License

The [MIT License](LICENSE) covers this project's original code and documentation.
Third-party datasets, including PBMC3k and Muraro, and dependencies retain their own terms.
