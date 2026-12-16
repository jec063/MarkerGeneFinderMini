# CellCoPilot Studio · Marker Gene Finder Mini

[Open Studio](https://cellcopilot-marker-finder.streamlit.app/) · [Read the case study](docs/pbmc-case-study.md) · [Run locally](#run-locally) · [View tests](https://github.com/jec063/MarkerGeneFinderMini/actions/workflows/tests.yml)

Explore single-cell gene expression, rank candidate markers for each cluster and check how quality filters affect the mix of cells in a sample.

## How can a group lose cells and gain share?

The public [CELLxGENE PBMC3k sample](experiments/pbmc_h5ad_source_check/README.md) contains 2,638 blood cells in eight labeled clusters.
At a 3% mitochondrial limit, the quality screen flags 159 CD4 T cells. Yet their share of the sample **rises by 3.18 percentage points**.

| Population | All cells | Cells that pass the screen | Fraction flagged |
| --- | ---: | ---: | ---: |
| CD4 T cells | 1,144 | 985 | 13.9% |
| Entire sample | 2,638 | 2,116 | 19.8% |

The denominator shrinks faster than the CD4 T cell count. That changes the group's share from **43.37%** (1,144 of 2,638) to **46.55%** (985 of 2,116).

Each screen requires at least 500 detected genes and 1,000 counts. Varying only the mitochondrial limit flags 522 cells at 3%, 253 at 4% and 188 at 5%.
Each flagged cell counts once, even if it fails several rules. Studio leaves the original observations intact.

![At the 3% mitochondrial limit, the CD4 T cell share rises by 3.18 percentage points. The CD14+ monocyte share falls by 1.70 points.](docs/images/pbmc-sensitivity.png)

### Limitations

This comparison uses one processed sample and keeps the cluster labels fixed.
It shows how a filtering decision affects reported proportions. It cannot identify the best cutoff or establish a biological change.
A follow-up could measure the same shift separately for each donor in an independent dataset.

[Check the calculations](docs/pbmc-case-study.md) · [Inspect the 24 results](docs/pbmc-sensitivity.csv) · [Rebuild the chart](scripts/pbmc_sensitivity.py)

## Try Studio without an upload

- To reproduce the comparison, choose **Review quality** on Home. Keep the defaults and select **Download sensitivity table**.
- To try marker ranking, choose **Load example data** on Home, then **Find marker genes**. This separate example returns eight rows across four clusters.

[![Two candidate markers for cluster 0 in the example CSV](docs/images/markers.png)](docs/studio.md)

Save a snapshot before switching workspaces. Download the project JSON before closing the session.
For sensitive data, [run Studio locally](#run-locally).

<details>
<summary>Which file should I save? Can I reuse my settings?</summary>

| Goal | Download |
| --- | --- |
| Inspect marker rankings in a spreadsheet | Results CSV |
| Keep one analysis with its settings and provenance | Analysis bundle ZIP |
| Reopen snapshots and notes | Project JSON |
| Present maps and charts offline | Dashboard HTML |

Keep your original input separately. To reuse ranking, thresholds and exclusions, choose **Download current profile** in Marker finder.
On the next dataset, use **Import analysis settings** and review the changes before applying them.
Applying settings clears current results. The expression source, cluster column, target clusters and cell ID column stay specific to the open dataset.

[Download guide](docs/studio.md#which-file-should-i-save) · [Profile instructions](docs/studio.md#reuse-settings-on-another-dataset)

</details>

## How marker ranking works

Marker finder accepts a CSV or H5AD file with cluster labels. The Native engine compares each cluster with all other cells in the input.

- **Effect size.** The default ranking uses log2 fold change. The engine adds 0.1 to each mean before taking the log2 of the ratio, so a zero reference mean gives a finite value.
- **Detection.** The results show how many cells in each group have expression above zero. A large mean difference can coexist with low detection in the target cluster.
- **Statistical evidence.** A one-sided Mann-Whitney U test checks for higher expression in the target cluster. Benjamini-Hochberg correction adjusts p-values across the genes tested for that cluster.

The default adjusted p-value limit is 1. A high rank alone does not establish statistical significance or cell identity.
The [methods guide](docs/methods.md#analysis-engines) explains how the optional Scanpy engine differs.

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

Open the address Streamlit prints. To run the command-line example in the same terminal, stop Studio with Ctrl+C first.

```bash
python -m marker_gene_finder analyze data/example_expression.csv markers.csv
```

## Try the Python API

```python
import pandas as pd
from marker_gene_finder import AnalysisConfig, analyze

cells = pd.read_csv("data/example_expression.csv")
result = analyze(cells, AnalysisConfig(top_n=2))
print(result.markers[["cluster", "rank", "gene"]])
result.to_csv("markers.csv")
```

Expect two rows per cluster and eight in total. Cluster 0 ranks CD3E first and CD3D second.

## Testing and validation

Rebuild the PBMC3k table and chart offline, then run the tests from the repository root.

```bash
python scripts/pbmc_sensitivity.py
python -m pytest -q
```

The script checks the input file's SHA-256 digest before writing the CSV and figure.
The [case study tests](tests/test_sensitivity.py) independently count retained cells for each cluster and limit, check that the eight share changes sum to zero, and handle a screen that leaves no cells.
[GitHub Actions](https://github.com/jec063/MarkerGeneFinderMini/actions/workflows/tests.yml) runs the suite on Python 3.10, 3.11 and 3.12, checks the installed package and tests the project service in Docker.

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
