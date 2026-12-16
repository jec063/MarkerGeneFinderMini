# CellCoPilot Studio · Marker Gene Finder Mini

[![Tests](https://github.com/jec063/MarkerGeneFinderMini/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/jec063/MarkerGeneFinderMini/actions/workflows/tests.yml)
[![Release](https://img.shields.io/github/v/release/jec063/MarkerGeneFinderMini)](https://github.com/jec063/MarkerGeneFinderMini/releases/latest)
[![Python 3.10–3.12](https://img.shields.io/badge/Python-3.10%E2%80%933.12-35658b)](pyproject.toml)

Find candidate marker genes in clustered expression data, explore cells on a map,
and compare saved runs. Use Studio in a browser or run the same analysis through
the Python package and command line.

**[Open Studio](https://cellcopilot-marker-finder.streamlit.app/)** · [PBMC3k case study](#can-a-group-shrink-and-still-gain-share) · [Compare two runs](https://cellcopilot-compare-runs.streamlit.app/) · [Run locally](#run-locally) · [Documentation](#documentation)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/studio-dark.png">
  <img alt="CellCoPilot Studio home with shortcuts to the workspaces and a preview of the PBMC3k map" src="docs/images/studio.png">
</picture>

## Try Studio in a minute

No upload needed. The bundled CSV produces eight result rows across four clusters.

1. Choose **Home → Load example data** and click **Find marker genes**.
2. Click **Save snapshot** under the results. Save before switching workspaces because leaving the finder clears unsaved results and file selections.
3. Choose **Home → Resume project**. In **Projects**, download the project JSON before closing your session.

On a phone, tap the top-left chevron to open the sidebar. Studio follows your
browser theme on recent Streamlit releases. You can switch themes in **Settings → Theme**.

## Can a group shrink and still gain share?

**Yes.** In the public PBMC3k sample, a quality screen flags 159 of 1,144 CD4 T cells.
Their share of the remaining sample still rises from **43.37% to 46.55%**.
The group loses 13.9% of its cells while the sample loses 19.8% overall.

![Changes in the share of eight cell groups under three quality screens](docs/images/pbmc-sensitivity.png)

**Try it in Studio** via **Home → Review quality → Download sensitivity table**.
The example holds two minimums fixed at 500 detected genes and 1,000 counts.
Changing the mitochondrial limit changes which cells would remain in the denominator.

| Mitochondrial limit | Flagged out of 2,638 | Remaining |
| --- | ---: | ---: |
| 3% | 522 | 2,116 |
| 4% | 253 | 2,385 |
| 5% | 188 | 2,450 |

**Limitations** — These are hypothetical subsets of one processed sample.
The labels stay fixed and Studio removes no cells. The comparison shows how
sensitive the reported shares are to the screen. Deciding whether the pattern
generalizes would require independent samples.

[Read the analysis](docs/pbmc-case-study.md) · [Inspect all 24 rows](docs/pbmc-sensitivity.csv) · [Rebuild the figure](scripts/pbmc_sensitivity.py)

## Explore the workspaces

| Workspace | What you can do | Walkthrough |
| --- | --- | --- |
| **Marker finder** | Rank candidates by cluster from CSV or H5AD and export results, settings and a report. | [First analysis](docs/studio.md#try-example-data) |
| **UMAP explorer** | Explore the PBMC3k sample or open an H5AD with saved coordinates. Compare two genes on a shared scale. | [Paired maps](docs/studio.md#compare-two-genes-on-the-same-map) |
| **Data quality** | Adjust the sample thresholds and see which cells cross them. | [Quality dashboard](docs/studio.md#preview-data-quality) |
| **Projects** | Keep named snapshots, search notes, compare settings and verify downloaded archives. | [Project history](docs/studio.md#save-and-compare-projects) |

| [Compare expression across clusters](docs/studio.md#compare-expression-across-clusters) | [Review the bundled sample](docs/studio.md#preview-data-quality) |
| --- | --- |
| [![Expression dot plot and heatmap](docs/images/expression-panel.png)](docs/images/expression-panel.png) | [![Data quality dashboard with flagged cells by cluster](docs/images/data-quality.png)](docs/images/data-quality.png) |

<details>
<summary>See the offline dashboard and comparison report</summary>

Select **UMAP explorer → Compare two genes → Build dashboard** to arrange panels
and download a self-contained slide presentation.

[![Offline dashboard with paired maps and cluster summaries](docs/images/dashboard.png)](docs/studio.md#build-an-offline-dashboard)

In **Projects**, compare two snapshots and choose **Download audit report**.
The report shows changed settings, result counts and file fingerprints.

[![Snapshot comparison report](docs/images/project-audit.png)](docs/studio.md#review-a-project-timeline)

</details>

## Run locally

Use Python 3.10–3.12. For sensitive files, work locally. Start with a clone
or [download the v5.1.0 source ZIP](https://github.com/jec063/MarkerGeneFinderMini/archive/refs/tags/v5.1.0.zip)
and extract it. Run the installation commands in the folder containing `app.py`.

```bash
git clone https://github.com/jec063/MarkerGeneFinderMini.git
cd MarkerGeneFinderMini
```

Create and activate a virtual environment. On Windows PowerShell, replace
the activation line with `.\.venv\Scripts\Activate.ps1`.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m marker_gene_finder --version
python -m streamlit run app.py
```

Open the local URL printed by Streamlit. The sidebar shows the running version.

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

## Use the CLI or Python

Run the bundled example from the repository root. The CLI writes `markers.csv`
in your current directory.

```bash
python -m marker_gene_finder analyze data/example_expression.csv markers.csv
```

For a notebook or script, the result object gives you the marker table and
the metadata for the run.

```python
import pandas as pd
from marker_gene_finder import AnalysisConfig, analyze

expression = pd.read_csv("data/example_expression.csv")
result = analyze(expression, AnalysisConfig())
print(result.markers[["cluster", "gene", "rank"]])
```

See the [Python API guide](docs/python-api.md) for installation and configuration,
or the [CLI guide](docs/cli.md) for batch runs, verification and benchmarks.

## How the pieces fit together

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

The default Native engine compares each cluster with the remaining cells.
Read the [methods and engine differences](docs/methods.md#analysis-engines)
before comparing results across engines. Candidate markers depend on the input
and settings.

### Which download should I keep?

| Goal | File |
| --- | --- |
| Review one result table | [Results CSV](docs/studio.md#marker-visualization) |
| Keep a run with its configuration and provenance | [Analysis ZIP](docs/reproducibility.md#analysis-bundle-contents) |
| Reopen snapshots and notes | [Project JSON](docs/studio.md#save-and-compare-projects) |
| Present a view offline | [Dashboard HTML](docs/studio.md#build-an-offline-dashboard) |

Keep the original input separately. Review filenames, notes and results before sharing.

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

## Testing and validation

The v5.1.0 release passed 450 tests across the main suite and comparison
experiment combined. [GitHub Actions](https://github.com/jec063/MarkerGeneFinderMini/actions/workflows/tests.yml)
runs tests on Python 3.10, 3.11 and 3.12, builds the wheel and source archive,
and checks the installed wheel outside the checkout.

```bash
python -m pytest -q
python -m pytest -q experiments/compare_marker_runs/test_compare.py experiments/compare_marker_runs/test_page.py
```

[Benchmark records](benchmarks/README.md) · [Release checks](docs/release-candidate.md) · [Historical validation](docs/validation/v3/STATUS.md)

## Documentation

| Guide | Topics |
| --- | --- |
| [Studio walkthrough](docs/studio.md) | Screenshots, uploads, plots, reports and saved profiles |
| [Inputs and methods](docs/methods.md) | CSV and H5AD formats, assumptions, engines and statistics |
| [Private project REST API](docs/project-api.md) | Save, list and restore revisions with FastAPI or Docker |
| [Python API](docs/python-api.md) | Installation, configuration, typed results and examples |
| [Command-line workflows](docs/cli.md) | Inspection, planning, batch processing and recovery |
| [Engine plugins](docs/engine-plugins.md) | Registration, capabilities and output validation |
| [Reproducibility exports](docs/reproducibility.md) | Input hashes, metadata and analysis bundles |
| [Project verification](docs/studio.md#verify-a-downloaded-project-offline) | Standalone verification without third-party packages |
| [Migration](docs/migration.md) | Older imports, flags and saved files |
| [API contract](docs/public-api-v3.md) | Supported interfaces and configuration defaults |

## Latest release

Current application version: **5.1.0**. The version is shown in the web
interface, available from the CLI with `--version`, and recorded in new
analysis-settings exports and reproducibility bundles.

Version 5.1 adds the [quality comparison](docs/pbmc-case-study.md) and an optional [private project service](docs/project-api.md).

Studio opens on **Home**. Choose **Marker finder** in the sidebar for the
previous starting screen. Existing project JSON files still open. The source
archive includes Studio and example data. The wheel provides the package and CLI.

[Download v5.1.0](https://github.com/jec063/MarkerGeneFinderMini/releases/tag/v5.1.0) · [Release history](CHANGELOG.md)

Track or suggest changes in [GitHub Issues](https://github.com/jec063/MarkerGeneFinderMini/issues).
