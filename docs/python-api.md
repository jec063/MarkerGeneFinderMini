# Python API and configuration

[Studio home](../README.md) · [Documentation index](../README.md#documentation)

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

## Analyze a table

The application provides a stable `marker_gene_finder` Python package, a validated
`AnalysisConfig`, a typed `MarkerResult`, documented public exceptions, and an
explicit subcommand CLI. The established analysis engines remain available behind this interface.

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

## Related guides

[CLI workflows](cli.md) · [Engine plugins](engine-plugins.md) · [Reproducibility exports](reproducibility.md) · [Supported API contract](public-api-v3.md) · [Migration](migration.md)
