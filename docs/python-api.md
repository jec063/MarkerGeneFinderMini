# Analyze a CSV in Python

## Installation

From the repository root in an active virtual environment, run `python -m pip install .`.
If you followed the [Studio setup](../README.md#run-locally), you can run the Python example directly from the checkout.

## Rank two candidates per cluster

```python
import pandas as pd
from marker_gene_finder import AnalysisConfig, analyze

cells = pd.read_csv("data/example_expression.csv")
result = analyze(cells, AnalysisConfig(top_n=2))
print(result.markers[["cluster", "rank", "gene"]])
result.to_csv("markers.csv")
```

Expect eight rows. Ranks restart at 1 in each of four clusters.
The two candidates for cluster 0 are CD3D and CD3E.

To reuse the same settings in the [command line](cli.md), run `result.config.to_json("analysis-config.json")`.
For a record of the run, use `result.to_bundle("analysis.zip")`.

[Input requirements](methods.md#input) · [API reference](api-reference.md) · [Reproducibility](reproducibility.md)
