# Command-line workflows

Run these examples from the repository root after [installation](python-api.md#installation).
You can replace `python -m marker_gene_finder` with `marker-gene-finder` after installing the package.

## Analyze the example

```bash
python -m marker_gene_finder analyze data/example_expression.csv markers.csv --bundle analysis.zip --hash-input
```

Expect eight rows across four clusters. The [bundle](reproducibility.md) includes settings and an input fingerprint.
Pass `--metadata metadata.json` to record timings separately.

## Inspect an H5AD file

For a file with cluster labels in `obs["leiden"]`, save this as `analysis-config.json`.

```json
{"cluster_column": "leiden", "engine": "auto"}
```

Replace `expression.h5ad` with your file. Inspect the input and check the plan before running the analysis.

```bash
python -m marker_gene_finder inspect expression.h5ad --output inspection.json --config analysis-config.json
python -m marker_gene_finder plan expression.h5ad --output plan.json --config analysis-config.json
python -m marker_gene_finder analyze expression.h5ad markers.csv --config analysis-config.json
```

The plan reports engine selection and memory limits. Both engines use `X` by default.
Add either `"layer": "lognormalized"` for a named layer or `"use_raw": true` for `raw.X` and its gene names.
Check the processing history. Selecting a matrix does not transform it. Scanpy expects normalized, log-transformed expression.

## Plan, resume and verify a batch

Put the CSV or H5AD files directly in `batch_inputs`. These commands use the default settings.
To use your own settings, pass the same `--config` file to both planning and execution.

```bash
python -m marker_gene_finder batch-plan batch_inputs batch_outputs --output batch-plan.json --resume
python -m marker_gene_finder batch batch_inputs batch_outputs --resume
python -m marker_gene_finder verify batch_outputs/batch_manifest.json --output verification.json
```

The plan explains which files would run or skip. Use `--include-pattern '*.csv'` or `--exclude-pattern '*-draft.csv'` on both batch commands to narrow the selection.
The manifest records each input, its result and any error. Verification reports changed or missing files and exits with a nonzero status if a completed record fails.

Use `--resume` to skip unchanged successes, `--retry-failed` to retry failures or `--fail-fast` to stop at the first error.
Without `--fail-fast`, the batch finishes the other files before reporting failure.

## Compare runtimes

```bash
python -m marker_gene_finder benchmark data/example_expression.csv --output baseline.json --repeats 3
```

Repeat the command with `candidate.json` after your change. Keep the machine, input and Python version fixed.
The comparison writes its report before returning a nonzero status for a regression above the specified percentage.

```bash
python -m marker_gene_finder compare-benchmarks baseline.json candidate.json --output comparison.json --max-regression-percent 10
```
