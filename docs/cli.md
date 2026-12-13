# Command-line workflows

[Studio home](../README.md) · [Documentation index](../README.md#documentation)

Run commands from the repository root after [installation](python-api.md#installation). You can replace `marker-gene-finder` with `python -m marker_gene_finder`.

## Run the bundled CSV example

```bash
cat > analysis-config.json <<'JSON'
{
  "top_n": 2
}
JSON
marker-gene-finder analyze data/example_expression.csv outputs/top_markers.csv --config analysis-config.json
```

The bundled example should include these genes.

- Cluster 0: `CD3D`, `CD3E`
- Cluster 1: `MS4A1`, `CD79A`
- Cluster 2: `LST1`, `S100A8`
- Cluster 3: `PECAM1`, `VWF`

## Run with H5AD input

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

## Inspection, planning, batch runs and benchmarks

All workflows use the installed subcommand CLI. Analysis settings belong in
`analysis-config.json`; see the [migration guide](migration.md) for the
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

See [Reproducibility exports](reproducibility.md) for analysis ZIPs and [Migration](migration.md) for older commands.
