# Reproducibility exports

[Studio home](../README.md) · [Documentation index](../README.md#documentation)

## Capture provenance

Python API results capture versioned provenance in `result.metadata["provenance"]`:
requested and resolved engines, engine version, effective configuration, expression
source/layer, Python and scientific dependency versions, and an optional input
SHA-256. Native reports the application version; Scanpy reports its installed
version. Plugins may expose a string `version` attribute; unknown versions are
recorded as null. Effective settings mark unused Scanpy controls as null.

```bash
marker-gene-finder analyze data/example_expression.csv markers.csv \
  --bundle analysis.zip --metadata metadata.json --hash-input
```

```python
from marker_gene_finder import AnalysisConfig, analyze_file
result = analyze_file("expression.h5ad", "markers.csv",
                      AnalysisConfig(engine="auto"), hash_input_file=True)
result.to_bundle("analysis.zip")
```

## Input fingerprints

In the CLI and file-based Python API, opt in to hashing to record the input bytes at analysis start. This adds a full read of the file. Keep the input unchanged during a run.

Studio hashes the uploaded or example file bytes automatically. In-memory Python analyses have no input file to hash. Matching dependency versions cannot guarantee bitwise-identical results across platforms.

## Analysis bundle contents

API, CLI, and web bundles share `marker_gene_results.csv`, `analysis_settings.json`,
`analysis_config.json`, and `provenance.json`. The config file preserves requested
settings and can be passed back to `--config`; provenance records effective
settings and actual engine selection. Web bundles retain their optional cluster
and expression summaries. Existing settings schemas, older bundles, and batch
manifests remain supported. Legacy calls to `build_analysis_bundle` without
provenance or configuration retain their existing archive layout.

For Studio project JSON, see [Verify a downloaded project offline](studio.md#verify-a-downloaded-project-offline). For batch manifests, see [CLI workflows](cli.md).
