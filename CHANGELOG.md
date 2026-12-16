# Release history

[Current documentation](README.md) · [All GitHub releases](https://github.com/jec063/MarkerGeneFinderMini/releases)

## [5.1.0](https://github.com/jec063/MarkerGeneFinderMini/releases/tag/v5.1.0)

- Compare three quality screens in Studio and export counts, flag rates and changes in group share. The [PBMC3k case study](docs/pbmc-case-study.md) includes the chart, table, limitations and reproduction steps.
- Save, list and restore verified Studio revisions with an optional [private API](docs/project-api.md). Includes interactive docs, Docker support and a container round-trip test.

## [5.0.0](https://github.com/jec063/MarkerGeneFinderMini/releases/tag/v5.0.0)

Version 5.0 introduces Studio Home, sidebar navigation, light and dark themes and optional local project revisions.

The separate comparison demo supports cross-run rank inspection, PBMC
scenarios and offline receipt verification. The Python API, CLI,
statistical defaults and saved-file schemas remain compatible with v3.
Use the source archive for the Streamlit app and its bundled data.
The wheel provides the Python package and CLI.

## 4.x

- **4.8** added a project timeline, searchable notes, offline comparison reports and a standalone verifier.
- **4.7** added named projects, snapshot history, file fingerprints and downloadable project archives.
- **4.6** added customizable dashboards with offline slides, printable reports and saved layouts.
- **4.5** added paired UMAPs with synchronized filters, four palettes, PDF export and reusable JSON settings.
- **4.4** added uploaded H5AD maps, expression source selection and linked exports.
- **4.3** added printable HTML reports for marker analysis and PBMC quality review.
- **4.2** added a PBMC3k quality dashboard and downloadable cell and cluster reports.
- **4.1** added linked expression dot plots and heatmaps to the main Streamlit app.
- **4.0** introduced the [PBMC3k UMAP explorer](https://github.com/jec063/MarkerGeneFinderMini/releases/tag/v4.0.0).

## 3.x

v3.0.2 warns before analysis when the selected H5AD expression matrix contains
negative values. Scaling or centering can produce negatives; `.raw` is a
selectable storage location whose contents depend on the input file. See the
[PBMC source-selection QA report](experiments/pbmc_h5ad_source_check/README.md).
Statistical defaults and source selections are unchanged.

v3.0.1 adds repeatable PBMC biological regression checks to CI, updates the
Python setup action, and generates verified SHA-256 checksums for release archives.
Analysis behavior and statistical defaults are unchanged.

Version 3.0.0 stabilized the supported API and subcommand CLI. Use `marker-gene-finder` or `python -m marker_gene_finder` and the
public `marker_gene_finder` Python API. Deprecated `src.*` imports, the `_core`
compatibility facade, and the historical flat CLI have been removed from the
source tree and distributions.

v3 improves malformed-configuration errors and prevents CLI reports from
overwriting their source files, configurations, or batch recovery files.

The [migration guide](https://github.com/jec063/MarkerGeneFinderMini/blob/v5.1.0/docs/migration.md) maps every former public import and
flat option to its supported replacement. The [v3 public contract](https://github.com/jec063/MarkerGeneFinderMini/blob/v5.1.0/docs/public-api-v3.md)
retains the API, configuration defaults, result columns, and engine contracts
frozen in v2.9. Statistical defaults and saved-artifact schemas are unchanged.

The [promotion validation record](docs/validation/v3/STATUS.md) records scientific
regression, real biological data, installation, compatibility, and performance
checks. The [release validation guide](https://github.com/jec063/MarkerGeneFinderMini/blob/v5.1.0/docs/release-candidate.md) lists the required
checks. The last v2 release is
[MarkerGeneFinderMini v2.9.0](https://github.com/jec063/MarkerGeneFinderMini/releases/tag/v2.9.0).

CSV, JSON, configuration, ZIP, and batch outputs use atomic per-file replacement.
This protects destinations from partial writes but is not a batch transaction
or a power-loss guarantee. Native and Scanpy progress callbacks preserve cluster
order and caller-thread execution. The [v2.8 validation record](benchmarks/README.md)
retains the independent engine fixtures and numerical tolerances.

## 2.x

- **2.9** froze the public interface for the transition to v3. See the [migration guide](https://github.com/jec063/MarkerGeneFinderMini/blob/v5.1.0/docs/migration.md) for replacements for the removed imports and commands.
- **2.8** documented independent engine fixtures and numerical tolerances in the [validation record](benchmarks/README.md).
- **2.7** added [reproducibility exports](docs/reproducibility.md).
- **2.6** extended [engine plugin support](docs/engine-plugins.md) to planning, batch and benchmark workflows.
- **2.5** added plugin diagnostics and validation.
- **2.4** introduced opt-in entry-point discovery.
- **2.3.1** added support for registered third-party engines in portable configurations and validated custom engine output.
- **2.3** introduced the analysis engine protocol, normalized output and injectable engine registries.
- **2.2** moved profiles, presets, summaries, settings imports and bundles into the public package. Exports adopted settings schema 2 with automatic migration of schema-1 JSON and ZIP files.
- **2.1** moved analysis, inspection, batch and benchmark services into `marker_gene_finder`. The legacy `src.marker_finder` module remained available through v2.
