# Engine plugins

[Studio home](../README.md) · [Documentation index](../README.md#documentation)

## Engine contract

The public API dispatches Native, Scanpy and automatic file analysis through the `AnalysisEngine` protocol. Integrations can inject a validated `EngineRegistry`. Engines return a normalized `EngineOutput`.

Portable configurations may name registered third-party engines. Unknown engines
raise configuration errors. The API validates each custom `EngineOutput` before
building a result. Engine identifiers use lowercase letters, digits,
underscores, and hyphens.

## Register and inspect a plugin

Engine discovery through Python entry points is opt-in.
Plugins register under the `marker_gene_finder.engines` group and must expose
an engine whose name matches its entry-point name. Library callers use
`load_engine_plugins()`; the `analyze` command enables discovery with
`--load-engine-plugins`. Discovery returns an independent registry and never
mutates the built-in global registry.

Plugin packages declare their engine class or zero-argument factory in
`pyproject.toml`:

```toml
[project.entry-points."marker_gene_finder.engines"]
my-engine = "my_package.engine:MyEngine"
```

The object must implement `AnalysisEngine` and report `name = "my-engine"`.
Use it with an analysis configuration whose `engine` is `my-engine`, then run
`marker-gene-finder analyze input.csv output.csv --config config.json
--load-engine-plugins`.

Run
`marker-gene-finder list-engines` to list built-ins, or add `--load-plugins`
to inspect installed entry points without stopping at the first broken plugin.
The command prints JSON by default and accepts `--output engines.json` for
automation. Plugin authors can use the public `validate_engine()` helper to
check the engine protocol and its advertised name.

## Use plugins across workflows

Plugins can be used with `analyze`, `plan`, `batch-plan`, `batch`, and
`benchmark`: pass `--load-engine-plugins` and a `--config` file naming the
engine. Python callers can pass `registry=...` to `analyze`, `analyze_file`,
`build_analysis_plan`, `build_batch_plan`, `run_batch`, and `benchmark_analysis`.

Registries are local to each call. Discovery leaves the built-in defaults unchanged.

## Capabilities and validation

Engines may declare an optional `capabilities = EngineCapabilities(...)`:

| Capability | Default | Meaning |
| --- | --- | --- |
| `input_formats` | `("csv", "h5ad", "dataframe")` | Accepted input kinds |
| `supports_layers` | `True` | Named H5AD layers |
| `supports_raw` | `True` | H5AD raw expression |
| `supports_workers` | `True` | Worker counts greater than one |

Import `EngineCapabilities` from `marker_gene_finder`. Scanpy declares H5AD-only
input and one worker. Unsupported declared combinations are rejected before
engine execution. Plans report capability conflicts through `can_execute` and
`warnings`; a CLI batch plan exits unsuccessfully if any input cannot execute.
Resource recommendations still describe Native versus Scanpy, not plugin
performance. Plugins without declarations retain the permissive v2 contract;
they must validate any additional engine-specific restrictions themselves.

Plugin marker tables must have unique columns including non-null `cluster` and
`gene`. Additional statistical columns remain optional for v2 compatibility,
but known numeric columns must be finite, probabilities and expression fractions
must be in [0, 1], and counts/ranks must be valid integers. Diagnostics must be
JSON-compatible with finite numbers. Batch execution validates results before
promoting temporary output to a successful artifact, and benchmarks measure
elapsed time independently of plugin diagnostics. Built-in statistical defaults
are unchanged.
