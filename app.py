"""Streamlit interface for the CellCoPilot Marker Gene Finder."""

from __future__ import annotations

from hashlib import sha256
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import pandas as pd
import streamlit as st

from marker_gene_finder.profiles import (
    PROFILE_DEFAULTS,
    build_analysis_profile,
    compare_profile_state,
    is_newer_app_version,
    reset_profile_state,
)
from marker_gene_finder.expression_summary import summarize_clusters, summarize_expression
from marker_gene_finder.filter_presets import FILTER_PRESETS, get_filter_preset

from marker_gene_finder.analysis import (
    find_markers,
    find_markers_scanpy,
    load_expression,
)
from marker_gene_finder.report_bundle import build_analysis_bundle
from marker_gene_finder.config import AnalysisConfig
from marker_gene_finder.provenance import build_provenance
from dataclasses import fields
from marker_gene_finder.settings import (
    build_settings_document,
    load_analysis_profile_upload,
)
from marker_gene_finder.version import APP_VERSION
from marker_gene_finder._reports import marker_report
from time import perf_counter


st.set_page_config(
    page_title="CellCoPilot Marker Finder",
    page_icon="🧬",
    layout="wide",
)

st.title("🧬 CellCoPilot Marker Gene Finder")
st.caption(f"Version {APP_VERSION}")
workspace = st.radio("Workspace", ["Marker finder", "UMAP explorer", "Data quality", "Projects"], horizontal=True, key="workspace")
if workspace == "Projects":
    from marker_gene_finder._project_view import show_projects

    show_projects()
    st.stop()

if workspace == "Data quality":
    from marker_gene_finder._quality_view import show_quality

    show_quality(Path(__file__).resolve().parent / "data/pbmc_quality.csv")
    st.stop()

if workspace == "UMAP explorer":
    from marker_gene_finder._umap_view import show_explorer

    show_explorer(Path(__file__).resolve().parent / "data/pbmc_umap.csv")
    st.stop()

st.write(
    "Upload clustered gene-expression data and identify candidate "
    "marker genes for each cluster."
)


@st.cache_data(show_spinner=False)
def load_csv(file_contents: bytes) -> pd.DataFrame:
    """Load an uploaded CSV file."""
    return pd.read_csv(io.BytesIO(file_contents))


@st.cache_data(show_spinner=False)
def h5ad_obs_columns(
    file_contents: bytes,
    file_name: str,
) -> list[str]:
    """Return available observation columns from an h5ad file."""
    with TemporaryDirectory() as directory:
        input_path = Path(directory) / Path(file_name).name
        input_path.write_bytes(file_contents)

        adata = ad.read_h5ad(input_path, backed="r")
        try:
            return [
                str(column)
                for column in adata.obs.columns
            ]
        finally:
            adata.file.close()


@st.cache_data(show_spinner=False)
def load_uploaded_h5ad(
    file_contents: bytes,
    file_name: str,
    cluster_column: str,
    layer: str | None = None,
    use_raw: bool = False,
) -> pd.DataFrame:
    """Convert an uploaded h5ad file to an expression table."""
    with TemporaryDirectory() as directory:
        input_path = Path(directory) / Path(file_name).name
        input_path.write_bytes(file_contents)

        return load_expression(
            input_path,
            cluster_column=cluster_column,
            cell_column="cell_id",
            layer=layer,
            use_raw=use_raw,
        )


@st.cache_data(show_spinner=False)
def load_uploaded_anndata(
    file_contents: bytes,
    file_name: str,
) -> ad.AnnData:
    """Load an uploaded H5AD file without converting it to a table."""
    with TemporaryDirectory() as directory:
        input_path = Path(directory) / Path(file_name).name
        input_path.write_bytes(file_contents)

        return ad.read_h5ad(input_path)


@st.cache_data(show_spinner=False)
def h5ad_expression_sources(
    file_contents: bytes,
    file_name: str,
) -> list[tuple[str, str | None]]:
    """List available expression matrices without densifying them."""
    with TemporaryDirectory() as directory:
        input_path = Path(directory) / Path(file_name).name
        input_path.write_bytes(file_contents)
        adata = ad.read_h5ad(input_path, backed="r")
        try:
            sources = [("X", None)]
            if adata.raw is not None and adata.raw.X is not None:
                sources.append(("raw", None))
            sources.extend(("layer", name) for name in adata.layers.keys())
            return sources
        finally:
            adata.file.close()


@st.cache_data(show_spinner=False)
def h5ad_source_has_negative_values(
    file_contents: bytes, file_name: str, source: tuple[str, str | None],
) -> bool:
    """Inspect the selected matrix in bounded row blocks without inferring scale."""
    with TemporaryDirectory() as directory:
        path = Path(directory) / Path(file_name).name
        path.write_bytes(file_contents)
        data = ad.read_h5ad(path, backed="r")
        try:
            matrix = (data.raw.X if source[0] == "raw" else
                      data.layers[source[1]] if source[0] == "layer" else data.X)
            for start in range(0, matrix.shape[0], 256):
                block = matrix[start:start + 256]
                if block.min() < 0:
                    return True
            return False
        finally:
            data.file.close()


def clear_marker_results() -> None:
    """Clear results when the input or analysis settings change."""
    st.session_state.pop("marker_results", None)
    st.session_state.pop("analysis_settings", None)


def apply_filter_preset() -> None:
    """Apply the selected named preset and clear stale analysis results."""
    preset = st.session_state["filter_preset"]
    if preset != "Custom":
        st.session_state.update(get_filter_preset(preset))
    clear_marker_results()


def mark_filter_preset_custom() -> None:
    """Mark manually changed core filters as a custom configuration."""
    st.session_state["filter_preset"] = "Custom"
    clear_marker_results()


def reset_analysis_profile() -> None:
    """Restore portable analysis controls to their stable defaults."""
    reset_profile_state(st.session_state)
    clear_marker_results()


use_example_data = st.checkbox(
    "Use example data",
    key="use_example_data",
    on_change=clear_marker_results,
    help="Try the app with the bundled example CSV.",
)

uploaded_file = st.file_uploader(
    "Upload an expression CSV or H5AD file",
    on_change=clear_marker_results,
    type=["csv", "h5ad"],
    help=(
        "CSV files should contain one row per cell, a cluster "
        "column, an optional cell-ID column, and numeric gene "
        "columns. H5AD expression can come from X, layers, or raw, "
        "and cluster labels in AnnData.obs."
    ),
)

if use_example_data:
    example_path = Path(__file__).resolve().parent / "data" / "example_expression.csv"
    try:
        file_contents = example_path.read_bytes()
    except OSError as error:
        st.error(f"Could not load example data: {error}")
        st.stop()
    file_name = example_path.name
    st.info(
        "Using the bundled example CSV. Uncheck Use example data "
        "to analyze an uploaded file."
    )
else:
    if uploaded_file is None:
        st.info("Upload a CSV or H5AD file to begin.")
        st.stop()
    file_contents = uploaded_file.getvalue()
    file_name = uploaded_file.name

file_suffix = Path(file_name).suffix.lower()

if file_suffix == ".csv":
    try:
        expression = load_csv(file_contents)
    except (
        pd.errors.ParserError,
        pd.errors.EmptyDataError,
        UnicodeDecodeError,
    ) as error:
        st.error(f"Could not read the uploaded CSV: {error}")
        st.stop()

    if expression.empty:
        st.error("The uploaded CSV is empty.")
        st.stop()

    columns = expression.columns.tolist()
    cluster_options = columns
    cluster_index = (
        columns.index("cluster")
        if "cluster" in columns
        else 0
    )
else:
    try:
        cluster_options = h5ad_obs_columns(
            file_contents,
            file_name,
        )
    except (KeyError, OSError, ValueError) as error:
        st.error(f"Could not inspect the uploaded H5AD file: {error}")
        st.stop()

    if not cluster_options:
        st.error(
            "The uploaded H5AD file has no columns in AnnData.obs."
        )
        st.stop()

    preferred_cluster_columns = [
        "cluster",
        "cell_type",
        "leiden",
        "customclassif",
    ]
    default_cluster = next(
        (
            column
            for column in preferred_cluster_columns
            if column in cluster_options
        ),
        cluster_options[0],
    )
    cluster_index = cluster_options.index(default_cluster)

with st.sidebar:

    widget_defaults = PROFILE_DEFAULTS
    for setting_name, default_value in widget_defaults.items():
        st.session_state.setdefault(setting_name, default_value)

    st.subheader("Analysis profile")
    profile_name = st.text_input(
        "Profile name",
        value="My marker profile",
        help="Used as the filename and stored inside the portable profile.",
    )
    safe_profile_name = "".join(
        character if character.isalnum() or character in "-_" else "_"
        for character in profile_name.strip()
    ).strip("_") or "analysis_profile"
    st.download_button(
        "Download current profile",
        data=build_analysis_profile(st.session_state, profile_name),
        file_name=f"{safe_profile_name}.json",
        mime="application/json",
        help="Save the current portable controls without running an analysis.",
    )
    st.button(
        "Reset profile to defaults",
        on_click=reset_analysis_profile,
        help="Restore all portable controls to their stable defaults.",
    )

    uploaded_settings = st.file_uploader(
        "Import analysis settings",
        type=["json", "zip"],
        key="imported_analysis_settings",
        help=(
            "Restore portable analysis thresholds, ranking, exclusions, and "
            "preset selection from an exported settings JSON or analysis bundle."
        ),
    )
    restored_settings = None
    imported_metadata = None
    if uploaded_settings is not None:
        try:
            restored_settings, imported_metadata = load_analysis_profile_upload(
                uploaded_settings.getvalue(), uploaded_settings.name
            )
        except ValueError as error:
            st.error(f"Could not import analysis settings: {error}")
        else:
            imported_name = imported_metadata["profile_name"] or uploaded_settings.name
            st.caption(f"Profile preview: {imported_name}")
            changes = compare_profile_state(st.session_state, restored_settings)
            if changes:
                st.dataframe(changes, hide_index=True, width="stretch")
            else:
                st.info("The imported profile matches the current portable settings.")
            if is_newer_app_version(imported_metadata["app_version"]):
                st.warning(
                    "This profile was created by newer app version "
                    f"{imported_metadata['app_version']}. Review compatibility "
                    "before applying it."
                )

    if st.button(
        "Apply imported settings",
        disabled=restored_settings is None,
        key="apply_imported_settings",
    ):
        st.session_state.update(restored_settings)
        clear_marker_results()
        st.success(
            "Imported portable analysis settings. Dataset-specific input, "
            "cluster, and expression-source selections were left unchanged."
        )

    filter_preset = st.selectbox(
        "Filter preset",
        options=[*FILTER_PRESETS, "Custom"],
        key="filter_preset",
        on_change=apply_filter_preset,
        help=(
            "Apply a starting configuration to the core prevalence, fold-change, "
            "and adjusted-p-value filters. Other controls are unchanged."
        ),
    )

    st.header("Analysis settings")

    cluster_column = st.selectbox(
        "Cluster column",
        on_change=clear_marker_results,
        options=cluster_options,
        index=cluster_index,
    )

    if file_suffix == ".h5ad":
        engine_label = st.selectbox(
            "Analysis engine",
            on_change=clear_marker_results,
            options=["Native", "Scanpy"],
            help=(
                "Native preserves the existing CellCoPilot method. "
                "Scanpy uses scanpy.tl.rank_genes_groups with the "
                "Wilcoxon method."
            ),
        )
        analysis_engine = engine_label.lower()

        try:
            expression_sources = h5ad_expression_sources(
                file_contents,
                file_name,
            )
        except (KeyError, OSError, ValueError) as error:
            st.error(f"Could not inspect H5AD expression matrices: {error}")
            st.stop()

        selected_source = st.selectbox(
            "Expression matrix",
            options=expression_sources,
            format_func=lambda source: (
                "AnnData.X (default)" if source[0] == "X"
                else "AnnData.raw" if source[0] == "raw"
                else f"Layer: {source[1]}"
            ),
            on_change=clear_marker_results,
            help=(
                "Choose X, a named layer, or raw when available. "
                "This does not normalize or log-transform the data. "
                "For Scanpy, select normalized, log-transformed expression. "
                "The name raw does not indicate how the data were processed."
            ),
        )
        selected_layer = (
            selected_source[1] if selected_source[0] == "layer" else None
        )
        use_raw = selected_source[0] == "raw"
        try:
            has_negative_values = h5ad_source_has_negative_values(
                file_contents, file_name, selected_source,
            )
        except (KeyError, OSError, ValueError) as error:
            st.error(f"Could not inspect the selected H5AD matrix: {error}")
            st.stop()
        if has_negative_values:
            st.warning(
                "The selected expression matrix contains negative values and is "
                "unsuitable for this app's marker analysis. Its marker filters "
                "and expression summaries assume nonnegative expression, with "
                "values > 0 counted as expressing. Negative values can "
                "occur after scaling or centering. Choose a suitable nonnegative "
                "matrix; for Scanpy, use normalized, log-transformed expression. "
                "Check the file's preprocessing documentation: raw is a storage "
                "location, not a guarantee of preprocessing."
            )
    else:
        analysis_engine = "native"
        selected_layer = None
        use_raw = False

    if file_suffix == ".csv":
        cell_options = [
            "None",
            *[
                column
                for column in columns
                if column != cluster_column
            ],
        ]
        cell_index = (
            cell_options.index("cell")
            if "cell" in cell_options
            else 0
        )
        selected_cell_column = st.selectbox(
            "Cell-ID column",
            on_change=clear_marker_results,
            options=cell_options,
            index=cell_index,
        )
        cell_column = (
            None
            if selected_cell_column == "None"
            else selected_cell_column
        )
    else:
        st.caption(
            "Cell IDs are read from AnnData.obs_names."
        )
        cell_column = "cell_id"

adata = None

if file_suffix == ".h5ad":
    try:
        if analysis_engine == "scanpy":
            adata = load_uploaded_anndata(
                file_contents,
                file_name,
            )
            expression = None
        else:
            expression = load_uploaded_h5ad(
                file_contents,
                file_name,
                cluster_column,
                layer=selected_layer,
                use_raw=use_raw,
            )
    except (KeyError, OSError, ValueError) as error:
        st.error(f"Could not read the uploaded H5AD file: {error}")
        st.stop()

if analysis_engine == "scanpy":
    if adata is None or adata.n_obs == 0:
        st.error("The uploaded expression dataset is empty.")
        st.stop()
else:
    if expression is None or expression.empty:
        st.error("The uploaded expression dataset is empty.")
        st.stop()

st.subheader("Data preview")

if analysis_engine == "scanpy":
    preview = adata.obs.head(20).copy()
    preview.insert(0, "cell_id", preview.index.astype(str))
    st.caption(
        "Showing AnnData observations without converting the "
        "expression matrix to a dense table."
    )
    st.dataframe(preview, hide_index=True, width="stretch")
else:
    st.dataframe(expression.head(20), width="stretch")

with st.sidebar:

    top_n = st.number_input(
        "Markers per cluster",
        key="top_n",
        on_change=clear_marker_results,
        min_value=1,
        max_value=100,
        step=1,
    )

    rank_by = st.selectbox(
        "Rank markers by",
        key="rank_by",
        options=[
            "log2FC",
            "cluster_mean",
            "cells_expressing_in",
            "cells_expressing_out",
            "mean_difference",
            "pct_difference",
            "p_adj",
        ],
        format_func=lambda value: {
            "log2FC": "Log2 fold change",
            "cluster_mean": "Target-cluster mean expression",
            "cells_expressing_in": "Target-cluster cells expressing gene",
            "cells_expressing_out": "Outside-cluster cells expressing gene",
            "mean_difference": "Mean-expression difference",
            "pct_difference": "Expression-fraction difference",
            "p_adj": "Adjusted p-value",
        }[value],
        on_change=clear_marker_results,
        help="Ranking is applied after all marker filters.",
    )

    observed_clusters = sorted(
        (
            adata.obs[cluster_column].unique()
            if analysis_engine == "scanpy"
            else expression[cluster_column].unique()
        ),
        key=str,
    )
    cluster_labels_for_controls = (
        adata.obs[cluster_column]
        if analysis_engine == "scanpy"
        else expression[cluster_column]
    )
    cluster_sizes_for_controls = cluster_labels_for_controls.value_counts()
    min_cluster_size = st.number_input(
        "Minimum cells per target cluster",
        key="min_cluster_size",
        on_change=clear_marker_results,
        min_value=1,
        step=1,
        help=(
            "Clusters smaller than this remain in the one-versus-rest "
            "reference population but are not analyzed as targets."
        ),
    )
    eligible_clusters = [
        cluster for cluster in observed_clusters
        if int(cluster_sizes_for_controls.loc[cluster]) >= min_cluster_size
    ]
    target_clusters = st.multiselect(
        "Clusters to analyze",
        options=eligible_clusters,
        default=eligible_clusters,
        format_func=str,
        on_change=clear_marker_results,
        help="Each selected cluster is compared with all other cells.",
    )
    excluded_gene_text = st.text_input(
        "Exclude genes",
        key="excluded_gene_text",
        on_change=clear_marker_results,
        help="Comma-separated exact gene names.",
    )
    excluded_prefix_text = st.text_input(
        "Exclude gene prefixes",
        key="excluded_prefix_text",
        on_change=clear_marker_results,
        help="Comma-separated prefixes, such as MT-, RPL, RPS.",
    )
    excluded_genes = [
        value.strip() for value in excluded_gene_text.split(",") if value.strip()
    ]
    excluded_prefixes = [
        value.strip() for value in excluded_prefix_text.split(",") if value.strip()
    ]

    min_pct = st.slider(
        "Minimum fraction expressing gene",
        key="min_pct",
        on_change=mark_filter_preset_custom,
        min_value=0.0,
        max_value=1.0,
        step=0.05,
    )

    min_cells_expressing = st.number_input(
        "Minimum target-cluster cells expressing gene",
        key="min_cells_expressing",
        on_change=clear_marker_results,
        min_value=0,
        step=1,
        help=(
            "Require a marker to be detected in at least this many cells "
            "inside its target cluster."
        ),
    )

    min_cluster_mean = st.number_input(
        "Minimum target-cluster mean expression",
        key="min_cluster_mean",
        on_change=clear_marker_results,
        min_value=0.0,
        step=0.1,
        format="%.2f",
        help=(
            "Require a marker's mean expression inside its target cluster "
            "to meet this threshold on the input matrix's existing scale."
        ),
    )

    min_mean_difference = st.number_input(
        "Minimum mean-expression difference",
        key="min_mean_difference",
        on_change=clear_marker_results,
        min_value=0.0,
        step=0.1,
        format="%.2f",
        help=(
            "Require target-cluster mean expression minus reference mean "
            "expression to meet this threshold on the input matrix's scale."
        ),
    )

    limit_other_mean = st.checkbox(
        "Limit outside-cluster mean expression",
        key="limit_other_mean",
        on_change=clear_marker_results,
        help="Enable an absolute upper limit for reference mean expression.",
    )
    max_other_mean = st.number_input(
        "Maximum outside-cluster mean expression",
        key="max_other_mean",
        on_change=clear_marker_results,
        min_value=0.0,
        step=0.1,
        format="%.2f",
        disabled=not limit_other_mean,
        help=(
            "Exclude genes whose reference-population mean exceeds this "
            "value on the input matrix's existing scale."
        ),
    )

    limit_cells_expressing_out = st.checkbox(
        "Limit outside-cluster cells expressing gene",
        key="limit_cells_expressing_out",
        on_change=clear_marker_results,
        help="Enable an absolute upper limit for reference expressing cells.",
    )
    max_cells_expressing_out = st.number_input(
        "Maximum outside-cluster cells expressing gene",
        key="max_cells_expressing_out",
        on_change=clear_marker_results,
        min_value=0,
        step=1,
        disabled=not limit_cells_expressing_out,
        help=(
            "Exclude genes detected in more than this many cells outside "
            "their target cluster."
        ),
    )

    max_pct_out = st.slider(
        "Maximum outside-cluster fraction expressing gene",
        key="max_pct_out",
        on_change=mark_filter_preset_custom,
        min_value=0.0,
        max_value=1.0,
        step=0.05,
        help="Maximum pct_out allowed for a marker.",
    )

    min_log2fc = st.number_input(
        "Minimum log2 fold change",
        key="min_log2fc",
        on_change=mark_filter_preset_custom,
        min_value=0.0,
        step=0.1,
        format="%.2f",
    )

    min_pct_difference = st.slider(
        "Minimum expression-fraction difference",
        key="min_pct_difference",
        on_change=mark_filter_preset_custom,
        min_value=0.0,
        max_value=1.0,
        step=0.05,
        help="Minimum pct_in minus pct_out required for a marker.",
    )

    max_p_adj = st.number_input(
        "Maximum adjusted p-value",
        key="max_p_adj",
        on_change=mark_filter_preset_custom,
        min_value=0.0,
        max_value=1.0,
        step=0.01,
        format="%.3f",
        help=(
            "Use 0.05 to keep markers with "
            "Benjamini-Hochberg adjusted p-values "
            "at or below 0.05."
        ),
    )

    if analysis_engine == "native":
        pseudocount = st.number_input(
            "Pseudocount",
            key="pseudocount",
            on_change=clear_marker_results,
            min_value=0.0001,
            step=0.1,
            format="%.4f",
        )
    else:
        pseudocount = 0.1
        st.caption(
            "Scanpy calculates its own approximate log2 fold changes."
        )

metric_columns = st.columns(3)

if analysis_engine == "scanpy":
    metric_columns[0].metric("Cells", adata.n_obs)
    metric_columns[1].metric(
        "Genes", adata.raw.n_vars if use_raw else adata.n_vars
    )
    metric_columns[2].metric(
        "Clusters",
        adata.obs[cluster_column].nunique(),
    )
else:
    metric_columns[0].metric("Cells", len(expression))
    metric_columns[1].metric("Columns", len(expression.columns))
    metric_columns[2].metric(
        "Clusters",
        expression[cluster_column].nunique(),
    )

cluster_labels = (
    adata.obs[cluster_column]
    if analysis_engine == "scanpy"
    else expression[cluster_column]
)
cluster_summary = summarize_clusters(cluster_labels)
with st.expander("Cluster sizes"):
    st.dataframe(cluster_summary, hide_index=True, width="stretch")
    st.download_button(
        "Download cluster summary as CSV",
        data=cluster_summary.to_csv(index=False).encode("utf-8"),
        file_name="cluster_summary.csv",
        mime="text/csv",
    )
    small_clusters = cluster_summary.loc[cluster_summary["cells"] < 10, "cluster"]
    if not small_clusters.empty:
        st.warning(
            "Clusters with fewer than 10 cells may produce unstable marker "
            "statistics: " + ", ".join(map(str, small_clusters))
        )

if st.button("Find marker genes", type="primary"):
    clear_marker_results()
    engine_display = analysis_engine.title()

    if analysis_engine == "scanpy":
        cell_count = int(adata.n_obs)
        gene_count = int(adata.raw.n_vars if use_raw else adata.n_vars)
        cluster_count = int(adata.obs[cluster_column].nunique())
    else:
        cell_count = int(len(expression))
        gene_count = int(
            len(
                [
                    column
                    for column in expression.columns
                    if column not in {cluster_column, cell_column}
                ]
            )
        )
        cluster_count = int(expression[cluster_column].nunique())

    analysis_status = st.status(
        f"Preparing {engine_display} analysis...",
        expanded=True,
    )
    analysis_status.write(
        f"Input: {cell_count:,} cells, {gene_count:,} genes, "
        f"{cluster_count:,} clusters."
    )
    analysis_status.write(
        "Testing genes and ranking markers. "
        "Large datasets may take several minutes."
    )
    analysis_status.update(
        label=f"Running {engine_display} marker analysis...",
        state="running",
    )

    started_at = perf_counter()

    try:
        if not target_clusters:
            raise ValueError("Select at least one cluster to analyze.")
        if analysis_engine == "scanpy":
            markers = find_markers_scanpy(
                adata,
                layer=selected_layer,
                use_raw=use_raw,
                cluster_column=cluster_column,
                top_n=int(top_n),
                min_pct=float(min_pct),
                min_cells_expressing=int(min_cells_expressing),
                min_cluster_mean=float(min_cluster_mean),
                min_mean_difference=float(min_mean_difference),
                max_other_mean=(
                    float(max_other_mean) if limit_other_mean else None
                ),
                max_cells_expressing_out=(
                    int(max_cells_expressing_out)
                    if limit_cells_expressing_out else None
                ),
                max_pct_out=float(max_pct_out),
                rank_by=rank_by,
                min_pct_difference=float(min_pct_difference),
                min_log2fc=float(min_log2fc),
                max_p_adj=float(max_p_adj),
                target_clusters=target_clusters,
                excluded_genes=excluded_genes,
                excluded_prefixes=excluded_prefixes,
                min_cluster_size=int(min_cluster_size),
            )
        else:
            markers = find_markers(
                expression,
                cluster_column=cluster_column,
                cell_column=cell_column,
                top_n=int(top_n),
                pseudocount=float(pseudocount),
                min_pct=float(min_pct),
                min_cells_expressing=int(min_cells_expressing),
                min_cluster_mean=float(min_cluster_mean),
                min_mean_difference=float(min_mean_difference),
                max_other_mean=(
                    float(max_other_mean) if limit_other_mean else None
                ),
                max_cells_expressing_out=(
                    int(max_cells_expressing_out)
                    if limit_cells_expressing_out else None
                ),
                max_pct_out=float(max_pct_out),
                rank_by=rank_by,
                min_pct_difference=float(min_pct_difference),
                min_log2fc=float(min_log2fc),
                max_p_adj=float(max_p_adj),
                target_clusters=target_clusters,
                excluded_genes=excluded_genes,
                excluded_prefixes=excluded_prefixes,
                min_cluster_size=int(min_cluster_size),
            )
    except ValueError as error:
        elapsed = perf_counter() - started_at
        analysis_status.update(
            label=f"Analysis failed after {elapsed:.1f} seconds.",
            state="error",
            expanded=True,
        )
        st.error(str(error))
    else:
        elapsed = perf_counter() - started_at
        st.session_state["marker_results"] = markers
        st.session_state["analysis_settings"] = build_settings_document({
            "input_file": Path(file_name).name,
            "example_data": bool(use_example_data),
            "engine": analysis_engine,
            "expression_source": (
                "CSV" if file_suffix == ".csv"
                else "AnnData.raw.X" if use_raw
                else "AnnData.layers" if selected_layer is not None
                else "AnnData.X"
            ),
            "layer": selected_layer,
            "use_raw": bool(use_raw),
            "cluster_column": cluster_column,
            "cell_column": cell_column if file_suffix == ".csv" else None,
            "cell_id_source": (
                cell_column if file_suffix == ".csv" else "AnnData.obs_names"
            ),
            "top_n": int(top_n),
            "filter_preset": filter_preset,
            "rank_by": rank_by,
            "min_pct": float(min_pct),
            "min_cells_expressing": int(min_cells_expressing),
            "min_cluster_mean": float(min_cluster_mean),
            "min_mean_difference": float(min_mean_difference),
            "max_other_mean": (
                float(max_other_mean) if limit_other_mean else None
            ),
            "max_cells_expressing_out": (
                int(max_cells_expressing_out)
                if limit_cells_expressing_out else None
            ),
            "max_pct_out": float(max_pct_out),
            "min_pct_difference": float(min_pct_difference),
            "min_log2fc": float(min_log2fc),
            "max_p_adj": float(max_p_adj),
            "pseudocount": (
                float(pseudocount) if analysis_engine == "native" else None
            ),
            "cells": cell_count,
            "genes": gene_count,
            "clusters": cluster_count,
            "target_clusters": [str(cluster) for cluster in target_clusters],
            "min_cluster_size": int(min_cluster_size),
            "excluded_genes": excluded_genes,
            "excluded_prefixes": excluded_prefixes,
            "marker_rows": int(len(markers)),
        })
        saved_settings = st.session_state["analysis_settings"]
        values = {field.name: saved_settings["settings"][field.name]
                  for field in fields(AnalysisConfig)
                  if field.name in saved_settings["settings"]}
        if values.get("pseudocount") is None:
            values["pseudocount"] = 0.1
        for name in ("target_clusters", "excluded_genes", "excluded_prefixes"):
            values[name] = tuple(values.get(name) or ())
        replay_config = AnalysisConfig(**values)
        saved_settings["analysis_config"] = replay_config.to_dict()
        saved_settings["provenance"] = build_provenance(
            replay_config, resolved_engine=analysis_engine,
            input_kind=file_suffix.lstrip("."),
            input_sha256=sha256(file_contents).hexdigest(),
        )
        analysis_status.write(
            f"Produced {len(markers):,} marker rows after filtering."
        )
        analysis_status.update(
            label=f"Analysis complete in {elapsed:.1f} seconds.",
            state="complete",
            expanded=False,
        )

if "marker_results" in st.session_state:
    markers = st.session_state["marker_results"]
    expression_summary_for_bundle = None

    st.subheader("Marker-gene results")
    result_csv = markers.to_csv(index=False).encode("utf-8")
    if "analysis_settings" in st.session_state:
        st.download_button(
            "Download marker report", marker_report(markers, st.session_state["analysis_settings"], result_csv),
            "marker-report.html", "text/html",
        )
        settings_json = (
            json.dumps(
                st.session_state["analysis_settings"],
                indent=2,
                ensure_ascii=False,
                allow_nan=False,
            ) + "\n"
        ).encode("utf-8")
        st.download_button(
            "Download analysis settings as JSON",
            data=settings_json,
            file_name="analysis_settings.json",
            mime="application/json",
            key="analysis_settings_download",
        )
        from marker_gene_finder._project_view import save_controls

        save_controls(settings_json, result_csv)

    if markers.empty:
        st.warning(
            "No genes passed the selected filtering settings."
        )
    else:
        st.dataframe(
            markers,
            hide_index=True,
            width="stretch",
        )

        st.subheader("Marker visualization")
        chart_cluster = st.selectbox(
            "Cluster to visualize",
            options=sorted(markers["cluster"].unique().tolist(), key=str),
            format_func=str,
        )
        chart_data = (
            markers.loc[
                markers["cluster"] == chart_cluster,
                ["gene", "log2FC"],
            ]
            .sort_values(
                ["log2FC", "gene"],
                ascending=[False, True],
            )
            .head(20)
            .copy()
        )
        engine_name = (
            "Scanpy" if analysis_engine == "scanpy" else "Native"
        )
        st.caption(
            f"{engine_name} engine · Cluster {chart_cluster} · "
            f"{len(chart_data)} markers shown. "
            "Shows up to 20 markers from the filtered results. "
            "Bar length represents log2 fold change, not statistical significance."
        )
        st.bar_chart(
            chart_data,
            x="gene",
            y="log2FC",
            horizontal=True,
            x_label="Gene",
            y_label="log2 fold change",
            color="#2b6ca3",
            height=max(300, 28 * len(chart_data) + 80),
        )

        st.subheader("Expression dot plot")
        available_genes = list(dict.fromkeys(markers["gene"].tolist()))
        dot_genes = st.multiselect(
            "Genes to compare",
            options=available_genes,
            default=available_genes[:10],
            max_selections=20,
            help="Choose up to 20 genes from the marker results.",
        )
        if not dot_genes:
            st.info("Select at least one gene to display the expression plots.")
        else:
            try:
                if analysis_engine == "scanpy":
                    dot_data = summarize_expression(
                        adata,
                        dot_genes,
                        cluster_column=cluster_column,
                        layer=selected_layer,
                        use_raw=use_raw,
                    )
                else:
                    dot_data = summarize_expression(
                        expression,
                        dot_genes,
                        cluster_column=cluster_column,
                    )
            except (ValueError, KeyError) as error:
                st.error(f"Could not create expression plots: {error}")
            else:
                dot_data["cluster"] = dot_data["cluster"].astype(str)
                cluster_order = dot_data["cluster"].drop_duplicates().tolist()
                source_name = (
                    "CSV expression" if file_suffix == ".csv"
                    else "AnnData.raw" if use_raw
                    else f"Layer: {selected_layer}" if selected_layer is not None
                    else "AnnData.X"
                )
                st.caption(
                    f"{engine_name} engine · {source_name}. "
                    "Dot area shows the percentage of cells with expression > 0. "
                    "Color shows mean expression across all cells in each cluster, "
                    "including zeros, on the selected matrix's existing scale. "
                    "A missing dot means 0% expressing."
                )
                st.vega_lite_chart(
                    dot_data,
                    spec={
                        "mark": {"type": "circle", "opacity": 1},
                        "height": max(300, 30 * len(cluster_order)),
                        "encoding": {
                            "x": {
                                "field": "gene",
                                "type": "nominal",
                                "sort": dot_genes,
                                "title": "Gene",
                                "axis": {"labelAngle": -45},
                            },
                            "y": {
                                "field": "cluster",
                                "type": "nominal",
                                "sort": cluster_order,
                                "title": "Cluster",
                            },
                            "size": {
                                "field": "fraction_expressing",
                                "type": "quantitative",
                                "title": "Cells expressing",
                                "scale": {
                                    "type": "linear",
                                    "domain": [0, 1],
                                    "range": [0, 450],
                                },
                                "legend": {
                                    "format": ".0%",
                                    "values": [0.25, 0.5, 0.75, 1],
                                    "orient": "bottom",
                                    "direction": "horizontal",
                                    "columns": 4,
                                },
                            },
                            "color": {
                                "field": "mean_expression",
                                "type": "quantitative",
                                "title": "Mean expression",
                                "scale": {"scheme": "blues", "zero": True},
                            },
                            "tooltip": [
                                {"field": "cluster", "type": "nominal"},
                                {"field": "gene", "type": "nominal"},
                                {
                                    "field": "mean_expression",
                                    "type": "quantitative",
                                    "format": ".3f",
                                },
                                {
                                    "field": "fraction_expressing",
                                    "type": "quantitative",
                                    "format": ".1%",
                                },
                            ],
                        },
                    },
                    use_container_width=True,
                )

                st.subheader("Expression heatmap")
                st.caption(
                    f"{engine_name} engine · {source_name}. "
                    "Color shows mean expression across all cells in each cluster, "
                    "including zeros. Values use the selected matrix's existing "
                    "scale without additional transformation or gene-wise scaling."
                )
                st.vega_lite_chart(
                    dot_data,
                    spec={
                        "mark": {
                            "type": "rect",
                            "stroke": "white",
                            "strokeWidth": 1,
                        },
                        "height": max(180, 30 * len(cluster_order)),
                        "encoding": {
                            "x": {
                                "field": "gene",
                                "type": "nominal",
                                "sort": dot_genes,
                                "title": "Gene",
                                "axis": {"labelAngle": -45},
                            },
                            "y": {
                                "field": "cluster",
                                "type": "nominal",
                                "sort": cluster_order,
                                "title": "Cluster",
                            },
                            "color": {
                                "field": "mean_expression",
                                "type": "quantitative",
                                "title": "Mean expression",
                                "scale": {"scheme": "blues", "zero": True},
                            },
                            "tooltip": [
                                {"field": "cluster", "type": "nominal"},
                                {"field": "gene", "type": "nominal"},
                                {
                                    "field": "mean_expression",
                                    "type": "quantitative",
                                    "format": ".3f",
                                },
                                {
                                    "field": "fraction_expressing",
                                    "type": "quantitative",
                                    "format": ".1%",
                                },
                            ],
                        },
                    },
                    use_container_width=True,
                )

                summary_csv = dot_data.to_csv(index=False).encode("utf-8")
                expression_summary_for_bundle = dot_data
                st.download_button(
                    "Download expression summary as CSV",
                    data=summary_csv,
                    file_name="expression_summary.csv",
                    mime="text/csv",
                    key="expression_summary_download",
                )
                st.caption(
                    "Exports the selected genes across all clusters. "
                    "fraction_expressing ranges from 0 to 1; "
                    "mean_expression includes cells with zero expression."
                )


        st.download_button(
            "Download results as CSV",
            data=result_csv,
            file_name="marker_gene_results.csv",
            mime="text/csv",
        )

        if "analysis_settings" in st.session_state:
            analysis_bundle = build_analysis_bundle(
                markers,
                st.session_state["analysis_settings"],
                expression_summary_for_bundle,
                cluster_summary,
            )
            st.download_button(
                "Download analysis bundle as ZIP",
                data=analysis_bundle,
                file_name="marker_gene_analysis.zip",
                mime="application/zip",
                key="analysis_bundle_download",
            )

st.caption(
    "This tool ranks markers using log2 fold change and reports "
    "engine-specific Wilcoxon p-values with "
    "Benjamini-Hochberg adjustment."
)
