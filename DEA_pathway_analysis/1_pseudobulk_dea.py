#!/usr/bin/env python3

from __future__ import annotations

import re
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy import sparse

pd.options.mode.string_storage = "python"
ad.settings.allow_write_nullable_strings = True

# Plot colours
BLUE = "#2166AC"
RED = "#D73027"
GREY = "#BDBDBD"

# mapping dict
map_category = {
    "CD4 T cell": "T cells",
    "CD8 T cell": "T cells",
    "Neuronal": "Neuronal",
    "Endothelial": "Endothelial",
    "Goblet": "Epithelial",
    "BEST4+ epithelial": "Epithelial",
    "CD8 T mem": "T cells",
    "cDC": "Myeloid",
    "Enterocyte": "Epithelial",
    "Pericyte": "Mesenchymal",
    "B cells": "B cells",
    "Plasma cells": "Plasma cells",
    "Enteroendocrine cell": "Epithelial",
    "ADAMDEC1+ stromal": "Mesenchymal",
    "NK T cell": "T cells",
    "NK cell": "T cells",
    "Macrophages": "Myeloid",
    "Mast cell": "Myeloid",
    "Mesenchymal": "Mesenchymal",
    "Monocytes": "Myeloid",
    "Myofibroblast": "Mesenchymal",
    "Paneth": "Epithelial",
    "Red blood cells": "Red blood cells",
    "Naïve CD8 T cell": "T cells",
    "Stem cell": "Epithelial",
    "NPY+ Stromal": "Mesenchymal",
    "Tfh": "T cells",
    "Transitional Stromal C3+": "Mesenchymal",
    "Tuft": "Epithelial",
}

map_curated = {
    "Activated CD4 T": "CD4 T cell",
    "Activated CD8 T": "CD8 T cell",
    "Adult Glia": "Neuronal",
    "arterial capillary": "Endothelial",
    "BEST2+ Goblet cell": "Goblet",
    "BEST4+ epithelial": "BEST4+ epithelial",
    "CD8 Tmem": "CD8 T mem",
    "cDC1": "cDC",
    "cDC2": "cDC",
    "Colonocyte": "Enterocyte",
    "Contractile pericyte (PLN+)": "Pericyte",
    "CX3CR1+ CD8 Tmem": "CD8 T mem",
    "Cycling B cell": "B cells",
    "cycling EC": "Endothelial",
    "Cycling plasma cell": "Plasma cells",
    "D cells (SST+)": "Enteroendocrine cell",
    "DZ GC cell": "B cells",
    "EC cells (TAC1+)": "Enteroendocrine cell",
    "EECs": "Enteroendocrine cell",
    "Enterocyte": "Enterocyte",
    "FCRL4+ Memory B": "B cells",
    "FDC": "ADAMDEC1+ stromal",
    "GC B cell": "B cells",
    "gdT": "NK T cell",
    "Goblet cell": "Goblet",
    "IgA plasma cell": "Plasma cells",
    "IgG plasma cell": "Plasma cells",
    "IgM plasma cell": "Plasma cells",
    "ILC3": "NK cell",
    "Immature B": "B cells",
    "L cells (PYY+)": "Enteroendocrine cell",
    "LEC1 (ACKR4+)": "Endothelial",
    "LEC3 (ADGRG3+)": "Endothelial",
    "LEC5 (CLDN11+)": "Endothelial",
    "LEC6 (ADAMTS4+)": "Endothelial",
    "Lymphoid DC": "cDC",
    "LYVE1+ Macrophage": "Macrophages",
    "LZ GC cell": "B cells",
    "Macrophages": "Macrophages",
    "MAIT cell": "CD8 T cell",
    "Mast cell": "Mast cell",
    "Mature arterial EC": "Endothelial",
    "Mature venous EC": "Endothelial",
    "Memory B": "B cells",
    "Mesothelium (PRG4+)": "Mesenchymal",
    "Microfold cell": "Enterocyte",
    "mLN Stroma (FMO2+)": "Mesenchymal",
    "mLTo": "Mesenchymal",
    "MMP9+ Inflammatory macrophage": "Macrophages",
    "Monocytes": "Monocytes",
    "myofibroblast": "Myofibroblast",
    "N cells (NTS+)": "Enteroendocrine cell",
    "Naive B": "B cells",
    "NK cell": "NK cell",
    "NK T cell": "NK T cell",
    "Paneth": "Paneth",
    "pDC": "cDC",
    "Pericyte": "Pericyte",
    "RBC": "Red blood cells",
    "SELL+ CD4 T": "CD4 T cell",
    "SELL+ CD8 T": "Naïve CD8 T cell",
    "STAT1+ Naive B": "B cells",
    "Stem cells": "Stem cell",
    "Stromal 1 (ADAMDEC1+)": "ADAMDEC1+ stromal",
    "Stromal 1 (CCL11+)": "ADAMDEC1+ stromal",
    "Stromal 2 (CH25H+)": "NPY+ Stromal",
    "Stromal 2 (NPY+)": "NPY+ Stromal",
    "Stromal 3 (C7+)": "ADAMDEC1+ stromal",
    "Stromal 4 (MMP1+)": "ADAMDEC1+ stromal",
    "T reticular": "ADAMDEC1+ stromal",
    "TA": "Stem cell",
    "Tfh": "Tfh",
    "Th1": "CD4 T cell",
    "Th17": "CD4 T cell",
    "Transitional Stromal 3 (C3+)": "Transitional Stromal C3+",
    "Treg": "CD4 T cell",
    "TRGV2 gdT": "NK T cell",
    "Tuft": "Tuft",
    "venous capillary": "Endothelial",
    "Fetal venous EC": "Endothelial",
    "TRGV4 gdT": "NK T cell",
    "TRGV5/7 gdT": "NK T cell",
    "myofibroblast (RSPO2+)": "Myofibroblast",
    "LEC4 (STAB2+)": "Endothelial",
    "LEC2 (MADCAM1+)": "Endothelial",
    "Progenitor (NEUROG3+)": "Enteroendocrine cell",
}


def add_sample_annotations(obs: pd.DataFrame) -> None:
    """Add the curated labels, broad categories and sample metadata."""
    obs["curated"] = obs["Integrated_05"].map(map_curated)
    obs["category"] = obs["curated"].map(map_category)

    sample_ids = obs["sample_id"].astype("string")
    if "diagnosis" not in obs.columns:
        is_crohns = sample_ids.str.contains("crohns", case=False, regex=False, na=False)
        obs["diagnosis"] = pd.Categorical(
            np.where(is_crohns, "Crohn's disease", "Normal"),
            categories=["Normal", "Crohn's disease"],
        )

    is_parse = sample_ids.str.contains(".h5ad", regex=False, na=False)
    obs["platform"] = pd.Categorical(
        np.where(is_parse, "Parse", "10X"),
        categories=["10X", "Parse"],
    )


def safe_filename(value: str) -> str:
    """Convert a cell-type name into a safe filename."""
    cleaned = re.sub(
        r"[^A-Za-z0-9._-]+",
        "_",
        str(value),
    ).strip("_")

    return cleaned or "cell_type"


def make_unique_filenames(values: list[str]) -> dict[str, str]:
    """Create unique filenames if two labels produce the same safe name."""
    output = {}
    used = set()

    for value in values:
        base = safe_filename(value)
        candidate = base
        suffix = 2

        while candidate in used:
            candidate = f"{base}_{suffix}"
            suffix += 1

        output[value] = candidate
        used.add(candidate)

    return output


def shared_gene_mask(var: pd.DataFrame) -> np.ndarray:
    """Select features annotated with the same Ensembl ID by both platforms."""
    if not var.index.is_unique:
        raise ValueError("Source Ensembl gene IDs must be unique.")

    ten_x_ids = var["gene_ids"].astype("string")
    parse_ids = var["gene_id"].astype("string")
    shared = (ten_x_ids.notna() & parse_ids.notna()).to_numpy(dtype=bool)
    if not shared.any():
        raise ValueError("No genes have Ensembl IDs in both platform annotations.")

    ensembl_ids = var.index[shared]
    if (
        not ensembl_ids.str.fullmatch(r"ENSG\d{11}").all()
        or not np.array_equal(ten_x_ids[shared].to_numpy(), ensembl_ids.to_numpy())
        or not np.array_equal(parse_ids[shared].to_numpy(), ensembl_ids.to_numpy())
    ):
        raise ValueError(
            "Shared platform gene IDs do not agree with the source Ensembl index.",
        )
    return shared


def read_shared_count_anndata(
    annotation_path: Path,
    count_path: Path,
    gene_dictionary_path: Path,
) -> ad.AnnData:
    """Filter and curate confident cells, then join their shared-gene counts."""
    with h5py.File(annotation_path, "r") as annotation:
        obs = ad.io.read_elem(annotation["obs"])
        if "high_confidence" not in obs or not pd.api.types.is_bool_dtype(
            obs["high_confidence"]
        ):
            raise ValueError(
                "The annotation H5AD must contain a boolean obs['high_confidence'] column.",
            )
        keep = obs["high_confidence"].to_numpy(dtype=bool, na_value=False)
        obs = obs.loc[keep].copy()
        if obs.empty:
            raise ValueError(
                "No high-confidence predictions remain for pseudobulk DEA."
            )
        obsm = {}
        for key, element in annotation["obsm"].items():
            values = ad.io.read_elem(element)
            obsm[key] = (
                values.iloc[keep] if isinstance(values, pd.DataFrame) else values[keep]
            )
    print(f"Retained {len(obs):,} of {len(keep):,} high-confidence cells.", flush=True)
    add_sample_annotations(obs)

    with h5py.File(count_path, "r") as source:
        source_obs = source["obs"]
        source_cells = pd.Index(ad.io.read_elem(source_obs[source_obs.attrs["_index"]]))
        if not source_cells.is_unique or not obs.index.is_unique:
            raise ValueError("Cell IDs must be unique in both input objects.")

        rows = source_cells.get_indexer(obs.index)
        if (rows < 0).any():
            missing = obs.index[rows < 0]
            raise ValueError(
                f"{len(missing):,} annotated cells are missing from the source: {missing[:5].tolist()}",
            )

        source_var = ad.io.read_elem(source["var"])
        shared = shared_gene_mask(source_var)
        var = source_var.loc[shared].copy()
        print(
            f"Reading raw counts for {len(obs):,} cells and {len(var):,} shared genes.",
            flush=True,
        )

        counts = ad.io.sparse_dataset(source["layers/counts"])
        keep_rows = np.zeros(len(source_cells), dtype=bool)
        keep_rows[rows] = True
        blocks = []
        for start in range(0, len(source_cells), 4096):
            stop = min(start + 4096, len(source_cells))
            block_rows = keep_rows[start:stop]
            if block_rows.any():
                block = counts[start:stop, :][block_rows, :][:, shared]
                values = block.data
                if (
                    not np.isfinite(values).all()
                    or (values < 0).any()
                    or (values > np.iinfo(np.int32).max).any()
                    or not np.equal(values, np.rint(values)).all()
                ):
                    raise ValueError(
                        "Expected non-negative integer raw counts in layers['counts'].",
                    )
                blocks.append(block.astype(np.int32, copy=False))
        matrix = sparse.vstack(blocks, format="csr")
        del blocks

    # The streamed rows follow source order. Restore the transferred annotation order.
    row_order = np.searchsorted(np.flatnonzero(keep_rows), rows)
    if not np.array_equal(row_order, np.arange(len(rows))):
        matrix = matrix[row_order, :]

    lookup = (
        pd.read_csv(
            gene_dictionary_path,
            sep="\t",
            usecols=["Gene stable ID", "Gene name"],
            dtype="string",
        )
        .dropna()
        .drop_duplicates()
    )
    symbols = lookup.set_index("Gene stable ID", verify_integrity=True)["Gene name"]
    var["gene_name"] = symbols.reindex(var.index).array

    adata = ad.AnnData(X=matrix, obs=obs, var=var, obsm=obsm)
    adata.uns["feature_harmonisation"] = {
        "annotation_path": str(annotation_path),
        "count_path": str(count_path),
        "count_source": "layers/counts",
        "count_storage": "X",
        "cell_filter": "obs['high_confidence']",
        "feature_selection": "shared by 10X and Parse annotation, one column per Ensembl ID",
        "n_source_features": len(source_var),
        "n_shared_features": adata.n_vars,
    }
    return adata


def write_shared_count_anndata(adata: ad.AnnData, output_path: Path) -> None:
    """Write the curated cells and shared counts for reuse across cell types."""
    with TemporaryDirectory(
        dir=output_path.parent,
        prefix=".shared_counts-",
    ) as work_dir:
        temporary_path = Path(work_dir) / output_path.name
        adata.write_h5ad(temporary_path, compression="gzip")
        temporary_path.replace(output_path)
    print(
        f"Wrote {adata.n_obs:,} cells × {adata.n_vars:,} shared genes to {output_path}",
        flush=True,
    )


def choose_contrast(
    diagnosis_levels: list[str],
    case_group: str | None,
    reference_group: str | None,
) -> tuple[str, str]:
    """Validate or automatically identify the diagnosis contrast."""
    if (case_group is None) != (reference_group is None):
        raise ValueError(
            "Set both case_group and reference_group, or leave both as None.",
        )

    if case_group is not None and reference_group is not None:
        if case_group not in diagnosis_levels:
            raise ValueError(
                f"Case {case_group!r} is absent. "
                f"Available diagnoses: {diagnosis_levels}",
            )

        if reference_group not in diagnosis_levels:
            raise ValueError(
                f"Reference {reference_group!r} is absent. "
                f"Available diagnoses: {diagnosis_levels}",
            )

        if case_group == reference_group:
            raise ValueError("case_group and reference_group must differ.")

        return case_group, reference_group

    if len(diagnosis_levels) != 2:
        raise ValueError(
            "Automatic contrast selection requires exactly two "
            f"diagnoses. Found: {diagnosis_levels}",
        )

    reference_pattern = re.compile(
        r"normal|healthy|control|^hc$",
        re.IGNORECASE,
    )

    reference_matches = [
        diagnosis
        for diagnosis in diagnosis_levels
        if reference_pattern.search(diagnosis)
    ]

    if len(reference_matches) != 1:
        raise ValueError(
            "Could not identify the reference diagnosis automatically. "
            f"Available diagnoses: {diagnosis_levels}. "
            "Set case_group and reference_group in main().",
        )

    reference_group = reference_matches[0]
    case_group = next(
        diagnosis for diagnosis in diagnosis_levels if diagnosis != reference_group
    )

    return case_group, reference_group


def aggregate_counts_by_sample(
    cell_counts: object,
    sample_ids: pd.Series,
    gene_ids: pd.Index,
) -> pd.DataFrame:
    """Sum cell-by-gene counts into sample-by-gene counts."""
    samples = sorted(sample_ids.astype(str).unique().tolist())

    sample_to_position = {sample: position for position, sample in enumerate(samples)}

    sample_codes = (
        sample_ids.astype(str).map(sample_to_position).to_numpy(dtype=np.int64)
    )

    aggregation_matrix = sparse.csr_matrix(
        (
            np.ones(len(sample_codes), dtype=np.int64),
            (
                sample_codes,
                np.arange(
                    len(sample_codes),
                    dtype=np.int64,
                ),
            ),
        ),
        shape=(len(samples), len(sample_codes)),
    )

    pseudobulk = aggregation_matrix @ cell_counts

    if sparse.issparse(pseudobulk):
        pseudobulk = pseudobulk.toarray()

    pseudobulk = np.asarray(pseudobulk)

    return pd.DataFrame(
        np.rint(pseudobulk).astype(np.int64),
        index=pd.Index(samples, name="sample_id"),
        columns=gene_ids,
    )


def classify_genes(
    results: pd.DataFrame,
    q_threshold: float,
    log2fc_threshold: float,
) -> pd.Series:
    """Classify genes according to the requested thresholds."""
    significant = results["q_value"].lt(q_threshold)

    downregulated = significant & results["log2FC"].lt(-log2fc_threshold)

    upregulated = significant & results["log2FC"].gt(log2fc_threshold)

    return pd.Series(
        np.select(
            [downregulated, upregulated],
            ["Down", "Up"],
            default="Not significant",
        ),
        index=results.index,
        dtype="string",
    )


def calculate_minus_log10_q(
    q_values: pd.Series,
) -> np.ndarray:
    """
    Convert q-values to -log10(q).

    Genes with missing q-values from independent filtering are treated as
    non-significant and plotted at zero.
    """
    values = q_values.fillna(1.0).clip(
        lower=np.finfo(float).tiny,
        upper=1.0,
    )

    return -np.log10(values.to_numpy(dtype=float))


def save_cell_type_volcano(
    results: pd.DataFrame,
    cell_type: str,
    case_group: str,
    reference_group: str,
    q_threshold: float,
    log2fc_threshold: float,
    output_prefix: Path,
) -> None:
    """Save one volcano plot for one cell type."""
    y_values = calculate_minus_log10_q(results["q_value"])

    fig, ax = plt.subplots(figsize=(7, 6))

    plot_groups = [
        ("Not significant", GREY),
        ("Down", BLUE),
        ("Up", RED),
    ]

    for label, colour in plot_groups:
        mask = results["significance"].eq(label).to_numpy()

        ax.scatter(
            results.loc[mask, "log2FC"],
            y_values[mask],
            s=10,
            alpha=0.65,
            color=colour,
            edgecolors="none",
            label=f"{label} (n={mask.sum():,})",
            rasterized=True,
        )

    ax.axvline(
        -log2fc_threshold,
        color="black",
        linestyle="--",
        linewidth=0.8,
    )

    ax.axvline(
        log2fc_threshold,
        color="black",
        linestyle="--",
        linewidth=0.8,
    )

    ax.axhline(
        -np.log10(q_threshold),
        color="black",
        linestyle="--",
        linewidth=0.8,
    )

    ax.set_title(
        cell_type,
        fontweight="bold",
    )

    ax.set_xlabel(f"log2FC ({case_group} / {reference_group})")

    ax.set_ylabel(r"$-\log_{10}(q)$")

    ax.legend(
        frameon=False,
        fontsize=8,
    )

    fig.tight_layout()

    fig.savefig(
        output_prefix.with_suffix(".pdf"),
        bbox_inches="tight",
    )

    fig.savefig(
        output_prefix.with_suffix(".png"),
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


def save_combined_volcano(
    results: pd.DataFrame,
    case_group: str,
    reference_group: str,
    q_threshold: float,
    log2fc_threshold: float,
    output_prefix: Path,
) -> None:
    """
    Save the combined volcano plot.

    Significant genes are coloured by cell type. All other genes are grey.
    """
    y_values = calculate_minus_log10_q(results["q_value"])

    fig, ax = plt.subplots(figsize=(11, 7))

    nonsignificant = results["significance"].eq("Not significant").to_numpy()

    ax.scatter(
        results.loc[nonsignificant, "log2FC"],
        y_values[nonsignificant],
        s=6,
        alpha=0.35,
        color=GREY,
        edgecolors="none",
        label="Not significant",
        rasterized=True,
    )

    cell_types = sorted(results["cell_type"].unique().tolist())

    if len(cell_types) <= 20:
        colour_map = plt.colormaps["tab20"].resampled(max(len(cell_types), 1))
    else:
        colour_map = plt.colormaps["turbo"].resampled(len(cell_types))

    for index, cell_type in enumerate(cell_types):
        significant = (
            results["cell_type"].eq(cell_type)
            & results["significance"].ne("Not significant")
        ).to_numpy()

        if not significant.any():
            continue

        ax.scatter(
            results.loc[significant, "log2FC"],
            y_values[significant],
            s=9,
            alpha=0.75,
            color=[colour_map(index)],
            edgecolors="none",
            label=(f"{cell_type} (n={significant.sum():,})"),
            rasterized=True,
        )

    ax.axvline(
        -log2fc_threshold,
        color="black",
        linestyle="--",
        linewidth=0.8,
    )

    ax.axvline(
        log2fc_threshold,
        color="black",
        linestyle="--",
        linewidth=0.8,
    )

    ax.axhline(
        -np.log10(q_threshold),
        color="black",
        linestyle="--",
        linewidth=0.8,
    )

    ax.set_title(
        "Differential expression across cell types",
        fontweight="bold",
    )

    ax.set_xlabel(f"log2FC ({case_group} / {reference_group})")

    ax.set_ylabel(r"$-\log_{10}(q)$")

    ax.legend(
        title="Significant cell type",
        frameon=False,
        fontsize=7,
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
    )

    fig.tight_layout()

    fig.savefig(
        output_prefix.with_suffix(".pdf"),
        bbox_inches="tight",
    )

    fig.savefig(
        output_prefix.with_suffix(".png"),
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


def main() -> int:
    analysis_dir = Path.home() / "project-area/data/crohns_scrnaseq/10c_14n_analysis"
    adata_path = (
        analysis_dir
        / "scvi_label_transfer"
        / "combined"
        / "annotation_quality"
        / "query_annotation_quality.h5ad"
    )
    count_path = analysis_dir / "scanpy" / "adata_umap.h5ad"
    gene_dictionary_path = analysis_dir / "scvi_tools_10x_old" / "ensembl_dict.tsv"
    output_dir = analysis_dir / "pseudobulk_dea"
    shared_h5ad_path = output_dir / "adata_final_curated.h5ad"

    # AnnData metadata columns.
    cell_type_column = "curated"

    sample_column = "sample_id"

    diagnosis_column = "diagnosis"

    # Set these to exact values from adata.obs["diagnosis"].
    case_group = "Crohn's disease"
    reference_group = "Normal"

    # Filtering and significance settings.
    min_cells_per_sample = 10

    min_replicates_per_group = 2

    min_total_gene_count = 10

    q_threshold = 0.05

    log2fc_threshold = 1.0

    # PyDESeq2 settings.
    n_cpus = 4

    quiet = False

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    if min_cells_per_sample < 1:
        raise ValueError("min_cells_per_sample must be at least 1.")

    if min_replicates_per_group < 2:
        raise ValueError("min_replicates_per_group must be at least 2.")

    if not 0 < q_threshold < 1:
        raise ValueError("q_threshold must lie between 0 and 1.")

    if log2fc_threshold < 0:
        raise ValueError("log2fc_threshold must be non-negative.")

    adata = read_shared_count_anndata(adata_path, count_path, gene_dictionary_path)
    counts = adata.X
    gene_ids = adata.var_names
    gene_symbols = adata.var["gene_name"]
    write_shared_count_anndata(adata, shared_h5ad_path)

    platform_column = "platform"

    required_columns = [
        cell_type_column,
        sample_column,
        diagnosis_column,
        platform_column,
    ]

    missing_columns = [column for column in required_columns if column not in adata.obs]

    if missing_columns:
        raise KeyError(
            f"Missing adata.obs columns: {missing_columns}. "
            f"Available columns: {adata.obs.columns.tolist()}",
        )

    metadata = adata.obs[required_columns].copy()

    for column in required_columns:
        metadata[column] = metadata[column].astype("string").str.strip()

    # Remove cells with incomplete metadata.
    valid_metadata = metadata.notna().all(axis=1) & metadata.ne("").all(axis=1)
    valid_metadata &= metadata[cell_type_column].ne("low_conf").fillna(False)

    if (~valid_metadata).any():
        print(
            f"Excluding {(~valid_metadata).sum():,} cells with incomplete metadata or low_conf labels from DEA.",
        )
        counts = counts[valid_metadata.to_numpy(dtype=bool), :]
        metadata = metadata.loc[valid_metadata].copy()

    # Confirm that each donor has exactly one diagnosis.
    diagnoses_per_sample = metadata.groupby(
        sample_column,
        observed=True,
    )[diagnosis_column].nunique()

    invalid_samples = diagnoses_per_sample.index[diagnoses_per_sample.ne(1)].tolist()

    if invalid_samples:
        raise ValueError(
            "Each sample must have exactly one diagnosis. "
            f"Invalid samples: {invalid_samples}",
        )

    diagnosis_levels = sorted(metadata[diagnosis_column].unique().tolist())

    print(f"Diagnosis levels: {diagnosis_levels}")

    case_group, reference_group = choose_contrast(
        diagnosis_levels=diagnosis_levels,
        case_group=case_group,
        reference_group=reference_group,
    )

    print(f"Testing {case_group!r} versus {reference_group!r}.")

    print(f"Positive log2FC means higher expression in {case_group!r}.")

    # Keep only the selected diagnosis contrast.
    contrast_mask = metadata[diagnosis_column].isin(
        [
            reference_group,
            case_group,
        ],
    )

    if not contrast_mask.all():
        counts = counts[contrast_mask.to_numpy(dtype=bool), :]
        metadata = metadata.loc[contrast_mask].copy()

    cell_types = sorted(metadata[cell_type_column].unique().tolist())

    safe_cell_type_names = make_unique_filenames(cell_types)

    inference = DefaultInference(n_cpus=n_cpus)

    all_results = []

    skipped_cell_types = []

    # ================================================================
    # RUN ONE PSEUDOBULK DEA PER CELL TYPE
    # ================================================================

    for cell_type in cell_types:
        print(f"\nProcessing cell type: {cell_type}")

        cell_type_mask = metadata[cell_type_column].eq(cell_type)

        cell_positions = np.flatnonzero(cell_type_mask.to_numpy())

        cell_metadata = metadata.loc[cell_type_mask].copy()

        cell_counts = counts[
            cell_positions,
            :,
        ]

        # Count the number of cells from each donor.
        cells_per_sample = cell_metadata[sample_column].value_counts()

        retained_samples = cells_per_sample.index[
            cells_per_sample.ge(min_cells_per_sample)
        ]

        retain_cell_mask = cell_metadata[sample_column].isin(retained_samples)

        retained_positions = np.flatnonzero(retain_cell_mask.to_numpy())

        cell_metadata = cell_metadata.loc[retain_cell_mask].copy()

        cell_counts = cell_counts[
            retained_positions,
            :,
        ]

        def skip(reason: str) -> None:
            print(f"Skipping {cell_type}: {reason}")

            skipped_cell_types.append(
                {
                    "cell_type": cell_type,
                    "reason": reason,
                },
            )

        if cell_metadata.empty:
            skip("No sample met min_cells_per_sample.")
            continue

        sample_metadata = (
            cell_metadata[
                [
                    sample_column,
                    diagnosis_column,
                    platform_column,
                ]
            ]
            .drop_duplicates()
            .set_index(sample_column)
        )

        pseudobulk_counts = aggregate_counts_by_sample(
            cell_counts=cell_counts,
            sample_ids=cell_metadata[sample_column],
            gene_ids=gene_ids,
        )

        sample_metadata = sample_metadata.loc[pseudobulk_counts.index].copy()

        replicate_counts = sample_metadata[diagnosis_column].value_counts()

        case_replicates = int(
            replicate_counts.get(
                case_group,
                0,
            ),
        )

        reference_replicates = int(
            replicate_counts.get(
                reference_group,
                0,
            ),
        )

        print(
            "Retained biological samples: "
            f"{case_group}={case_replicates}, "
            f"{reference_group}={reference_replicates}",
        )

        if (
            min(
                case_replicates,
                reference_replicates,
            )
            < min_replicates_per_group
        ):
            skip(
                "Insufficient biological replicates: "
                f"{case_group}={case_replicates}, "
                f"{reference_group}={reference_replicates}",
            )
            continue

        # Remove genes with almost no pseudobulk counts.
        expressed_genes = pseudobulk_counts.sum(axis=0).ge(min_total_gene_count)

        pseudobulk_counts = pseudobulk_counts.loc[
            :,
            expressed_genes,
        ]

        if pseudobulk_counts.shape[1] == 0:
            skip("No genes passed the total-count filter.")
            continue

        # PyDESeq2 metadata.
        deseq_metadata = pd.DataFrame(
            {
                "platform": pd.Categorical(sample_metadata[platform_column]),
                "diagnosis": pd.Categorical(
                    sample_metadata[diagnosis_column],
                    categories=[
                        reference_group,
                        case_group,
                    ],
                ),
            },
            index=pseudobulk_counts.index,
        )

        try:
            dds = DeseqDataSet(
                counts=pseudobulk_counts,
                metadata=deseq_metadata,
                design="~platform + diagnosis",
                refit_cooks=True,
                inference=inference,
                quiet=quiet,
            )

            dds.deseq2()

            statistics = DeseqStats(
                dds,
                contrast=[
                    "diagnosis",
                    case_group,
                    reference_group,
                ],
                alpha=q_threshold,
                inference=inference,
                quiet=quiet,
            )

            statistics.summary()

        except Exception as error:
            skip(f"PyDESeq2 failed: {type(error).__name__}: {error}")
            continue

        results = statistics.results_df.copy()

        results.index.name = "feature_id"

        results = results.reset_index().rename(
            columns={
                "baseMean": "base_mean",
                "log2FoldChange": "log2FC",
                "lfcSE": "log2FC_SE",
                "stat": "wald_statistic",
                "pvalue": "p_value",
                "padj": "q_value",
            },
        )

        # Keep Ensembl IDs as feature identifiers and provide symbols for pathway analysis.
        results["gene_name"] = (
            results["feature_id"]
            .map(gene_symbols)
            .fillna(results["feature_id"])
            .astype("string")
        )

        results.insert(
            1,
            "cell_type",
            cell_type,
        )

        results.insert(
            2,
            "case",
            case_group,
        )

        results.insert(
            3,
            "reference",
            reference_group,
        )

        results.insert(
            4,
            "n_case_samples",
            case_replicates,
        )

        results.insert(
            5,
            "n_reference_samples",
            reference_replicates,
        )

        results["significance"] = classify_genes(
            results=results,
            q_threshold=q_threshold,
            log2fc_threshold=log2fc_threshold,
        )

        # Put key gene identifiers first.
        preferred_columns = [
            "feature_id",
            "gene_name",
            "cell_type",
            "case",
            "reference",
            "n_case_samples",
            "n_reference_samples",
            "base_mean",
            "log2FC",
            "log2FC_SE",
            "wald_statistic",
            "p_value",
            "q_value",
            "significance",
        ]

        remaining_columns = [
            column for column in results.columns if column not in preferred_columns
        ]

        results = results[preferred_columns + remaining_columns]

        results = results.sort_values(
            [
                "q_value",
                "p_value",
            ],
            na_position="last",
        ).reset_index(drop=True)

        safe_name = safe_cell_type_names[cell_type]

        results.to_csv(
            output_dir / f"{safe_name}_DEA.csv",
            index=False,
        )

        save_cell_type_volcano(
            results=results,
            cell_type=cell_type,
            case_group=case_group,
            reference_group=reference_group,
            q_threshold=q_threshold,
            log2fc_threshold=log2fc_threshold,
            output_prefix=(output_dir / f"{safe_name}_volcano"),
        )

        all_results.append(results)

    # Save information about analyses that could not be performed.
    if skipped_cell_types:
        pd.DataFrame(skipped_cell_types).to_csv(
            output_dir / "skipped_cell_types.csv",
            index=False,
        )

    if not all_results:
        raise RuntimeError(
            "No cell type produced DEA results. See skipped_cell_types.csv.",
        )

    # ================================================================
    # COMBINED RESULTS
    # ================================================================

    combined_results = pd.concat(
        all_results,
        ignore_index=True,
    )

    combined_results.to_csv(
        output_dir / "combined_DEA.csv",
        index=False,
    )

    save_combined_volcano(
        results=combined_results,
        case_group=case_group,
        reference_group=reference_group,
        q_threshold=q_threshold,
        log2fc_threshold=log2fc_threshold,
        output_prefix=(output_dir / "combined_volcano"),
    )

    settings = [
        f"input={adata_path}",
        f"count_input={count_path}",
        "counts_source=layers/counts",
        f"shared_h5ad={shared_h5ad_path}",
        f"n_shared_ensembl_genes={len(gene_ids)}",
        f"cell_type_column={cell_type_column}",
        f"sample_column={sample_column}",
        f"diagnosis_column={diagnosis_column}",
        f"case={case_group}",
        f"reference={reference_group}",
        f"min_cells_per_sample={min_cells_per_sample}",
        f"min_replicates_per_group={min_replicates_per_group}",
        f"min_total_gene_count={min_total_gene_count}",
        f"q_threshold={q_threshold}",
        f"log2fc_threshold={log2fc_threshold}",
        f"python={sys.version.replace(chr(10), ' ')}",
    ]

    (output_dir / "run_settings.txt").write_text(
        "\n".join(settings) + "\n",
        encoding="utf-8",
    )

    print(f"\nDEA complete. Results written to {output_dir}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
