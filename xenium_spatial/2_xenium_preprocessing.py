#!/usr/bin/env python3
"""
QC, normalise and concatenate exported Xenium tables for later annotation.

Reads tables only; never loads images, masks or transcript points. All panel
genes remain in the final object. HVG filtering affects embeddings only.
"""

from __future__ import annotations

import argparse
import gc
import gzip
import importlib.metadata
import json
import re
import sys
import traceback
import uuid
from datetime import datetime, timezone
from pathlib import Path

VERSION = "1.0.0"


def say(text):
    print(text, flush=True)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def libraries():
    global np, pd, sp, ad, sc, h5py
    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import scipy.sparse as sp


def discover(path):
    path = Path(path).expanduser().absolute()
    if (path / "tables" / "table").is_dir():
        return [path]
    require(path.is_dir(), f"SpatialData directory unavailable: {path}")
    result = sorted(
        p
        for p in path.glob("*.zarr")
        if (p / "tables" / "table").is_dir() and not p.name.startswith(".")
    )
    require(
        bool(result),
        f"No completed SpatialData stores with tables/table found: {path}",
    )
    return result


def valid_counts(matrix):
    require(sp.issparse(matrix), "Input counts must be sparse")
    for start in range(0, matrix.nnz, 1_000_000):
        values = matrix.data[start : start + 1_000_000]
        require(
            np.isfinite(values).all()
            and (values >= 0).all()
            and (values == np.floor(values)).all(),
            "Input must contain finite nonnegative INTEGER raw counts, including technical features",
        )
        require(
            not len(values) or values.max() <= np.iinfo(np.uint32).max,
            "Counts exceed uint32 storage",
        )


def row_totals(matrix):
    return np.asarray(matrix.sum(axis=1, dtype=np.float64)).ravel()


def load_table(path):
    # Avoid loading large prior DE tables and redundant Ranger embeddings from uns/obsm.
    import zarr
    from anndata.io import read_elem

    group = zarr.open_group(path, mode="r")
    require(
        "spatial" in group["obsm"],
        "SpatialData table has no native spatial coordinates",
    )
    return ad.AnnData(
        X=read_elem(group["X"]),
        obs=read_elem(group["obs"]),
        var=read_elem(group["var"]),
        obsm={"spatial": read_elem(group["obsm"]["spatial"])},
    )


def ratio_per_1000(numerator, denominator):
    result = np.full(len(denominator), np.nan)
    np.divide(1000 * numerator, denominator, out=result, where=denominator > 0)
    return result


def cell_qc(source, args, store):
    source.X = source.X.tocsr()
    source.X.sum_duplicates()
    source.X.eliminate_zeros()
    valid_counts(source.X)  # Validate controls before selecting gene features.
    require(
        "feature_types" in source.var and "gene_ids" in source.var,
        "Missing feature_types or gene_ids",
    )
    genes = source.var.feature_types.astype(str).eq("Gene Expression").to_numpy()
    require(genes.any(), "No Gene Expression features")
    require(
        source.var.loc[genes, "gene_ids"].astype(str).is_unique,
        "Duplicate stable gene IDs",
    )
    obs = source.obs.copy()
    require(
        "cell_id" in obs and "sample_id" in obs,
        "Input needs native cell_id and sample_id",
    )
    require(
        obs.cell_id.notna().all() and obs.sample_id.notna().all(),
        "Missing sample/cell identity",
    )
    require(
        obs.sample_id.nunique() == 1 and obs.cell_id.is_unique,
        "Each store must contain one sample and unique native cells",
    )
    sample = str(obs.sample_id.iloc[0])
    require(
        re.fullmatch(r"[A-Za-z0-9_.-]+", sample) is not None,
        f"Unsafe sample identifier: {sample}",
    )
    obs.index = pd.Index(
        [f"{sample}:proseg:{cell}" for cell in obs.cell_id.astype(str)],
        name="global_cell_id",
    )
    if "total_counts" in obs:
        obs["xenium_total_counts"] = obs.pop("total_counts")
    if "region" in obs:
        obs["source_region"] = obs.pop("region")
    if "cell_labels" in obs:
        obs["source_instance_id"] = obs.pop("cell_labels")
    obs["source_store"] = str(store)
    counts = source.X[:, genes].astype(np.uint32).tocsr()
    obs["total_counts"] = row_totals(counts).astype(np.int64)
    obs["n_genes_by_counts"] = counts.getnnz(axis=1).astype(np.int32)
    if "transcript_counts" in obs:
        require(
            np.array_equal(
                obs.transcript_counts.to_numpy(),
                obs.total_counts.to_numpy(),
            ),
            "Source transcript_counts differs from gene matrix",
        )
    if "xenium_total_counts" in obs:
        require(
            np.array_equal(obs.xenium_total_counts.to_numpy(), row_totals(source.X)),
            "Source total_counts differs from complete feature matrix",
        )
    mapping = {
        "Negative Control Probe": "control_probe_counts",
        "Negative Control Codeword": "control_codeword_counts",
        "Genomic Control": "genomic_control_counts",
        "Unassigned Codeword": "unassigned_codeword_counts",
        "Deprecated Codeword": "deprecated_codeword_counts",
    }
    for kind, column in mapping.items():
        mask = source.var.feature_types.astype(str).eq(kind).to_numpy()
        values = row_totals(source.X[:, mask]).astype(np.int64)
        if column in obs:
            require(
                np.array_equal(obs[column].to_numpy(), values),
                f"Source {column} differs from count matrix",
            )
        obs[column] = values
    totals = obs.total_counts.to_numpy()
    obs["negative_control_per_1000_gene"] = ratio_per_1000(
        (obs.control_probe_counts + obs.control_codeword_counts).to_numpy(),
        totals,
    )
    obs["genomic_control_per_1000_gene"] = ratio_per_1000(
        obs.genomic_control_counts.to_numpy(),
        totals,
    )
    flags = {
        "qc_fail_min_counts": totals < args.min_counts,
        "qc_fail_min_genes": obs.n_genes_by_counts.to_numpy() < args.min_genes,
    }
    for key, column, threshold in [
        ("max_counts", "total_counts", args.max_counts),
        ("max_genes", "n_genes_by_counts", args.max_genes),
        (
            "negative_control",
            "negative_control_per_1000_gene",
            args.max_negative_control,
        ),
        ("genomic_control", "genomic_control_per_1000_gene", args.max_genomic_control),
    ]:
        if threshold is not None:
            flags["qc_fail_" + key] = obs[column].to_numpy() > threshold
    for key, value, compare in [
        ("min_cell_area", args.min_cell_area, np.less),
        ("max_cell_area", args.max_cell_area, np.greater),
    ]:
        if value is not None:
            require("cell_area" in obs, f"--{key.replace('_', '-')} needs cell_area")
            area = pd.to_numeric(obs.cell_area, errors="coerce").to_numpy()
            flags["qc_fail_" + key] = ~np.isfinite(area) | compare(area, value)
    require(
        "spatial" in source.obsm and source.obsm["spatial"].shape == (len(obs), 2),
        "Need 2D native-micrometre centroids",
    )
    xy = np.asarray(source.obsm["spatial"])
    for axis, position in (("x_centroid", 0), ("y_centroid", 1)):
        if axis in obs:
            require(
                np.allclose(obs[axis], xy[:, position], equal_nan=True),
                "Cell centroid metadata differs from spatial coordinates",
            )
    obs["x_centroid"], obs["y_centroid"] = xy[:, 0], xy[:, 1]
    obs["qc_missing_spatial"] = ~np.isfinite(xy).all(axis=1)
    if args.require_spatial:
        flags["qc_fail_spatial"] = obs.qc_missing_spatial.to_numpy()
    for key, value in flags.items():
        obs[key] = value
    obs["qc_pass"] = ~np.column_stack(list(flags.values())).any(axis=1)
    reasons = np.full(len(obs), "", dtype=object)
    for key, value in flags.items():
        reasons[value] = [f"{old};{key}".strip(";") for old in reasons[value]]
    obs["qc_fail_reasons"] = reasons
    obs["qc_low_information"] = (obs.total_counts < 20) | (obs.n_genes_by_counts < 10)
    # This descriptive flag is NOT an additional exclusion criterion.
    summary = {
        "sample_id": sample,
        "n_input": len(obs),
        "n_retained": int(obs.qc_pass.sum()),
        "median_counts_before": float(obs.total_counts.median()),
        "median_genes_before": float(obs.n_genes_by_counts.median()),
        "median_counts_after": float(obs.loc[obs.qc_pass, "total_counts"].median()),
        "median_genes_after": float(obs.loc[obs.qc_pass, "n_genes_by_counts"].median()),
        "counts_retained": int(obs.loc[obs.qc_pass, "total_counts"].sum()),
    }
    summary.update({key: int(np.sum(value)) for key, value in flags.items()})
    var = source.var.loc[genes].copy()
    if "gene_symbol" not in var:
        var["gene_symbol"] = var.index.astype(str)
    var.index = pd.Index(var.gene_ids.astype(str), name="gene_id")
    return sample, counts, obs, var, xy, summary


def normalise(counts, target):
    matrix = counts.astype(np.float32)
    totals = row_totals(counts)
    require(
        (totals > 0).all(),
        "Retained RNA-empty cells; --min-counts must be at least 1",
    )
    matrix = matrix.multiply((target / totals).astype(np.float32)[:, None]).tocsr()
    np.log1p(matrix.data, out=matrix.data)
    return matrix


def gene_statistics(adata, args):
    from sklearn.utils.sparsefuncs import mean_variance_axis

    n_cells = adata.layers["counts"].getnnz(axis=0)
    means, variance = mean_variance_axis(adata.X, axis=0)
    variance = np.maximum(0, variance)
    method = "seurat_normalised_dispersion"
    try:
        hvg = sc.pp.highly_variable_genes(
            adata,
            flavor="seurat",
            n_top_genes=min(args.n_top_genes, adata.n_vars),
            inplace=False,
        )
        scores = hvg.dispersions_norm.to_numpy(dtype=float)
        selected = hvg.highly_variable.to_numpy()
    except ValueError as exc:
        method = "variance_rank_fallback"
        say(
            f"WARN: Seurat dispersion binning unavailable ({exc}); recording variance-rank fallback for this sample",
        )
        scores = variance
        selected = np.zeros(adata.n_vars, dtype=bool)
        selected[np.argsort(-scores, kind="stable")[: args.n_top_genes]] = True
    scores = np.nan_to_num(scores, nan=0.0, posinf=0.0, neginf=0.0)
    selected &= variance > 0
    return n_cells, means, variance, scores, selected, method


def balanced_indices(labels, maximum, seed):
    rng = np.random.default_rng(seed)
    groups = [
        np.flatnonzero(np.asarray(labels).astype(str) == name)
        for name in sorted(set(np.asarray(labels).astype(str)))
    ]
    require(maximum >= len(groups), "Sketch size must represent every sample")
    maximum = min(maximum, sum(map(len, groups)))
    quotas = np.zeros(len(groups), dtype=int)
    left = maximum
    while left:
        available = [i for i, group in enumerate(groups) if quotas[i] < len(group)]
        share = left // len(available)
        if share == 0:
            quotas[available[:left]] += 1
            break
        increments = np.array(
            [min(len(groups[i]) - quotas[i], share) for i in available],
        )
        quotas[available] += increments
        left -= int(increments.sum())
    return np.sort(
        np.concatenate(
            [
                rng.choice(group, size=n, replace=False)
                for group, n in zip(groups, quotas)
            ],
        ),
    )


def select_rows(dataset, indices, chunk=10000):
    # Prefer sequential reads to long HDF5 point selections scattered over millions of cells.
    pieces = []
    for start in range(0, dataset.shape[0], chunk):
        stop = min(start + chunk, dataset.shape[0])
        a, b = np.searchsorted(indices, [start, stop])
        if b > a:
            pieces.append(dataset[start:stop, :][indices[a:b] - start, :])
    return sp.vstack(pieces, format="csr")


def new_array(group, name, shape, dtype):
    require(name not in group, f"Embedding already exists: {name}")
    result = group.create_dataset(
        name,
        shape=shape,
        dtype=dtype,
        chunks=True,
        compression="gzip",
    )
    result.attrs["encoding-type"], result.attrs["encoding-version"] = "array", "0.2.0"
    return result


def embeddings(path, args, final_var, sources, hvg_methods):
    from anndata.io import read_elem, sparse_dataset, write_elem
    from sklearn.decomposition import PCA
    from sklearn.neighbors import NearestNeighbors
    from sklearn.utils.sparsefuncs import mean_variance_axis

    with h5py.File(path, "r+") as handle:
        for key in ("obsm", "obsp", "varm"):
            if key not in handle:
                write_elem(handle, key, {})
        obs = read_elem(handle["obs"])
        matrix = sparse_dataset(handle["X"])
        mode = args.embedding_mode
        if mode == "auto":
            mode = "full" if len(obs) <= args.full_graph_limit else "sketch"
        fit_indices = (
            np.arange(len(obs))
            if mode == "full"
            else balanced_indices(obs.sample_id, args.sketch_size, args.seed)
        )
        require(len(fit_indices) >= 4, "Need at least 4 retained cells for embeddings")
        say(
            f"EMBEDDING: {mode}; {len(fit_indices):,} fit cells of {len(obs):,} total; no batch correction",
        )
        reference = ad.AnnData(
            X=select_rows(matrix, fit_indices),
            obs=obs.iloc[fit_indices].copy(),
            var=final_var.copy(),
        )
        hvg = final_var.highly_variable.to_numpy()
        training = reference.X[:, hvg].astype(np.float32).tocsr()
        _, variance = mean_variance_axis(training, axis=0)
        varying = np.isfinite(variance) & (variance > 1e-12)
        require(
            varying.sum() >= 3,
            "Fewer than 3 selected genes vary in the embedding reference",
        )
        if not varying.all():
            candidate_positions = np.flatnonzero(hvg)
            hvg = hvg.copy()
            hvg[candidate_positions[~varying]] = False
            training, variance = training[:, varying], variance[varying]
        final_var["used_for_pca"] = hvg
        scales = (
            np.sqrt(variance * len(fit_indices) / max(1, len(fit_indices) - 1))
            if not args.no_scale
            else np.ones(training.shape[1])
        )
        scales[scales < 1e-8] = 1
        training = training.multiply((1 / scales).astype(np.float32)).tocsr()
        n_pcs = min(args.n_pcs, training.shape[0] - 1, training.shape[1] - 1)
        require(n_pcs >= 2, "Need at least 3 variable genes for PCA")
        pca = PCA(n_components=n_pcs, svd_solver="arpack", random_state=args.seed)
        fit_pcs = pca.fit_transform(training).astype(np.float32)
        del training
        reference.obsm["X_pca"] = fit_pcs
        reference.uns["pca"] = {
            "variance_ratio": pca.explained_variance_ratio_,
            "variance": pca.explained_variance_,
        }
        sc.pp.neighbors(
            reference,
            n_neighbors=min(args.n_neighbors, len(reference) - 1),
            use_rep="X_pca",
            random_state=args.seed,
        )
        sc.tl.umap(reference, random_state=args.seed)
        sc.tl.leiden(
            reference,
            resolution=args.resolution,
            random_state=args.seed,
            key_added="leiden",
            flavor="igraph",
            n_iterations=2,
            directed=False,
        )
        fit_umap = np.asarray(reference.obsm["X_umap"], dtype=np.float32)
        fit_codes = reference.obs.leiden.cat.codes.to_numpy()
        categories = reference.obs.leiden.cat.categories
        offset = pca.mean_ @ pca.components_.T
        obs["is_embedding_reference"] = False
        obs.iloc[fit_indices, obs.columns.get_loc("is_embedding_reference")] = True
        pc_array = new_array(handle["obsm"], "X_pca", (len(obs), n_pcs), np.float32)
        if mode == "full":
            pc_array[:] = fit_pcs
            new_array(handle["obsm"], "X_umap", (len(obs), 2), np.float32)[:] = fit_umap
            obs["leiden"] = pd.Categorical.from_codes(fit_codes, categories=categories)
            for key in ("connectivities", "distances"):
                write_elem(handle["obsp"], key, reference.obsp[key])
        else:
            k = min(args.projection_neighbors, len(reference) - 1)
            if len(reference) > 4096:
                from pynndescent import NNDescent

                index = NNDescent(
                    fit_pcs,
                    n_neighbors=min(len(reference) - 1, max(15, k)),
                    random_state=args.seed,
                    n_jobs=args.workers,
                )
                index.prepare()
                query = lambda block: index.query(block, k=k)
            else:
                index = NearestNeighbors(n_neighbors=k, n_jobs=args.workers).fit(
                    fit_pcs,
                )

                def query(block):
                    distance, neighbors = index.kneighbors(block)
                    return neighbors, distance

            umap_array = new_array(
                handle["obsm"],
                "X_umap_projected",
                (len(obs), 2),
                np.float32,
            )
            codes = np.empty(len(obs), dtype=np.int32)
            support = np.empty(len(obs), dtype=np.float32)
            for start in range(0, len(obs), args.chunk_cells):
                stop = min(start + args.chunk_cells, len(obs))
                block = matrix[start:stop, :][:, hvg].multiply(
                    (1 / scales).astype(np.float32),
                )
                pcs = np.asarray(block @ pca.components_.T - offset, dtype=np.float32)
                a, b = np.searchsorted(fit_indices, [start, stop])
                local_fit = fit_indices[a:b] - start
                pcs[local_fit] = fit_pcs[a:b]
                pc_array[start:stop] = pcs
                nearest, distance = query(pcs)
                require(
                    (nearest >= 0).all() and np.isfinite(distance).all(),
                    "Invalid reference-neighbour projection",
                )
                weights = 1 / np.maximum(distance, 1e-5)
                weights /= weights.sum(axis=1, keepdims=True)
                projected_umap = (fit_umap[nearest] * weights[:, :, None]).sum(axis=1)
                projected_umap[local_fit] = fit_umap[a:b]
                umap_array[start:stop] = projected_umap
                labels = fit_codes[nearest]
                votes = (
                    (labels[:, :, None] == labels[:, None, :]) * weights[:, None, :]
                ).sum(axis=2)
                chosen = np.argmax(votes, axis=1)
                codes[start:stop] = labels[np.arange(len(labels)), chosen]
                support[start:stop] = votes[np.arange(len(votes)), chosen]
                codes[start:stop][local_fit] = fit_codes[a:b]
                support[start:stop][local_fit] = 1.0
                if (
                    start == 0
                    or stop == len(obs)
                    or start // args.chunk_cells % 25 == 0
                ):
                    say(
                        f"PROJECT: {stop:,}/{len(obs):,} cells (reference UMAP/cluster projection, not a full-cell graph)",
                    )
            obs["leiden_projected"] = pd.Categorical.from_codes(
                codes,
                categories=categories,
            )
            reference_codes = np.full(len(obs), -1, dtype=np.int32)
            reference_codes[fit_indices] = fit_codes
            obs["leiden_reference"] = pd.Categorical.from_codes(
                reference_codes,
                categories=categories,
            )
            obs["projected_label_support"] = support
            reference.layers["counts"] = select_rows(
                sparse_dataset(handle["layers/counts"]),
                fit_indices,
            )
        loadings = np.zeros((len(final_var), n_pcs), dtype=np.float32)
        loadings[hvg] = pca.components_.T
        write_elem(handle["varm"], "PCs", loadings)
        final_var["pca_scale"] = np.nan
        final_var.loc[hvg, "pca_scale"] = scales
        final_var["pca_mean_scaled"] = np.nan
        final_var.loc[hvg, "pca_mean_scaled"] = pca.mean_
        write_elem(handle, "obs", obs)
        write_elem(handle, "var", final_var)
        unstructured = {
            "preprocessing": {
                "version": VERSION,
                "embedding_mode": mode,
                "normalization_target": args.target_sum,
                "normalization": "gene-only total-count normalisation then natural log1p",
                "raw_counts": "layers/counts; unnormalised integer gene counts",
                "gene_policy": "all panel genes retained; min_cells and HVG selection affect embeddings only",
                "hvg_method": "per-sample Seurat HVG votes; ties by mean normalised dispersion",
                "batch_correction": "none",
                "pca_scaled": not args.no_scale,
                "parameters": vars(args),
                "per_sample_hvg_method": hvg_methods,
                "fit_cells": len(fit_indices),
                "seed": args.seed,
                "reference_object": "combined_preprocessed.h5ad"
                if mode == "full"
                else "embedding_reference.h5ad",
                "projection": "none"
                if mode == "full"
                else "kNN inverse-distance interpolation in PCA space; approximate UMAP and cluster labels",
            },
            "spatialdata_sources": sources,
            "pca": {
                "variance": pca.explained_variance_,
                "variance_ratio": pca.explained_variance_ratio_,
                "params": {"zero_center": True},
            },
            "log1p": {"base": None},
        }
        if mode == "full":
            unstructured["neighbors"] = reference.uns["neighbors"]
            unstructured["umap"] = reference.uns["umap"]
        write_elem(handle, "uns", unstructured)
    return reference, mode


def validate_combined(path, summary, args):
    from anndata.io import read_elem, sparse_dataset

    with h5py.File(path, "r") as handle:
        obs, var = read_elem(handle["obs"]), read_elem(handle["var"])
        counts, expression = (
            sparse_dataset(handle["layers/counts"]),
            sparse_dataset(handle["X"]),
        )
        require(obs.index.is_unique and var.index.is_unique, "Nonunique combined IDs")
        require(
            len(obs) == int(summary.n_retained.sum()),
            "Combined cell count differs from QC retention",
        )
        require(
            var.feature_types.astype(str).eq("Gene Expression").all(),
            "Technical features leaked into gene expression",
        )
        require(
            "spatialdata_attrs" not in handle["uns"],
            "Stale SpatialData links in standalone AnnData",
        )
        for start in range(0, len(obs), args.chunk_cells):
            stop = min(start + args.chunk_cells, len(obs))
            raw, values = counts[start:stop, :], expression[start:stop, :]
            valid_counts(raw)
            require(
                np.array_equal(row_totals(raw), obs.total_counts.iloc[start:stop]),
                "Raw-count QC totals changed",
            )
            require(
                np.array_equal(
                    raw.getnnz(axis=1),
                    obs.n_genes_by_counts.iloc[start:stop],
                ),
                "Detected-gene totals changed",
            )
            expected = normalise(raw, args.target_sum)
            require(
                np.array_equal(values.indptr, expected.indptr)
                and np.array_equal(values.indices, expected.indices)
                and np.allclose(values.data, expected.data, rtol=2e-6, atol=2e-6),
                "Normalised expression does not match raw counts",
            )
            for key in ("X_pca", "X_umap", "X_umap_projected"):
                if key in handle["obsm"]:
                    require(
                        np.isfinite(handle["obsm"][key][start:stop]).all(),
                        f"Nonfinite {key}",
                    )
    say(
        f"PASS: saved {len(obs):,} cells × {len(var):,} genes; complete raw-count, QC, normalisation and embedding checks",
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        help="Parent of exported SpatialData stores; default OUTDIR/spatialdata",
    )
    parser.add_argument(
        "--outdir",
        required=True,
        help="Creates a new OUTDIR/preprocessing directory",
    )
    parser.add_argument(
        "--sample",
        action="append",
        help="Select sample store stem; repeatable",
    )
    parser.add_argument("--min-counts", type=int, default=1)
    parser.add_argument("--min-genes", type=int, default=1)
    parser.add_argument("--max-counts", type=int)
    parser.add_argument("--max-genes", type=int)
    parser.add_argument("--min-cell-area", type=float)
    parser.add_argument("--max-cell-area", type=float)
    parser.add_argument(
        "--max-negative-control",
        type=float,
        help="Optional observed negative controls per 1000 gene calls",
    )
    parser.add_argument(
        "--max-genomic-control",
        type=float,
        help="Optional observed genomic controls per 1000 gene calls",
    )
    parser.add_argument("--require-spatial", action="store_true")
    parser.add_argument(
        "--min-cells",
        type=int,
        default=3,
        help="Minimum gene detection for HVG/PCA eligibility; all genes stay in the object",
    )
    parser.add_argument("--n-top-genes", type=int, default=2000)
    parser.add_argument("--target-sum", type=float, default=10000)
    parser.add_argument("--n-pcs", type=int, default=50)
    parser.add_argument("--n-neighbors", type=int, default=15)
    parser.add_argument("--resolution", type=float, default=1.0)
    parser.add_argument(
        "--no-scale",
        action="store_true",
        help="Skip unit-variance scaling of PCA input; X always remains unscaled log expression",
    )
    parser.add_argument(
        "--embedding-mode",
        choices=["auto", "full", "sketch"],
        default="auto",
    )
    parser.add_argument("--full-graph-limit", type=int, default=250000)
    parser.add_argument("--sketch-size", type=int, default=100000)
    parser.add_argument("--projection-neighbors", type=int, default=5)
    parser.add_argument("--chunk-cells", type=int, default=10000)
    parser.add_argument(
        "--plot-cells",
        type=int,
        default=50000,
        help="Approximate total cap for reproducible prefilter plotting sample",
    )
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)
    require(
        args.min_counts >= 1 and args.min_genes >= 1,
        "Minimum counts/genes must be positive",
    )
    require(
        args.min_cells >= 1
        and args.n_top_genes >= 3
        and args.n_pcs >= 2
        and args.n_neighbors >= 2,
        "Invalid gene/PCA/neighbour settings",
    )
    require(
        args.target_sum > 0
        and args.chunk_cells > 0
        and args.plot_cells > 0
        and args.workers > 0
        and args.projection_neighbors > 0
        and args.sketch_size >= 4,
        "Numeric settings must be positive",
    )
    require(
        args.resolution > 0 and args.full_graph_limit >= 4,
        "Resolution and full-graph limit must be positive",
    )
    for key in (
        "max_counts",
        "max_genes",
        "min_cell_area",
        "max_cell_area",
        "max_negative_control",
        "max_genomic_control",
    ):
        value = getattr(args, key)
        require(
            value is None or value >= 0,
            f"--{key.replace('_', '-')} must be nonnegative",
        )
    root = Path(args.outdir).expanduser().absolute()
    destination = root / "preprocessing"
    require(
        not destination.exists(),
        f"Output already exists; refusing to overwrite: {destination}",
    )
    stores = discover(args.input or root / "spatialdata")
    if args.sample:
        wanted = set(args.sample)
        stores = [s for s in stores if s.stem in wanted]
        require({s.stem for s in stores} == wanted, "Selected sample(s) not found")
    for store in stores:
        say(f"PLAN: table only {store / 'tables/table'}")
    if args.dry_run:
        return 0
    libraries()
    sc.settings.n_jobs = args.workers
    # Inspect only small table metadata to establish a consistent QC CSV schema.
    import zarr

    rename = {
        "total_counts": "xenium_total_counts",
        "region": "source_region",
        "cell_labels": "source_instance_id",
    }
    source_columns = []
    for store in stores:
        group = zarr.open_group(store / "tables/table", mode="r")
        for column in group["obs"].attrs["column-order"]:
            name = rename.get(column, column)
            if name not in source_columns:
                source_columns.append(name)
    partial = root / f".preprocessing.partial-{uuid.uuid4().hex}"
    for folder in [partial / "tables", partial / "per_sample", partial / "figures"]:
        folder.mkdir(parents=True, exist_ok=True)
    canonical = None
    metadata_frames, summaries, plotted, paths, sources, genes_stats = (
        [],
        [],
        [],
        {},
        {},
        [],
    )
    hvg_methods = {}
    seen = set()
    qc_columns = None
    plot_cap = max(1, args.plot_cells // len(stores))
    with gzip.open(partial / "tables/cell_qc.csv.gz", "wt") as qc_output:
        for store in stores:
            say(f"READ: {store.stem} expression table only")
            source = load_table(store / "tables/table")
            sample, counts, obs, var, xy, summary = cell_qc(source, args, store)
            require(sample not in seen, f"Duplicate sample ID: {sample}")
            seen.add(sample)
            if canonical is None:
                canonical = pd.Index(sorted(var.index), name="gene_id")
            require(
                set(var.index) == set(canonical),
                "Gene panels differ; refusing silent feature loss or zero-filling",
            )
            order = var.index.get_indexer(canonical)
            counts, var = counts[:, order].tocsr(), var.loc[canonical].copy()
            counts.sort_indices()
            qc_frame = obs.reset_index()
            if qc_columns is None:
                qc_columns = list(qc_frame.columns) + [
                    c for c in source_columns if c not in qc_frame
                ]
            qc_frame = qc_frame.reindex(columns=qc_columns)
            qc_frame.to_csv(qc_output, index=False, header=not summaries)
            sample_rows = np.random.default_rng(args.seed + len(summaries)).choice(
                len(obs),
                size=min(plot_cap, len(obs)),
                replace=False,
            )
            plotted.append(obs.iloc[sample_rows].copy())
            summaries.append(summary)
            require(
                summary["n_retained"] > 0,
                f"No cells retained in {sample}; review filters instead of silently excluding a sample",
            )
            retained = obs.qc_pass.to_numpy()
            obj = ad.AnnData(
                X=normalise(counts[retained], args.target_sum),
                obs=obs.loc[retained].copy(),
                var=var.copy(),
            )
            obj.layers["counts"] = counts[retained]
            obj.obsm["spatial"] = xy[retained]
            obj.obs["size_factor"] = obj.obs.total_counts / args.target_sum
            detection, means, variance, scores, hvg, hvg_method = gene_statistics(
                obj,
                args,
            )
            hvg_methods[sample] = hvg_method
            genes_stats.append((len(obj), detection, means, variance, scores, hvg))
            metadata_frames.append(var.assign(sample_id=sample).reset_index())
            obj.uns["normalization"] = {
                "target_sum": args.target_sum,
                "method": "total_count_log1p",
                "counts_layer": "counts",
            }
            obj.uns["source_spatialdata_store"] = str(store)
            paths[sample] = partial / "per_sample" / f"{sample}.h5ad"
            obj.write_h5ad(paths[sample], compression="gzip")
            sources[sample] = str(store)
            say(
                f"PASS {sample}: retained {summary['n_retained']:,}/{summary['n_input']:,} cells; {obj.n_vars:,} genes; controls kept as QC metadata",
            )
            del obj, source, counts
            gc.collect()
    summary = pd.DataFrame(summaries)
    summary.to_csv(partial / "tables/sample_qc.csv", index=False)
    pd.concat(metadata_frames).to_csv(
        partial / "tables/gene_metadata_by_sample.csv",
        index=False,
    )
    plot_cells = pd.concat(plotted)
    plot_cells.reset_index().to_csv(partial / "tables/plot_cells.csv.gz", index=False)
    final_var = (
        metadata_frames[0].set_index("gene_id").loc[canonical].drop(columns="sample_id")
    )
    total_cells = sum(item[0] for item in genes_stats)
    final_var["n_cells_by_counts"] = sum(item[1] for item in genes_stats)
    final_var["mean_log_expression"] = (
        sum(item[0] * item[2] for item in genes_stats) / total_cells
    )
    final_var["dispersions_norm"] = np.mean([item[4] for item in genes_stats], axis=0)
    final_var["highly_variable_nbatches"] = sum(
        item[5].astype(int) for item in genes_stats
    )
    eligible = (final_var.n_cells_by_counts.to_numpy() >= args.min_cells) & (
        np.sum([item[3] for item in genes_stats], axis=0) > 0
    )
    ranking = np.lexsort(
        (
            canonical.to_numpy(),
            -final_var.dispersions_norm.to_numpy(),
            -final_var.highly_variable_nbatches.to_numpy(),
        ),
    )
    chosen = [i for i in ranking if eligible[i]][: args.n_top_genes]
    require(len(chosen) >= 3, "Fewer than 3 eligible variable genes")
    final_var["highly_variable"] = False
    final_var.iloc[chosen, final_var.columns.get_loc("highly_variable")] = True
    say(
        f"CONCATENATE: {total_cells:,} cells on disk; retain every panel gene; {len(chosen):,} consensus HVGs for embeddings",
    )
    combined = partial / "combined_preprocessed.h5ad"
    from anndata.experimental import concat_on_disk

    # All feature sets were checked equal; outer retains sample-specific obs columns.
    concat_on_disk(
        paths,
        combined,
        axis=0,
        join="outer",
        merge="first",
        uns_merge=None,
        pairwise=False,
        max_loaded_elems=50_000_000,
    )
    from threadpoolctl import threadpool_limits

    with threadpool_limits(limits=args.workers):
        reference, mode = embeddings(combined, args, final_var, sources, hvg_methods)
    if mode == "sketch":
        reference.write_h5ad(partial / "embedding_reference.h5ad", compression="gzip")
    final_var.to_csv(partial / "tables/gene_qc.csv")
    from utils.preprocessing_plots import make_plots

    figures = make_plots(summary, plot_cells, final_var, reference, partial / "figures")
    validate_combined(combined, summary, args)
    packages = {
        name: importlib.metadata.version(name)
        for name in [
            "scanpy",
            "anndata",
            "numpy",
            "pandas",
            "scipy",
            "scikit-learn",
            "matplotlib",
            "igraph",
            "pynndescent",
        ]
    }
    manifest = {
        "version": VERSION,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "arguments": vars(args),
        "packages": packages,
        "sources": sources,
        "n_input": int(summary.n_input.sum()),
        "n_retained": total_cells,
        "n_genes": len(final_var),
        "embedding_mode": mode,
        "annotation_performed": False,
        "batch_correction": "none",
        "gene_policy": "all genes retained; min_cells affects embedding eligibility only",
        "filter_failures_overlap": True,
        "plot_cells_sampled": True,
        "per_sample_hvg_method": hvg_methods,
    }
    (partial / "run_manifest.json").write_text(json.dumps(manifest, indent=2))
    import html

    images = "".join(
        f'<figure><a href="figures/{html.escape(name)}.pdf"><img src="figures/{html.escape(name)}.png" style="max-width:100%"></a></figure>'
        for name in figures
    )
    (partial / "index.html").write_text(
        '<!doctype html><meta charset="utf-8"><title>Xenium preprocessing</title><body style="font:16px system-ui;max-width:1400px;margin:35px auto">'
        f"<h1>Xenium preprocessing</h1><p>{total_cells:,} retained cells; {len(final_var):,} genes; embedding mode: {mode}. No cell-type annotation or batch correction.</p>"
        "<p>All genes remain in the count/log-expression matrices. QC distributions and spatial maps use reproducible cell samples. In sketch mode UMAP/cluster projections are approximate; the shown UMAP is the actual reference embedding.</p>"
        '<p><a href="tables/sample_qc.csv">Sample QC</a> · <a href="tables/cell_qc.csv.gz">All cell QC decisions</a> · <a href="tables/gene_qc.csv">Gene statistics</a> · <a href="run_manifest.json">Parameters</a></p>'
        + summary.to_html(index=False)
        + images
        + "</body>",
    )
    require(not destination.exists(), "Output appeared during processing")
    partial.rename(destination)
    say(
        f"FINISHED: {destination / 'combined_preprocessed.h5ad'}; annotation is the next stage",
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        say(f"FAIL: {type(exc).__name__}: {exc}")
        traceback.print_exc(file=sys.stdout)
        raise SystemExit(1)
