#!/usr/bin/env python3
"""Transfer Integrated_05 labels to a preprocessed Xenium AnnData with scArches."""

import argparse
from pathlib import Path

DATA_ROOT = Path.home() / "project-area/data"
if not DATA_ROOT.is_dir():
    DATA_ROOT = Path.home() / "dev/project-area/data"
SPATIAL_ROOT = DATA_ROOT / "crohns_spatial_xenium"
REFERENCE_ROOT = DATA_ROOT / "crohns_scrnaseq/10c_14n_analysis/scvi_tools_10x_old"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=SPATIAL_ROOT / "preprocessing/combined_preprocessed.h5ad",
    )
    parser.add_argument(
        "--outdir", type=Path, default=SPATIAL_ROOT / "annotation_250k",
        help="New annotation output directory"
    )
    parser.add_argument(
        "--reference-model", type=Path, default=REFERENCE_ROOT / "scanvi_model_ref"
    )
    parser.add_argument(
        "--reference-data",
        type=Path,
        default=REFERENCE_ROOT / "obj_healthy_adult_pediatric_TIL.h5ad",
    )
    parser.add_argument("--reference-label", default="Integrated_05")
    parser.add_argument("--reference-batch", default="batch")
    parser.add_argument(
        "--mode", choices=["auto", "panel-refit", "checkpoint"], default="panel-refit"
    )
    parser.add_argument(
        "--allow-low-checkpoint-overlap",
        action="store_true",
        help="Permit exploratory checkpoint transfer below 80%% feature coverage",
    )
    parser.add_argument("--reference-epochs", type=int, default=200)
    parser.add_argument("--scanvi-epochs", type=int, default=100)
    parser.add_argument("--query-epochs", type=int, default=100)
    parser.add_argument(
        "--fit-cells",
        type=int,
        default=250_000,
        help="Sample-balanced query adaptation sketch",
    )
    parser.add_argument("--batch-size", type=int, default=512)
    parser.add_argument("--chunk-cells", type=int, default=8_192)
    parser.add_argument(
        "--plot-cells",
        type=int,
        default=250_000,
        help="Cell cap for the preprocessing UMAP only",
    )
    parser.add_argument("--min-confidence", type=float, default=0.8)
    parser.add_argument(
        "--accelerator", choices=["auto", "cpu", "gpu", "mps"], default="auto"
    )
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument(
        "--write-full",
        action="store_true",
        help="Also write a full annotated copy of the combined H5AD",
    )
    args = parser.parse_args()
    if (
        min(
            args.reference_epochs,
            args.scanvi_epochs,
            args.query_epochs,
            args.batch_size,
            args.chunk_cells,
            args.plot_cells,
            args.workers,
        )
        < 1
        or args.fit_cells < 8
    ):
        parser.error("Use positive settings and --fit-cells >= 8.")
    if not 0 <= args.min_confidence <= 1 or args.seed < 0:
        parser.error("Use --min-confidence between 0 and 1 and a nonnegative --seed.")
    for key in ("input", "reference_model", "reference_data", "outdir"):
        setattr(args, key, getattr(args, key).expanduser().absolute())
    if args.outdir.exists():
        parser.error(f"Output directory already exists: {args.outdir}")
    if not args.input.is_file():
        parser.error(f"Combined preprocessing object is unavailable: {args.input}")
    return args


def read_obs(source):
    import pandas as pd
    from anndata.io import read_elem

    group = source["obs"]
    index_key = group.attrs["_index"]
    index = pd.Index(
        read_elem(group[index_key]), name=None if index_key == "_index" else index_key
    )
    columns = (
        "sample_id",
        "cell_id",
        "total_counts",
        "n_genes_by_counts",
        "source_instance_id",
        "source_region",
        "source_store",
    )
    obs = pd.DataFrame(
        {key: read_elem(group[key]) for key in columns if key in group}, index=index
    )
    if not index.is_unique or obs["sample_id"].isna().any():
        raise ValueError(
            "The combined object needs unique cell IDs and complete sample IDs."
        )
    for key in ("sample_id", "source_region", "source_store"):
        if key in obs:
            obs[key] = obs[key].astype("category").cat.remove_unused_categories()
    return obs


def make_sketch(args, source, obs, genes, positions, setup):
    import numpy as np
    from scipy import sparse

    from utils.xenium_sampling import adaptation_rows
    from utils.xenium_scanvi_models import (
        align_counts,
        check_counts,
        make_query,
    )

    # Check eligibility on the genes the fitted model actually uses.
    informative = np.zeros(len(obs), dtype=bool)
    for start in range(0, len(obs), args.chunk_cells):
        stop = min(start + args.chunk_cells, len(obs))
        counts = align_counts(source[start:stop, :], positions)
        check_counts(counts, "Xenium layers/counts")
        informative[start:stop] = np.diff(counts.indptr) > 0
    fit_rows = adaptation_rows(obs["sample_id"], informative, args.fit_cells, args.seed)
    blocks = []
    for start in range(0, len(obs), args.chunk_cells):
        stop = min(start + args.chunk_cells, len(obs))
        lo, hi = np.searchsorted(fit_rows, [start, stop])
        if lo != hi:
            blocks.append(
                align_counts(source[start:stop, :][fit_rows[lo:hi] - start], positions)
            )
    counts = sparse.vstack(blocks, format="csr")
    print(
        f"Query adaptation: {len(fit_rows):,} informative sketch cells across {obs.sample_id.nunique()} samples",
        flush=True,
    )
    return make_query(counts, obs.iloc[fit_rows], genes, setup), fit_rows


def infer_all(args, source, obs, genes, positions, setup, model, fit_rows):
    import numpy as np
    import pandas as pd

    from utils.xenium_labels import LABEL, UNLABELED, label_table
    from utils.xenium_scanvi_models import (
        align_counts,
        check_counts,
        make_query,
    )

    sample = model.predict(soft=True, indices=np.array([0]), batch_size=args.batch_size)
    classes = pd.Index(sample.columns)
    named = classes[classes.str.strip().str.casefold() != UNLABELED.casefold()]
    if len(named) < 2 or not classes.is_unique:
        raise ValueError("Expected at least two distinct named scANVI prediction classes.")
    table = label_table(named)
    latent = np.full((len(obs), model.module.n_latent), np.nan, dtype=np.float32)
    top = np.full(len(obs), -1, dtype=np.int16)
    runner_up = top.copy()
    confidence = np.full(len(obs), np.nan, dtype=np.float32)
    margin = confidence.copy()
    detected = np.zeros(len(obs), dtype=np.uint16)
    for start in range(0, len(obs), args.chunk_cells):
        stop = min(start + args.chunk_cells, len(obs))
        counts = align_counts(source[start:stop, :], positions)
        check_counts(counts, "Xenium layers/counts")
        detected[start:stop] = np.diff(counts.indptr)
        selected = np.flatnonzero(detected[start:stop] > 0)
        if not len(selected):
            continue
        query = make_query(counts[selected], obs.iloc[start + selected], genes, setup)
        probabilities = model.predict(
            adata=query, soft=True, batch_size=args.batch_size
        )
        vectors = model.get_latent_representation(
            adata=query, batch_size=args.batch_size
        )
        model.deregister_manager()
        if not probabilities.index.equals(
            query.obs_names
        ) or not probabilities.columns.equals(classes):
            raise ValueError(
                "Prediction rows or class order differ across query batches."
            )
        probs = probabilities.to_numpy()
        if not np.isfinite(probs).all() or not np.isfinite(vectors).all():
            raise ValueError(f"Nonfinite model outputs in Xenium rows {start}:{stop}.")
        order = np.argsort(-probs, axis=1, kind="stable")[:, :2]
        best = np.take_along_axis(probs, order, axis=1)
        rows = start + selected
        top[rows], runner_up[rows] = order.T
        confidence[rows], margin[rows] = best[:, 0], best[:, 0] - best[:, 1]
        latent[rows] = vectors
        if start // args.chunk_cells % 25 == 0 or stop == len(obs):
            print(f"Predicted {stop:,}/{len(obs):,} Xenium rows", flush=True)
    # The missing code -1 denotes a cell with no measured model-gene counts.
    obs[LABEL] = pd.Categorical.from_codes(top, classes)
    assigned = obs[LABEL].isin(named) & (confidence >= args.min_confidence)
    obs[f"{LABEL}_filtered"] = obs[LABEL].cat.add_categories(
        [] if UNLABELED in classes else [UNLABELED]
    ).where(assigned, UNLABELED)
    obs[f"{LABEL}_runner_up"] = pd.Categorical.from_codes(runner_up, classes)
    obs["scanvi_confidence"] = confidence
    obs["scanvi_margin"] = margin
    obs["scanvi_model_genes_detected"] = detected
    obs["scanvi_adaptation_sketch"] = False
    obs.iloc[fit_rows, obs.columns.get_loc("scanvi_adaptation_sketch")] = True

    return table, latent


def sketch_umap(obs, latent, seed):
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scanpy as sc

    rows = np.flatnonzero(obs["scanvi_adaptation_sketch"])
    xy = np.full((len(obs), 2), np.nan, dtype=np.float32)
    if len(rows) < 4:
        print("Too few retained sketch cells for scANVI UMAP.", flush=True)
        return xy
    sketch = ad.AnnData(
        obs=pd.DataFrame(index=obs.index[rows]), obsm={"X_scanvi": latent[rows]}
    )
    sc.pp.neighbors(
        sketch, use_rep="X_scanvi", n_neighbors=min(15, len(rows) - 1), random_state=seed
    )
    sc.tl.umap(sketch, random_state=seed)
    xy[rows] = sketch.obsm["X_umap"]
    return xy


def filter_predictions(obs, table, work):
    from utils.xenium_labels import LABEL, UNLABELED, add_label_levels

    filtered = obs[f"{LABEL}_filtered"]
    keep = filtered.notna() & filtered.ne(UNLABELED)
    summary = (
        obs.assign(
            scored=obs["scanvi_confidence"].notna(),
            assigned=keep,
            retained_sketch=keep & obs["scanvi_adaptation_sketch"],
        )
        .groupby("sample_id", observed=True)
        .agg(
            cells=(LABEL, "size"),
            scored=("scored", "sum"),
            assigned=("assigned", "sum"),
            adaptation_cells=("scanvi_adaptation_sketch", "sum"),
            retained_sketch=("retained_sketch", "sum"),
            median_confidence=("scanvi_confidence", "median"),
        )
    )
    summary["removed"] = summary["cells"] - summary["assigned"]
    summary["fraction_assigned"] = summary["assigned"] / summary["cells"]
    summary.to_csv(work / "sample_annotation_summary.csv")
    if not keep.any():
        raise ValueError("No predictions passed the confidence filter. See sample_annotation_summary.csv.")
    retained = obs.loc[keep].copy()
    for key in retained.select_dtypes(include="category"):
        retained[key] = retained[key].cat.remove_unused_categories()
    add_label_levels(retained, table)
    print(f"Retained {len(retained):,} of {len(obs):,} cells after filtering.", flush=True)
    return retained, keep.to_numpy(), summary.index


def write_full(args, work, annotations, keep):
    import anndata as ad

    # AnnData slicing keeps X, layers, coordinates and pairwise graphs aligned.
    data = ad.read_h5ad(args.input)
    if not data.obs_names[keep].equals(annotations.obs_names):
        raise ValueError("Retained cell IDs differ from the source object.")
    full = data[keep].copy()
    del data
    for key in annotations.obs:
        full.obs[key] = annotations.obs[key]
    full.obsm.update(annotations.obsm)
    full.uns.update(annotations.uns)
    full.write_h5ad(work / "xenium_annotated_full.h5ad", compression="gzip")


def write_results(args, work, obs, obsm, manifest, table, keep, samples):
    import anndata as ad
    import numpy as np

    from utils.xenium_annotation_plots import annotation_palettes, plot_annotations
    from utils.xenium_labels import LABEL, LEVELS
    from utils.xenium_sampling import balanced_indices

    table.to_csv(work / "label_mapping.csv", index=False)
    palettes = annotation_palettes(table)
    annotations = ad.AnnData(obs=obs, obsm=obsm, uns={"label_transfer": manifest})
    for key in (*LEVELS, f"{LABEL}_filtered"):
        palette = palettes[LABEL if key == f"{LABEL}_filtered" else key]
        annotations.uns[f"{key}_colors"] = [
            palette[label] for label in obs[key].cat.categories
        ]
        totals = obs.groupby(["sample_id", key], observed=True).size().unstack(fill_value=0)
        totals.reindex(samples, fill_value=0).to_csv(work / f"{key}_by_sample.csv")
    annotations.write_h5ad(work / "xenium_annotations.h5ad", compression="gzip")

    plots = work / "figures"
    plots.mkdir()
    raw_umap = manifest["source_umap"]
    display = balanced_indices(
        obs.sample_id, max(args.plot_cells, obs.sample_id.nunique()), args.seed
    )
    title = "PCA-neighbour UMAP"
    if raw_umap == "X_umap_projected":
        title += " · sketch projection"
    plot_annotations(
        obsm[raw_umap][display], obs.iloc[display], title,
        plots / "umap_preprocessing_annotations.png", palettes, args.min_confidence,
    )
    reference = np.flatnonzero(obs["scanvi_adaptation_sketch"])
    plot_annotations(
        obsm["X_umap_scanvi_sketch"][reference], obs.iloc[reference],
        "scANVI latent UMAP · retained adaptation cells",
        plots / "umap_scanvi_sketch_annotations.png", palettes, args.min_confidence,
    )
    for i, sample in enumerate(samples, 1):
        rows = np.flatnonzero(obs["sample_id"] == sample)
        plot_annotations(
            obsm["spatial"][rows], obs.iloc[rows], str(sample),
            plots / f"xy_{i:02d}_{Path(str(sample)).name}.png", palettes, args.min_confidence, spatial=True,
        )
    if args.write_full:
        write_full(args, work, annotations, keep)


def main():
    args = parse_args()
    import tempfile

    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import torch
    from threadpoolctl import threadpool_limits

    import scvi
    from utils.xenium_scanvi_models import (
        adapt_query,
        checkpoint_setup,
        count_matrix,
        fit_panel_reference,
        gene_mapping,
    )

    ad.settings.allow_write_nullable_strings = True
    torch.set_num_threads(args.workers)
    sc.settings.n_jobs = args.workers
    scvi.settings.seed = args.seed
    with threadpool_limits(limits=args.workers), h5py.File(args.input, "r") as source:
        obs = read_obs(source)
        panel = ad.io.read_elem(source["var"]).index
        if "layers/counts" not in source:
            raise ValueError(
                "Xenium preprocessing must provide raw counts in layers/counts."
            )
        source_umap = "X_umap" if "obsm/X_umap" in source else "X_umap_projected"
        if f"obsm/{source_umap}" not in source or "obsm/spatial" not in source:
            raise ValueError(
                "Xenium preprocessing must provide spatial coordinates and a UMAP."
            )
        mode = args.mode
        matched, total = 0, 0
        existing_model = args.reference_model / "model.pt"
        if mode == "checkpoint" or (mode == "auto" and existing_model.is_file()):
            checkpoint_genes, setup = checkpoint_setup(args)
            checkpoint_positions = gene_mapping(panel, checkpoint_genes)
            matched = int((checkpoint_positions >= 0).sum())
            total = len(checkpoint_genes)
            print(
                f"Saved checkpoint coverage: {matched:,}/{total:,} features ({matched / total:.1%})",
                flush=True,
            )
            if matched >= 3 and (
                matched / total >= 0.8
                or (mode == "checkpoint" and args.allow_low_checkpoint_overlap)
            ):
                mode = "checkpoint"
            elif mode == "checkpoint":
                raise ValueError(
                    "Checkpoint coverage is too low. Use --mode panel-refit or explicitly opt into exploratory zero-padding."
                )
        if mode == "auto":
            mode = "panel-refit"
        print(f"Transfer mode: {mode}", flush=True)
        args.outdir.parent.mkdir(parents=True, exist_ok=True)
        work = Path(
            tempfile.mkdtemp(
                prefix=f".{args.outdir.name}.partial-", dir=args.outdir.parent
            )
        )
        print(f"Working directory: {work}", flush=True)
        if mode == "panel-refit":
            model_path, genes, setup = fit_panel_reference(args, panel, work)
            positions = gene_mapping(panel, genes)
        else:
            model_path, genes, positions = (
                args.reference_model,
                checkpoint_genes,
                checkpoint_positions,
            )
        pd.DataFrame(
            {"model_gene_id": genes, "measured_by_xenium": positions >= 0}
        ).to_csv(
            work / "model_gene_coverage.csv",
            index=False,
        )
        query_counts = count_matrix(source, "layers/counts")
        sketch, fit_rows = make_sketch(args, query_counts, obs, genes, positions, setup)
        model = adapt_query(args, sketch, model_path, work)
        scvi.settings.verbosity = "WARNING"
        table, latent = infer_all(
            args, query_counts, obs, genes, positions, setup, model, fit_rows
        )
        obs, keep, samples = filter_predictions(obs, table, work)
        latent = latent[keep]
        obsm = {
            "X_scanvi_Integrated_05": latent,
            "X_umap_scanvi_sketch": sketch_umap(obs, latent, args.seed),
            "spatial": source["obsm/spatial"][:][keep],
            source_umap: source[f"obsm/{source_umap}"][:][keep],
        }
        manifest = {
            "mode": mode,
            "query_path": str(args.input),
            "source_umap": source_umap,
            "reference_data": str(args.reference_data),
            "reference_label": args.reference_label,
            "reference_model": model_path.name
            if mode == "panel-refit"
            else str(model_path),
            "saved_checkpoint_features": total,
            "saved_checkpoint_features_measured": matched,
            "model_features_measured": int((positions >= 0).sum()),
            "model_features": len(genes),
            "fixed_checkpoint_covariates": setup["fixed_covariates"],
            "scvi_tools_version": scvi.__version__,
            "seed": args.seed,
            "min_confidence": args.min_confidence,
            "query_fit_cells": len(fit_rows),
            "input_cells": len(keep),
            "retained_cells": len(obs),
            "removed_unknown": len(keep) - len(obs),
            "retained_query_fit_cells": int(obs["scanvi_adaptation_sketch"].sum()),
            "settings": {
                k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()
            },
        }
    write_results(args, work, obs, obsm, manifest, table, keep, samples)
    if args.outdir.exists():
        raise FileExistsError(args.outdir)
    work.rename(args.outdir)
    print(f"Finished: {args.outdir / 'xenium_annotations.h5ad'}", flush=True)


if __name__ == "__main__":
    main()
