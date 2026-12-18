"""Prepare count inputs and fit or adapt the Integrated_05 scANVI model."""

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

import scvi

from .xenium_labels import UNLABELED, label_table


def ensembl_ids(values):
    return (
        pd.Index(values, dtype="string")
        .str.strip()
        .str.replace(r"^(ENSG[0-9]+)\.[0-9]+$", r"\1", regex=True)
    )


def count_matrix(handle, location):
    data = handle[location]
    return ad.io.sparse_dataset(data) if isinstance(data, h5py.Group) else data


def check_counts(matrix, source):
    values = matrix.data
    if not (
        np.isfinite(values).all()
        and (values >= 0).all()
        and np.equal(values, np.floor(values)).all()
    ):
        raise ValueError(
            f"{source} must contain finite, nonnegative integer raw counts."
        )


def gene_mapping(query_vars, model_vars):
    ids = ensembl_ids(query_vars)
    model_ids = ensembl_ids(model_vars)
    if ids.hasnans or not ids.is_unique or model_ids.hasnans or not model_ids.is_unique:
        raise ValueError(
            "Gene IDs must be present and unique after Ensembl version stripping."
        )
    return ids.get_indexer(model_ids)


def align_counts(counts, positions):
    # Positions are in model order. Negative entries correspond to unmeasured genes.
    measured = np.flatnonzero(positions >= 0)
    aligned = sparse.csr_matrix(counts[:, positions[measured]], dtype=np.float32)
    if len(measured) < len(positions):
        aligned = sparse.csr_matrix(
            (aligned.data, measured[aligned.indices], aligned.indptr),
            shape=(counts.shape[0], len(positions)),
        )
    aligned.eliminate_zeros()
    aligned.sort_indices()
    return aligned


def make_query(counts, obs, genes, setup):
    batch_key = setup["batch_key"]
    labels_key = setup["labels_key"]
    obs = pd.DataFrame(
        index=obs.index.copy(),
        data={
            batch_key: "Xenium:" + obs["sample_id"].astype(str),
            labels_key: setup["unlabeled_category"],
        },
    )
    for key, value in setup["fixed_covariates"].items():
        obs[key] = value
    query = ad.AnnData(X=counts, obs=obs, var=pd.DataFrame(index=genes.copy()))
    if setup["layer"] is not None:
        query.layers[setup["layer"]] = counts
    return query


def checkpoint_setup(args):
    path = str(args.reference_model)
    genes = pd.Index(
        scvi.model.SCANVI.prepare_query_anndata(
            None,
            path,
            return_reference_var_names=True,
        )
    )
    registry = scvi.model.SCANVI.load_registry(path)
    setup = registry["setup_args"]
    if not setup["batch_key"] or setup["unlabeled_category"] != UNLABELED:
        raise ValueError(
            "Expected a checkpoint with a batch key and the Unknown unlabeled category."
        )
    if setup.get("size_factor_key") or setup.get("categorical_covariate_keys"):
        raise ValueError(
            "This checkpoint requires unsupported size-factor or categorical covariates."
        )
    continuous = setup.get("continuous_covariate_keys") or []
    if set(continuous) - {"pct_counts_mt"}:
        raise ValueError(f"Unsupported checkpoint covariates: {continuous}")
    setup["fixed_covariates"] = {}
    if continuous:
        with h5py.File(args.reference_data, "r") as source:
            mt = ad.io.read_elem(source["obs/pct_counts_mt"])
        fixed = pd.Series(mt).median()
        if not np.isfinite(fixed):
            raise ValueError("Could not determine the reference median pct_counts_mt.")
        setup["fixed_covariates"]["pct_counts_mt"] = float(fixed)
    return genes, setup


def fit_panel_reference(args, panel, output_dir):
    with h5py.File(args.reference_data, "r") as source:
        var = ad.io.read_elem(source["var"])
        obs = ad.io.read_elem(source["obs"])
        gene_key = next(
            (key for key in ("gene_ids", "gene_id", "ensembl_id") if key in var), None
        )
        ids = ensembl_ids(var[gene_key] if gene_key else var.index)
        panel_ids = ensembl_ids(panel)
        valid = np.flatnonzero(ids.notna() & ids.isin(panel_ids))
        if not ids[valid].is_unique:
            raise ValueError("A Xenium panel gene maps to multiple reference columns.")
        mapping = gene_mapping(ids[valid], panel_ids)
        overlap = mapping >= 0
        if overlap.sum() < 3:
            raise ValueError(
                f"Only {overlap.sum()} panel genes match the labelled reference."
            )
        # Keep panel order in the new model, with the source's exact count column mapping.
        genes = pd.Index(panel_ids[overlap], dtype=str, name="gene_id")
        columns = valid[mapping[overlap]]
        path = "layers/counts" if "layers/counts" in source else "X"
        counts = count_matrix(source, path)
        blocks = []
        for start in range(0, len(obs), args.chunk_cells):
            block = sparse.csr_matrix(
                counts[start : start + args.chunk_cells, :][:, columns]
            )
            check_counts(block, f"{args.reference_data}/{path}")
            blocks.append(block)
        counts = sparse.vstack(blocks, format="csr", dtype=np.float32)
    counts.eliminate_zeros()
    informative = np.diff(counts.indptr) > 0
    obs = obs.loc[informative, [args.reference_batch, args.reference_label]].copy()
    if obs[args.reference_batch].isna().any():
        raise ValueError(
            f"Missing values in the reference batch column {args.reference_batch}."
        )
    obs["batch"] = obs[args.reference_batch].astype(str)
    obs["labels_scanvi"] = (
        obs[args.reference_label].astype("string").fillna(UNLABELED).astype(str)
    )
    if obs.loc[obs.labels_scanvi != UNLABELED, "labels_scanvi"].nunique() < 2:
        raise ValueError(
            "The shared-panel reference needs at least two labelled cell types."
        )
    label_table(obs.loc[obs.labels_scanvi != UNLABELED, "labels_scanvi"].unique())
    ref = ad.AnnData(
        X=counts[informative],
        obs=obs[["batch", "labels_scanvi"]],
        var=pd.DataFrame(index=genes),
    )
    print(
        f"Panel reference: {ref.n_obs:,} cells × {ref.n_vars:,} shared genes; raw counts from {path}",
        flush=True,
    )
    scvi.model.SCVI.setup_anndata(ref, batch_key="batch")
    vae = scvi.model.SCVI(
        ref,
        n_hidden=128,
        n_latent=20,
        n_layers=2,
        dropout_rate=0.1,
        use_layer_norm="both",
        use_batch_norm="none",
        encode_covariates=True,
    )
    vae.train(
        **training_options(args, args.reference_epochs, output_dir), early_stopping=True
    )
    model = scvi.model.SCANVI.from_scvi_model(
        vae,
        labels_key="labels_scanvi",
        unlabeled_category=UNLABELED,
    )
    model.train(
        **training_options(args, args.scanvi_epochs, output_dir),
        early_stopping=True,
        n_samples_per_label=100,
        plan_kwargs={"classification_ratio": 10, "lr": 1e-3},
    )
    model_path = output_dir / "panel_scanvi_reference"
    model.save(model_path)
    for prefix, trained in (("reference_scvi", vae), ("reference_scanvi", model)):
        for name, frame in trained.history.items():
            frame.to_csv(output_dir / f"{prefix}_history_{name}.csv")
    obs.groupby(["batch", "labels_scanvi"], observed=True).size().rename(
        "n_cells"
    ).to_csv(output_dir / "panel_reference_label_counts.csv")
    setup = dict(
        batch_key="batch",
        labels_key="labels_scanvi",
        unlabeled_category=UNLABELED,
        layer=None,
        fixed_covariates={},
    )
    return model_path, genes, setup


def training_options(args, epochs, output_dir):
    return dict(
        max_epochs=epochs,
        batch_size=args.batch_size,
        accelerator=args.accelerator,
        devices=1,
        check_val_every_n_epoch=1,
        default_root_dir=str(output_dir),
        enable_progress_bar=False,
    )


def adapt_query(args, sketch, model_path, output_dir):
    # Predicting each chunk with the adapted model reuses the query batch registry.
    model = scvi.model.SCANVI.load_query_data(
        sketch, str(model_path), freeze_classifier=True
    )
    model.train(
        **training_options(args, args.query_epochs, output_dir),
        early_stopping=True,
        early_stopping_monitor="validation_loss",
        early_stopping_patience=10,
        plan_kwargs={
            "lr": 5e-4,
            "weight_decay": 0.0,
            "eps": 0.01,
            "n_epochs_kl_warmup": 10,
        },
    )
    model.save(output_dir / "xenium_scanvi_query")
    for name, frame in model.history.items():
        frame.to_csv(output_dir / f"query_history_{name}.csv")
    return model
