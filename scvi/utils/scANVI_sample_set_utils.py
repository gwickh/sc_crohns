"""Prepare the query cohort and adapt the existing GCA scANVI classifier."""

from pathlib import Path

import anndata as ad
import h5py
import pandas as pd
import scvi
from scipy.sparse import vstack


PLATFORM_BATCHES = {"10X_Chromium": "10X", "10X_Genomics": "10X", "Parse": "Parse"}
SAMPLE_SET_BATCHES = {
    "10x": ("10X",),
    "parse": ("Parse",),
    "combined": ("10X", "Parse"),
}
LABEL = "Integrated_05"


def read_query(
    query_path: Path,
    reference_genes: pd.Index,
    sample_set: str,
) -> ad.AnnData:
    """Read selected singlets and reference genes from the H5AD counts layer."""
    batches = SAMPLE_SET_BATCHES[sample_set]
    with h5py.File(query_path, "r") as source:
        obs = ad.io.read_elem(source["obs"])
        var = ad.io.read_elem(source["var"])

        batch = obs["platform"].map(PLATFORM_BATCHES)
        keep = (obs["predicted_doublet"] != "doublet") & batch.isin(batches)
        query_obs = obs.loc[keep].copy()
        query_obs["batch"] = batch.loc[keep].astype("category")
        query_obs["labels_scanvi"] = "Unknown"

        missing_batches = set(batches).difference(query_obs["batch"])
        if missing_batches:
            raise ValueError(
                f"No eligible cells for {sample_set}: {sorted(missing_batches)}"
            )
        if not query_obs.index.is_unique or not var.index.is_unique:
            raise ValueError("The query requires unique cell barcodes and gene IDs.")

        shared_genes = reference_genes.intersection(var.index)
        if shared_genes.empty:
            raise ValueError("No reference genes match the query's Ensembl gene IDs.")
        columns = var.index.get_indexer(shared_genes)
        counts = ad.io.sparse_dataset(source["layers/counts"])
        selected_rows = keep.to_numpy(dtype=bool)
        blocks = []
        # Read contiguous CSR row blocks, skipping blocks outside the cohort.
        for start in range(0, len(obs), 4096):
            stop = min(start + 4096, len(obs))
            keep_block = selected_rows[start:stop]
            if keep_block.any():
                block = counts[start:stop, :][keep_block, :][:, columns]
                blocks.append(block)
        query_counts = vstack(blocks, format="csr", dtype="float32")

    print(
        f"{sample_set}: {len(query_obs):,} cells "
        f"({query_obs['batch'].value_counts().to_dict()}) and "
        f"{len(shared_genes):,}/{len(reference_genes):,} reference genes",
        flush=True,
    )
    # The saved model's registry reads counts from X.
    return ad.AnnData(X=query_counts, obs=query_obs, var=var.loc[shared_genes].copy())


def run_label_transfer(
    query_path: Path,
    reference_model: Path,
    sample_set: str,
    output_dir: Path,
) -> None:
    """Adapt the checkpoint and save the fitted model, labels and embeddings."""
    scvi.settings.seed = 0
    pd.options.mode.string_storage = "python"
    ad.settings.allow_write_nullable_strings = True

    model_path = str(reference_model)
    reference_genes = scvi.model.SCANVI.prepare_query_anndata(
        None,
        model_path,
        return_reference_var_names=True,
    )
    adata = read_query(query_path, reference_genes, sample_set)
    scvi.model.SCANVI.prepare_query_anndata(adata, model_path)
    model = scvi.model.SCANVI.load_query_data(adata, model_path)
    model.train(
        max_epochs=100,
        check_val_every_n_epoch=1,
        early_stopping=True,
        early_stopping_monitor="validation_loss",
        early_stopping_patience=10,
        early_stopping_min_delta=0.0,
        plan_kwargs={
            "lr": 5e-4,
            "weight_decay": 1e-6,
            "eps": 0.01,
            "n_epochs_kl_warmup": 10,
        },
        batch_size=512,
        default_root_dir=str(output_dir),
    )

    adata.obs[LABEL] = model.predict()
    adata.obsm[f"X_embeddings_{LABEL}"] = model.get_latent_representation()
    adata.layers["counts"] = adata.X
    adata.uns["label_transfer"] = {
        "sample_set": sample_set,
        "reference_model": model_path,
        "query_path": str(query_path),
        "query_layer": "counts",
    }
    model.save(output_dir / "scanvi_model_query")
    model.predict(soft=True).to_csv(
        output_dir / f"query_soft_labels_{LABEL}.csv", sep="\t"
    )
    adata.write_h5ad(output_dir / "query_concat.h5ad")
