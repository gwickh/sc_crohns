"""Static QC and preprocessing plots for the Xenium preprocessing workflow.

Plots use already sampled cell tables; summary bars use full cell totals.
No images, transcript points, or spatial-neighbour graphs are loaded here.
"""

from __future__ import annotations

import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

BEFORE = "#527b9b"
AFTER = "#db8b36"
PASS = "#23856d"
FAIL = "#aaaeb5"


def _say(message):
    print(f"PLOT {message}", flush=True)


def _numeric(frame, name):
    if name not in frame:
        return np.full(len(frame), np.nan)
    return pd.to_numeric(frame[name], errors="coerce").to_numpy(
        dtype=float, na_value=np.nan
    )


def _passed(frame):
    if "qc_pass" not in frame:
        return np.zeros(len(frame), dtype=bool)
    values = frame["qc_pass"]
    if pd.api.types.is_bool_dtype(values.dtype):
        return values.fillna(False).to_numpy(dtype=bool)
    return values.astype(str).str.lower().isin(["true", "1"]).to_numpy()


def _empty(ax, message):
    ax.text(
        0.5,
        0.5,
        message,
        transform=ax.transAxes,
        ha="center",
        va="center",
        color="#667085",
    )
    ax.set_xticks([])
    ax.set_yticks([])


def _save(fig, outdir, stem, outputs):
    fig.savefig(outdir / f"{stem}.png", dpi=180, bbox_inches="tight", facecolor="white")
    fig.savefig(outdir / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    outputs.append(stem)
    _say(f"{stem}.png / .pdf")


def _sample_order(summary, cells):
    if "sample_id" in summary:
        return list(dict.fromkeys(summary.sample_id.astype(str)))
    if "sample_id" in cells:
        return list(dict.fromkeys(cells.sample_id.astype(str)))
    return []


def _box(ax, cells, metric, samples, label):
    """IQR boxes with 5th/95th percentile whiskers; omitted empty strata."""
    if metric not in cells or "sample_id" not in cells or not len(cells):
        _empty(ax, f"{label}\nNot available")
        return
    values = _numeric(cells, metric)
    passed = _passed(cells)
    names = cells.sample_id.astype(str).to_numpy()
    drawn = False
    for i, sample in enumerate(samples):
        for after, offset, colour in [(False, -0.18, BEFORE), (True, 0.18, AFTER)]:
            selected = (names == sample) & np.isfinite(values) & (values >= 0)
            if after:
                selected &= passed
            data = np.log10(1.0 + values[selected])
            if not len(data):
                continue
            boxes = ax.boxplot(
                [data],
                positions=[i + offset],
                widths=0.30,
                patch_artist=True,
                showfliers=False,
                whis=(5, 95),
                manage_ticks=False,
                medianprops={"color": "#172033", "linewidth": 1},
            )
            for item in boxes["boxes"]:
                item.set_facecolor(colour)
                item.set_alpha(0.8)
            for key in ["whiskers", "caps"]:
                for item in boxes[key]:
                    item.set_color(colour)
            drawn = True
    if not drawn:
        _empty(ax, "No finite measurements")
        return
    ax.set_xticks(range(len(samples)), samples, rotation=60, ha="right", fontsize=8)
    ax.set_xlim(-0.7, max(0.7, len(samples) - 0.3))
    ax.set_ylabel(f"log10(1 + {label})")
    ax.grid(axis="y", alpha=0.18)


def _continuous(ax, x, y, value, label, *, size=2, cmap="viridis", aspect=False):
    finite = np.isfinite(x) & np.isfinite(y) & np.isfinite(value) & (value >= 0)
    if not finite.any():
        _empty(ax, f"{label}\nNo finite measurements")
        return
    transformed = np.log10(1 + value[finite])
    high = np.quantile(transformed, 0.99) if len(transformed) > 1 else transformed[0]
    high = max(float(high), 1e-6)
    points = ax.scatter(
        x[finite],
        y[finite],
        c=transformed,
        s=size,
        cmap=cmap,
        vmin=0,
        vmax=high,
        linewidths=0,
        rasterized=True,
    )
    bar = ax.figure.colorbar(points, ax=ax, fraction=0.045, pad=0.025, extend="max")
    bar.set_label(f"log10(1 + {label}); upper 1% clipped", fontsize=8)
    if aspect:
        ax.set_aspect("equal", adjustable="box")


def _categories(ax, x, y, values, title, *, size=2):
    values = pd.Series(values).astype(object).fillna("missing").astype(str).to_numpy()
    finite = np.isfinite(x) & np.isfinite(y)
    categories = sorted(set(values[finite]))
    if not categories:
        _empty(ax, f"{title}\nNot available")
        return
    palette = plt.get_cmap("tab20", max(1, len(categories)))
    for i, category in enumerate(categories):
        selected = finite & (values == category)
        ax.scatter(
            x[selected],
            y[selected],
            c=[palette(i)],
            s=size,
            linewidths=0,
            label=category,
            rasterized=True,
            alpha=0.8,
        )
    ax.legend(
        title=title,
        loc="upper left",
        bbox_to_anchor=(1.01, 1),
        frameon=False,
        fontsize=7,
        title_fontsize=8,
        ncols=max(1, int(np.ceil(len(categories) / 22))),
        markerscale=3,
    )


def _qc_overview(summary, cells, samples, outdir, outputs):
    fig, axes = plt.subplots(
        3, 2, figsize=(max(13, len(samples) * 0.75), 12), constrained_layout=True
    )
    fig.suptitle(
        "Preprocessing QC · bars: all cells; distributions: reproducibly sampled cells\n"
        "Before/after boxes: quartiles; whiskers: 5th–95th percentiles",
        fontsize=13,
    )
    x = np.arange(len(summary))
    if len(summary) and {"n_input", "n_retained", "sample_id"} <= set(summary):
        axes[0, 0].bar(
            x - 0.18, summary.n_input, width=0.36, color=BEFORE, label="before"
        )
        axes[0, 0].bar(
            x + 0.18, summary.n_retained, width=0.36, color=AFTER, label="after"
        )
        axes[0, 0].set_xticks(
            x, summary.sample_id.astype(str), rotation=60, ha="right", fontsize=8
        )
        axes[0, 0].set_ylabel("Cells · complete data")
        axes[0, 0].legend(frameon=False)
        counts = _numeric(summary, "n_input")
        retained = _numeric(summary, "n_retained")
        percentage = np.divide(
            100 * retained, counts, out=np.zeros_like(retained), where=counts > 0
        )
        axes[0, 1].bar(x, percentage, color=PASS)
        axes[0, 1].set_xticks(
            x, summary.sample_id.astype(str), rotation=60, ha="right", fontsize=8
        )
        axes[0, 1].set_ylim(0, 105)
        axes[0, 1].set_ylabel("Cells retained (%) · complete data")
    else:
        _empty(axes[0, 0], "No sample totals")
        _empty(axes[0, 1], "No retention totals")
    _box(axes[1, 0], cells, "total_counts", samples, "gene transcripts")
    _box(axes[1, 1], cells, "n_genes_by_counts", samples, "detected genes")
    _box(axes[2, 0], cells, "cell_area", samples, "cell area, µm²")
    _box(
        axes[2, 1],
        cells,
        "genomic_control_per_1000_gene",
        samples,
        "genomic controls / 1,000 gene transcripts",
    )
    for ax in axes.ravel()[2:]:
        if len(ax.lines):
            ax.legend(
                handles=[
                    Patch(facecolor=BEFORE, label="before"),
                    Patch(facecolor=AFTER, label="after"),
                ],
                frameon=False,
                fontsize=8,
            )
    _save(fig, outdir, "qc_overview", outputs)


def _qc_scatter(cells, outdir, outputs):
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.5), constrained_layout=True)
    fig.suptitle(
        f"Sampled cell QC · {len(cells):,} pre-filter cells displayed", fontsize=13
    )
    x = _numeric(cells, "total_counts")
    passed = _passed(cells)
    size = min(12, max(1, 250 / np.sqrt(max(1, len(cells)))))
    panels = [
        ("n_genes_by_counts", "Detected genes"),
        (
            "negative_control_per_1000_gene",
            "Negative controls / 1,000 gene transcripts",
        ),
        ("genomic_control_per_1000_gene", "Genomic controls / 1,000 gene transcripts"),
    ]
    for ax, (metric, label) in zip(axes, panels):
        y = _numeric(cells, metric)
        finite = np.isfinite(x) & np.isfinite(y) & (x >= 0) & (y >= 0)
        if not finite.any():
            _empty(ax, f"{label}\nNot available")
            continue
        for accepted, colour, name in [
            (False, FAIL, "failed QC"),
            (True, PASS, "retained"),
        ]:
            selected = finite & (passed == accepted)
            if selected.any():
                ax.scatter(
                    np.log10(1 + x[selected]),
                    np.log10(1 + y[selected]),
                    c=colour,
                    s=size,
                    linewidths=0,
                    alpha=0.5,
                    label=name,
                    rasterized=True,
                )
        ax.set_xlabel("log10(1 + gene transcripts)")
        ax.set_ylabel(f"log10(1 + {label.lower()})")
        ax.legend(frameon=False, fontsize=8, markerscale=4)
        ax.grid(alpha=0.15)
    _save(fig, outdir, "qc_counts_genes_controls", outputs)


def _spatial(cells, samples, outdir, outputs):
    if not {"x_centroid", "y_centroid", "sample_id"} <= set(cells):
        _say("Spatial QC skipped: centroid coordinates unavailable")
        return
    for sample in samples:
        sub = cells.loc[cells.sample_id.astype(str) == sample]
        x, y = _numeric(sub, "x_centroid"), _numeric(sub, "y_centroid")
        finite = np.isfinite(x) & np.isfinite(y)
        if not finite.any():
            _say(f"Spatial QC skipped for {sample}: no finite centroids")
            continue
        fig, axes = plt.subplots(2, 2, figsize=(11, 11), constrained_layout=True)
        size = min(12, max(1, 250 / np.sqrt(max(1, int(finite.sum())))))
        fig.suptitle(
            f"{sample} · sampled cell centroids ({finite.sum():,} displayed)\n"
            "Independent section coordinates; these are not cell boundaries",
            fontsize=12,
        )
        for ax, metric, label in [
            (axes[0, 0], "total_counts", "gene transcripts"),
            (axes[0, 1], "n_genes_by_counts", "detected genes"),
            (
                axes[1, 0],
                "genomic_control_per_1000_gene",
                "genomic controls / 1,000 gene transcripts",
            ),
        ]:
            _continuous(ax, x, y, _numeric(sub, metric), label, size=size, aspect=True)
            ax.set_title(label.capitalize(), fontsize=10)
        ax = axes[1, 1]
        passed = _passed(sub)
        for accepted, colour, name in [
            (False, FAIL, "failed QC"),
            (True, PASS, "retained"),
        ]:
            selected = finite & (passed == accepted)
            if selected.any():
                ax.scatter(
                    x[selected],
                    y[selected],
                    c=colour,
                    s=size,
                    linewidths=0,
                    label=name,
                    alpha=0.7,
                    rasterized=True,
                )
        ax.set_title("Cell QC", fontsize=10)
        ax.legend(frameon=False, fontsize=8, markerscale=4)
        ax.set_aspect("equal", adjustable="box")
        for ax in axes.ravel():
            ax.set_xlabel("x (µm)")
            ax.set_ylabel("y (µm)")
            ax.invert_yaxis()
        stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", sample).strip("._") or "sample"
        _save(fig, outdir, f"qc_spatial_{stem}", outputs)


def _gene_pca(genes, reference, outdir, outputs):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
    fig.suptitle("Gene selection and PCA · preprocessing reference", fontsize=13)
    means = _numeric(genes, "mean_log_expression")
    disp = _numeric(genes, "dispersions_norm")
    finite = np.isfinite(means) & np.isfinite(disp)
    hv = (
        genes["highly_variable"].fillna(False).to_numpy(dtype=bool)
        if "highly_variable" in genes
        else np.zeros(len(genes), dtype=bool)
    )
    if finite.any():
        for selected, colour, label in [
            (finite & ~hv, FAIL, "other genes"),
            (finite & hv, AFTER, "highly variable"),
        ]:
            if selected.any():
                axes[0].scatter(
                    means[selected],
                    disp[selected],
                    c=colour,
                    s=6,
                    label=label,
                    linewidths=0,
                    alpha=0.7,
                    rasterized=True,
                )
        axes[0].set_xlabel("Mean log expression")
        axes[0].set_ylabel("Normalised dispersion")
        axes[0].legend(frameon=False, fontsize=8)
        axes[0].set_title(f"{int(hv.sum()):,} of {len(genes):,} genes selected")
    else:
        _empty(axes[0], "HVG mean/dispersion measurements unavailable")
    batches = _numeric(genes, "highly_variable_nbatches")
    valid = np.isfinite(batches) & hv
    if valid.any():
        count = pd.Series(batches[valid].astype(int)).value_counts().sort_index()
        axes[1].bar(count.index, count.values, color=AFTER)
        axes[1].set_xlabel("Samples in which gene is highly variable")
        axes[1].set_ylabel("Selected genes")
    else:
        _empty(axes[1], "Per-sample HVG support unavailable")
    ratio = (
        np.asarray(reference.uns.get("pca", {}).get("variance_ratio", []), dtype=float)
        if reference is not None
        else np.array([])
    )
    if len(ratio) and np.isfinite(ratio).any():
        pcs = np.arange(1, len(ratio) + 1)
        axes[2].plot(pcs, ratio * 100, "o-", color=BEFORE, ms=3)
        axes[2].set_xlabel("Principal component")
        axes[2].set_ylabel("Variance explained (%)", color=BEFORE)
        right = axes[2].twinx()
        right.plot(pcs, np.cumsum(ratio) * 100, "-", color=AFTER)
        right.set_ylabel("Cumulative variance (%)", color=AFTER)
        right.set_ylim(0, max(100, float(np.nansum(ratio) * 100)))
    else:
        _empty(axes[2], "PCA variance unavailable")
    _save(fig, outdir, "hvg_pca_diagnostics", outputs)


def _umap(reference, outdir, outputs):
    if reference is None or not len(reference) or "X_umap" not in reference.obsm:
        _say("UMAP plots skipped: no reference embedding")
        return
    coordinates = np.asarray(reference.obsm["X_umap"])
    if coordinates.ndim != 2 or coordinates.shape[1] < 2:
        _say("UMAP plots skipped: embedding has fewer than two dimensions")
        return
    chosen = np.arange(len(reference))
    if len(chosen) > 200_000:
        chosen = np.sort(
            np.random.default_rng(0).choice(chosen, 200_000, replace=False)
        )
    obs = reference.obs.iloc[chosen]
    x, y = coordinates[chosen, 0], coordinates[chosen, 1]
    size = min(18, max(1, 500 / np.sqrt(max(1, len(chosen)))))
    if not (np.isfinite(x) & np.isfinite(y)).any():
        _say("UMAP plots skipped: no finite reference coordinates")
        return
    fig, axes = plt.subplots(2, 2, figsize=(17, 12), constrained_layout=True)
    fig.suptitle(
        f"Preprocessing reference UMAP · {len(chosen):,}/{len(reference):,} reference cells displayed\n"
        "Clusters are exploratory groups, not cell-type annotations",
        fontsize=13,
    )
    for ax, key, title in [
        (axes[0, 0], "sample_id", "Sample"),
        (axes[0, 1], "leiden", "Leiden cluster"),
    ]:
        if key in obs:
            _categories(ax, x, y, obs[key], title, size=size)
        else:
            _empty(ax, f"{title}\nNot available")
        ax.set_title(title)
    _continuous(
        axes[1, 0], x, y, _numeric(obs, "total_counts"), "gene transcripts", size=size
    )
    _continuous(
        axes[1, 1],
        x,
        y,
        _numeric(obs, "n_genes_by_counts"),
        "detected genes",
        size=size,
    )
    axes[1, 0].set_title("Gene transcripts per cell")
    axes[1, 1].set_title("Detected genes per cell")
    for ax in axes.ravel():
        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        ax.set_xticks([])
        ax.set_yticks([])
    _save(fig, outdir, "reference_umap", outputs)


def make_plots(
    summary: pd.DataFrame,
    cells: pd.DataFrame,
    genes: pd.DataFrame,
    reference,
    outdir: Path,
) -> list[str]:
    """Write PNG/PDF scientific figures and return their basename strings.

    ``cells`` must be a reproducibly sampled pre-filter table. Summary counts
    must describe complete data. Missing optional measurements are labelled,
    and no retained cells/reference embedding is a valid report condition.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    outputs = []
    samples = _sample_order(summary, cells)
    _qc_overview(summary, cells, samples, outdir, outputs)
    _qc_scatter(cells, outdir, outputs)
    _spatial(cells, samples, outdir, outputs)
    _gene_pca(genes, reference, outdir, outputs)
    _umap(reference, outdir, outputs)
    return outputs
