"""Plot the three annotation levels and scANVI confidence on shared coordinates."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgba_array
from matplotlib.lines import Line2D
from scanpy.plotting.palettes import default_102, default_20

from .xenium_labels import LEVELS


def annotation_palettes(table):
    palettes = {}
    for level in LEVELS:
        labels = sorted(table[level].unique())
        colors = default_20 if len(labels) <= len(default_20) else default_102
        palettes[level] = dict(zip(labels, colors, strict=False))
        if len(palettes[level]) != len(labels):
            raise ValueError(f"Insufficient colours for {level}.")
    return palettes


def plot_annotations(xy, obs, title, path, palettes, min_confidence, *, spatial=False):
    finite = np.isfinite(xy).all(axis=1)
    xy = xy[finite]
    obs = obs.iloc[np.flatnonzero(finite)]
    if not len(obs):
        fig, ax = plt.subplots(figsize=(8, 4))
        ax.set_axis_off()
        ax.text(0.5, 0.5, "No retained cells with coordinates", ha="center")
        ax.set_title(title)
        fig.savefig(path, dpi=180)
        plt.close(fig)
        return

    # Give the fine labels a two-column legend, leaving the data area unobstructed.
    fig = plt.figure(figsize=(20, 13), layout="constrained")
    fig.get_layout_engine().set(hspace=0.10, wspace=0.02)
    grid = fig.add_gridspec(2, 4, width_ratios=[6, 5.3, 6, 3.1])
    args = dict(s=np.clip(170_000 / len(obs), 0.45, 4), linewidths=0, rasterized=True)
    fig.suptitle(f"{title}   ·   {len(obs):,} cells", fontsize=17, fontweight="bold")
    for i, level in enumerate((*LEVELS, "scanvi_confidence")):
        row, col = divmod(i, 2)
        ax = fig.add_subplot(grid[row, 2 * col])
        key = fig.add_subplot(grid[row, 2 * col + 1])
        key.set_axis_off()
        if level in LEVELS:
            labels = obs[level].cat.remove_unused_categories()
            names = labels.cat.categories
            colors = [palettes[level][label] for label in names]
            ax.scatter(*xy.T, c=to_rgba_array(colors)[labels.cat.codes.to_numpy()], **args)
            handles = [
                Line2D([], [], marker="o", markersize=5, linestyle="none",
                       markerfacecolor=color, markeredgecolor="none", label=name)
                for name, color in zip(names, colors)
            ]
            key.legend(
                handles=handles, loc="center left", frameon=False,
                ncol=2 if len(names) > 32 else 1,
                fontsize=7.5 if len(names) > 32 else 9,
                handletextpad=0.35, handlelength=0.8, labelspacing=0.30, columnspacing=1,
            )
            ax.set_title(level, fontsize=14)
        else:
            points = ax.scatter(*xy.T, c=obs[level].to_numpy(), cmap="viridis",
                                vmin=min(min_confidence, 0.99), vmax=1, **args)
            fig.colorbar(points, cax=key.inset_axes([0.06, 0.15, 0.08, 0.7]),
                         label="Top class probability")
            ax.set_title("scANVI confidence", fontsize=14)
        ax.set_aspect("equal", adjustable="box")
        if spatial:
            ax.set(xlabel="X (µm)", ylabel="Y (µm)")
            ax.invert_yaxis()
        else:
            ax.set(xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
