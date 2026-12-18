"""Reproducible sample-balanced row selection for the two Xenium stages."""
import numpy as np
import pandas as pd


def balanced_indices(labels, maximum, seed):
    codes = pd.Categorical(labels).remove_unused_categories().codes
    if not len(codes) or codes.min() < 0:
        raise ValueError("Sampling requires nonempty sample IDs for every cell.")
    if len(codes) <= maximum:
        return np.arange(len(codes))
    sizes = np.bincount(codes)
    if maximum < len(sizes):
        raise ValueError("Increase the sketch size to represent every sample.")
    rng = np.random.default_rng(seed)
    order = np.argsort(codes, kind="stable")
    groups = np.split(order, np.cumsum(sizes)[:-1])
    quotas = np.zeros_like(sizes)
    left = maximum
    while left:
        available = np.flatnonzero(quotas < sizes)
        share = left // len(available)
        if share == 0:
            quotas[available[:left]] += 1
            break
        increments = np.minimum(sizes[available] - quotas[available], share)
        quotas[available] += increments
        left -= increments.sum()
    return np.sort(np.concatenate([
        rng.choice(group, size=quota, replace=False)
        for group, quota in zip(groups, quotas)
    ]))


def adaptation_rows(sample_ids, informative, target, seed):
    """Sample without replacement after excluding zero model-gene counts."""
    eligible = np.flatnonzero(informative)
    groups = sample_ids.iloc[eligible]
    missing = set(sample_ids.unique()) - set(groups.unique())
    if missing:
        raise ValueError(f"No informative cells for samples {sorted(missing)}")
    if len(eligible) < target:
        raise ValueError(
            f"Requested {target:,} adaptation cells but only {len(eligible):,} "
            "have model-gene counts. Lower --fit-cells to run on a smaller dataset."
        )
    return eligible[balanced_indices(groups, target, seed)]
