"""Map the reference's fine labels to curated labels and broad categories."""

import pandas as pd

LABEL = "Integrated_05"
UNLABELED = "Unknown"
LEVELS = (LABEL, "curated", "category")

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
    "Cycling plasma cell": "Plasma cells",
    "D cells (SST+)": "Enteroendocrine cell",
    "DZ GC cell": "B cells",
    "EC cells (TAC1+)": "Enteroendocrine cell",
    "EECs": "Enteroendocrine cell",
    "Enterocyte": "Enterocyte",
    "FCRL4+ Memory B": "B cells",
    "FDC": "ADAMDEC1+ stromal",
    "Fetal arterial EC": "Endothelial",
    "Fetal venous EC": "Endothelial",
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
    "LEC2 (MADCAM1+)": "Endothelial",
    "LEC3 (ADGRG3+)": "Endothelial",
    "LEC4 (STAB2+)": "Endothelial",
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
    "myofibroblast (RSPO2+)": "Myofibroblast",
    "N cells (NTS+)": "Enteroendocrine cell",
    "Naive B": "B cells",
    "NK cell": "NK cell",
    "NK T cell": "NK T cell",
    "Paneth": "Paneth",
    "pDC": "cDC",
    "Pericyte": "Pericyte",
    "Progenitor (NEUROG3+)": "Enteroendocrine cell",
    "RBC": "Red blood cells",
    "SELL+ CD4 T": "CD4 T cell",
    "SELL+ CD8 T": "Naïve CD8 T cell",
    "STAT1+ Naive B": "B cells",
    "Stem cells": "Stem cell",
    "Stromal 1 (ADAMDEC1+)": "ADAMDEC1+ stromal",
    "Stromal 1 (CCL11+)": "ADAMDEC1+ stromal",
    "Stromal 2 (CH25H+)": "Mesenchymal",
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
    "TRGV4 gdT": "NK T cell",
    "TRGV5/7 gdT": "NK T cell",
    "Tuft": "Tuft",
    "venous capillary": "Endothelial",
    "cycling EC": "Endothelial",
}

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


def label_table(classes):
    table = pd.DataFrame({LABEL: classes})
    for source, target, mapping in (
        (LABEL, "curated", map_curated),
        ("curated", "category", map_category),
    ):
        table[target] = table[source].map(mapping)
        missing = table.loc[table[target].isna(), source].unique()
        if len(missing):
            raise ValueError(f"Missing {target} mapping for {list(missing)}")
    return table


def add_label_levels(obs, table):
    # Index the small lookup table once per label and reuse its integer codes.
    labels = obs[LABEL]
    lookup = table.set_index(LABEL).loc[labels.cat.categories]
    if labels.isna().any() or UNLABELED in labels.cat.categories:
        raise ValueError("Filter unassigned predictions before mapping.")
    for level in LEVELS[1:]:
        mapped = pd.Categorical(lookup[level])
        obs[level] = pd.Categorical.from_codes(
            mapped.codes[labels.cat.codes.to_numpy()], categories=mapped.categories
        ).remove_unused_categories()
