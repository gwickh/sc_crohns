#!/usr/bin/env python3
"""
Export complete Xenium RNA bundles to OUTDIR/spatialdata, without filtering.
"""

from __future__ import annotations

import argparse
import errno
import gzip
import hashlib
import importlib.metadata
import json
import re
import sys
import tempfile
import traceback
import uuid
import xml.etree.ElementTree as ET
from contextlib import ExitStack
from datetime import datetime, timezone
from pathlib import Path

VERSION = "1.0.1"
DEFAULT_INPUT = "project-area/data/data_transfers/transfer_sanger_spatial_261015/resegmented/Edi_sanger_crohns/resegmented_xenium_bundle_proseg_none_disable-ui_true"
PACKAGES = (
    "spatialdata",
    "spatialdata-io",
    "anndata",
    "scanpy",
    "numpy",
    "pandas",
    "scipy",
    "pyarrow",
    "dask",
    "zarr",
    "tifffile",
    "imagecodecs",
)


def say(message):
    print(message, flush=True)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dependencies():
    global np, pd, sp, pq, da, dask, tifffile, sd
    import dask
    import dask.array as da
    import numpy as np
    import pandas as pd
    import pyarrow.parquet as pq
    import scipy.sparse as sp
    import spatialdata as sd
    import tifffile


def versions():
    return {name: importlib.metadata.version(name) for name in PACKAGES}


def discover_bundles(path):
    path = Path(path).expanduser().resolve()
    if (path / "experiment.xenium").is_file():
        return [path]
    require(path.is_dir(), f"Input directory unavailable: {path}")
    found = sorted(p.parent for p in path.glob("*/experiment.xenium"))
    require(bool(found), f"No Xenium bundles found immediately under {path}")
    return found


def sample_name(bundle):
    meta = json.loads((bundle / "experiment.xenium").read_text())
    region = str(meta.get("region_name", bundle.name))
    match = re.match(r"(DU\d+)(?:-|$)", region, re.IGNORECASE)
    return match.group(1).upper() if match else region


def safe_name(text):
    value = re.sub(r"[^a-zA-Z0-9_.-]+", "_", str(text)).strip("._")
    require(bool(value), "Empty sample name")
    return value


def source_inventory(bundle):
    # Metadata fingerprints, not checksums of terabytes of input imagery.
    return {
        str(p.relative_to(bundle)): [p.stat().st_size, p.stat().st_mtime_ns]
        for p in sorted(bundle.rglob("*"))
        if p.is_file()
        and not any(part.startswith(".") for part in p.relative_to(bundle).parts)
    }


def copy_matrix(source, destination):
    """Tolerate only an SMB close cancellation AFTER a complete verified read."""
    before = source.stat()
    handle = source.open("rb")
    copied = 0
    complete = False
    try:
        with destination.open("wb") as out:
            while chunk := handle.read(8 * 1024 * 1024):
                out.write(chunk)
                copied += len(chunk)
        after = source.stat()
        require(
            copied == before.st_size == after.st_size
            and before.st_mtime_ns == after.st_mtime_ns,
            "Source H5 changed or was truncated during local staging",
        )
        complete = True
    finally:
        try:
            handle.close()
        except OSError as exc:
            if not (complete and exc.errno == errno.ECANCELED):
                raise
            say("WARN: SMB cancelled source close after a complete verified H5 copy")


def staged_bundle(bundle, resources):
    staging = Path(
        resources.enter_context(tempfile.TemporaryDirectory(prefix="xenium-h5-")),
    )
    for item in bundle.iterdir():
        if item.name == "cell_feature_matrix.h5":
            copy_matrix(item, staging / item.name)
        else:
            (staging / item.name).symlink_to(item, target_is_directory=item.is_dir())
    return staging


def matrix_digest(matrix):
    require(sp.issparse(matrix), "Count matrix must remain sparse")
    matrix = matrix.tocsr(copy=False)
    digest = hashlib.sha256(str(matrix.shape).encode())
    for array in (matrix.data, matrix.indices, matrix.indptr):
        digest.update(str(array.dtype).encode())
        view = memoryview(np.ascontiguousarray(array)).cast("B")
        for offset in range(0, len(view), 8 * 1024 * 1024):
            digest.update(view[offset : offset + 8 * 1024 * 1024])
    return digest.hexdigest()


def array_equal(actual, expected, description):
    require(
        np.array_equal(np.asarray(actual), np.asarray(expected), equal_nan=False),
        description,
    )


def column_digests(frame):
    return {
        str(name): hashlib.sha256(
            pd.util.hash_pandas_object(frame[name], index=False).to_numpy().tobytes(),
        ).hexdigest()
        for name in frame
    }


def geometry_digest(frame):
    digest = hashlib.sha256()
    for start in range(0, len(frame), 5000):
        for value in frame.geometry.iloc[start : start + 5000].to_wkb():
            digest.update(len(value).to_bytes(8, "little"))
            digest.update(value)
    return digest.hexdigest()


def validate_matrix_against_h5(table, h5_path):
    import h5py

    matrix = table.X.tocsr(copy=False)
    with h5py.File(h5_path, "r") as handle:
        group = handle["matrix"]
        array_equal(
            matrix.shape,
            group["shape"][:][::-1],
            "H5/matrix dimensions differ",
        )
        barcodes = group["barcodes"][:].astype(str)
        array_equal(
            table.obs_names.astype(str),
            barcodes,
            "H5/table row barcodes differ",
        )
        array_equal(
            table.obs.cell_id.astype(str),
            barcodes,
            "H5/cell-summary identities differ",
        )
        array_equal(
            table.var.gene_ids.astype(str),
            group["features/id"][:].astype(str),
            "H5 feature IDs differ",
        )
        for name, actual in (
            ("data", matrix.data),
            ("indices", matrix.indices),
            ("indptr", matrix.indptr),
        ):
            stored = group[name]
            require(len(actual) == len(stored), f"H5 {name} length differs")
            for start in range(0, len(actual), 1_000_000):
                array_equal(
                    actual[start : start + 1_000_000],
                    stored[start : start + 1_000_000],
                    f"Count matrix differs from H5 {name} at {start}",
                )


def read_cell_id_map(path, native_ids, expected_labels=None):
    """
    Distinguish valid Ranger removals/creations from duplicate output cells.

    Ranger records removed input polygons with blank output ID AND label. These
    rows are provenance, not output cells. Created output cells can instead have
    a blank imported ID. See 10x's Imported Cell ID CSV Map documentation.
    """
    import numpy as np
    import pandas as pd

    columns = [
        "Imported cell ID",
        "Xenium Ranger new cell ID",
        "Xenium Ranger new cell label",
    ]
    mapped = pd.read_csv(path, dtype=str, keep_default_na=False)
    require(
        set(columns) <= set(mapped.columns),
        f"Missing named columns in cell_id_map: {set(columns) - set(mapped.columns)}",
    )
    mapped = mapped.loc[:, columns].copy()
    output_id, label_column = columns[1:]
    mapped[output_id] = mapped[output_id].str.strip()
    removed_mask = mapped[output_id].eq("")
    removed = mapped.loc[removed_mask].copy()
    require(
        removed[label_column].str.strip().eq("").all(),
        "Removed cell_id_map rows must have blank output labels",
    )
    require(
        removed[columns[0]].str.strip().ne("").all(),
        "Empty imported/output identity in cell_id_map",
    )
    active = mapped.loc[~removed_mask].copy()
    require(active[output_id].is_unique, "Duplicate NONBLANK Ranger IDs in cell_id_map")
    native = pd.Index(np.asarray(native_ids, dtype=str), name=output_id)
    require(
        native.is_unique and (native.str.len() > 0).all(),
        "Invalid native output cell IDs",
    )
    missing, unexpected = (
        native.difference(active[output_id]),
        pd.Index(active[output_id]).difference(native),
    )
    require(
        not len(missing) and not len(unexpected),
        f"cell_id_map output coverage differs: {len(missing)} missing, {len(unexpected)} unexpected IDs",
    )
    labels = pd.to_numeric(active[label_column], errors="coerce").to_numpy(dtype=float)
    require(
        np.isfinite(labels).all()
        and (labels > 0).all()
        and (labels == np.floor(labels)).all()
        and (labels <= np.iinfo(np.uint32).max).all(),
        "Active Ranger labels must be positive uint32 integers",
    )
    active[label_column] = labels.astype(np.int64)
    require(
        active[label_column].is_unique,
        "Duplicate active Ranger labels in cell_id_map",
    )
    active["ranger_created_cell"] = active[columns[0]].str.strip().eq("")
    aligned = active.set_index(output_id, drop=False).loc[native].copy()
    if expected_labels is not None:
        require(
            np.array_equal(
                aligned[label_column].to_numpy(),
                np.asarray(expected_labels),
            ),
            "cell_id_map labels disagree with cell raster linkage",
        )
    summary = {
        "n_rows": len(mapped),
        "n_active_cells": len(active),
        "n_removed_imported_cells": len(removed),
        "n_created_cells": int(active.ranger_created_cell.sum()),
    }
    return aligned, removed, summary


def enrich_table(table, bundle, sample_id, metadata):
    cells = pd.read_parquet(bundle / "cells.parquet")
    require(cells.cell_id.is_unique, "Duplicate source cell IDs")
    native = table.obs["cell_id"].astype(str)
    require(native.is_unique, "Duplicate matrix cell IDs")
    require(
        set(native) == set(cells.cell_id.astype(str)),
        "Matrix/cell-summary IDs do not match exactly",
    )
    aligned = cells.set_index("cell_id").loc[native]
    for column in aligned:
        require(
            column not in {"region", "cell_labels", "nucleus_labels"},
            f"Cell metadata collides with spatial linkage: {column}",
        )
        table.obs[column] = aligned[column].to_numpy()
    table.obs["sample_id"] = sample_id
    table.obs["segmentation_stage"] = "proseg_imported"
    for key, value in metadata.items():
        require(key not in table.obs.columns, f"Sample metadata would overwrite {key}")
        table.obs[key] = value
    table.obs_names = pd.Index(
        [f"{sample_id}:proseg:{cell}" for cell in native],
        name="global_cell_id",
    )
    table.obsm["spatial"] = aligned[["x_centroid", "y_centroid"]].to_numpy(dtype=float)
    table.uns["spatial_coordinate_units"] = (
        "micrometres; independent section coordinates"
    )
    table.uns["xenium_experiment_json"] = (bundle / "experiment.xenium").read_text()
    if (bundle / "gene_panel.json").is_file():
        table.uns["xenium_gene_panel_json"] = (bundle / "gene_panel.json").read_text()
        panel = json.loads(table.uns["xenium_gene_panel_json"])
        origins, coverage = {}, {}
        for target in panel.get("payload", {}).get("targets", []):
            info = target.get("type", {}).get("data", {})
            if not isinstance(info, dict):
                continue
            category = target.get("source", {}).get("category")
            origin = {"base": "predesigned", "current": "custom"}.get(
                category,
                "not_gene_or_unknown",
            )
            for identifier in (info.get("id"), info.get("name")):
                if identifier:
                    origins[identifier] = origin
                    coverage[identifier] = target.get("info", {}).get(
                        "gene_coverage",
                        np.nan,
                    )
        table.var["gene_symbol"] = table.var_names.astype(str)
        table.var["panel_origin"] = (
            table.var.gene_ids.map(origins)
            .fillna(table.var.gene_symbol.map(origins))
            .fillna("not_gene_or_unknown")
            .astype(str)
        )
        table.var["probe_set_coverage"] = table.var.gene_ids.map(coverage).fillna(
            table.var.gene_symbol.map(coverage),
        )
    if (bundle / "metrics_summary.csv").is_file():
        table.uns["xenium_metrics"] = pd.read_csv(bundle / "metrics_summary.csv")
    mapping = bundle / "cell_id_map.csv.gz"
    if mapping.is_file():
        active, removed, summary = read_cell_id_map(
            mapping,
            native,
            table.obs["cell_labels"].to_numpy(),
        )
        table.obs["imported_cell_id"] = active["Imported cell ID"].to_numpy()
        table.obs["ranger_created_cell"] = active.ranger_created_cell.to_numpy()
        table.uns["cell_id_map_summary"] = summary
        table.uns["removed_imported_cells"] = removed.reset_index(drop=True)
    # Preserve preliminary analysis; do not mistake it for cohort-level results.
    other = {}
    for path in sorted((bundle / "analysis").rglob("*.csv")):
        rel = path.relative_to(bundle / "analysis")
        key = safe_name("__".join(rel.parts[:-1]))
        frame = pd.read_csv(path)
        if path.name in {"clusters.csv", "projection.csv"}:
            require(
                "Barcode" in frame and frame.Barcode.is_unique,
                f"Invalid analysis cell IDs: {rel}",
            )
            require(
                frame.Barcode.isin(native).all(),
                f"Unknown analysis cell IDs: {rel}",
            )
            frame = frame.set_index("Barcode").reindex(native)
            if path.name == "clusters.csv":
                table.obs["ranger_" + key] = pd.Categorical(frame.iloc[:, 0])
            else:
                table.obsm["X_ranger_" + key] = frame.to_numpy(dtype=np.float32)
        else:
            other[safe_name("__".join(rel.parts))] = frame
    table.uns["ranger_analysis_tables"] = other
    return cells, aligned


def ome_spacing(xml, meta):
    pixels = ET.fromstring(xml).find(".//{*}Pixels") if xml else None
    xy = float(meta["pixel_size"])
    z = float(meta.get("z_step_size", 1.0))
    origin = 0.0
    if pixels is not None:
        for attr in ("PhysicalSizeXUnit", "PhysicalSizeYUnit", "PhysicalSizeZUnit"):
            require(
                pixels.get(attr, "µm") in {"µm", "um", "micrometer", "micrometre"},
                f"Unsupported OME physical unit {pixels.get(attr)}",
            )
        xy = float(pixels.get("PhysicalSizeX", xy))
        require(
            np.isclose(float(pixels.get("PhysicalSizeY", xy)), xy),
            "Anisotropic XY pixels unsupported",
        )
        z = float(pixels.get("PhysicalSizeZ", z))
        positions = {
            int(p.get("TheZ", 0)): float(p.get("PositionZ"))
            for p in pixels.findall("{*}Plane")
            if p.get("PositionZ") is not None
        }
        if positions:
            require(0 in positions, "OME plane positions have no Z=0 origin")
            origin = positions[0]
            require(
                all(
                    np.isclose(value, origin + index * z)
                    for index, value in positions.items()
                ),
                "Nonuniform OME Z positions unsupported",
            )
    require(xy > 0 and z > 0, "Invalid OME spacing")
    require(
        np.isclose(xy, float(meta["pixel_size"])),
        "Stack XY scale differs from experiment metadata",
    )
    return z, origin, pixels is None or not pixels.findall("{*}Plane")


def add_stack(sdata, bundle, meta, resources):
    from spatialdata.models import Image3DModel
    from spatialdata.transformations import Affine

    path = bundle / "morphology.ome.tif"
    require(path.is_file(), f"Full morphology stack missing: {path}")
    tif = resources.enter_context(tifffile.TiffFile(path))
    series = tif.series[0]
    axes = series.axes.lower()
    require(
        set(axes) <= set("czyx") and all(d in axes for d in "zyx"),
        f"Unsupported morphology stack axes {series.axes}; expected ZYX or CZYX",
    )
    store = series.aszarr(level=0)
    resources.callback(store.close)
    data = da.from_zarr(store)
    if "c" not in axes:
        data = data[None, ...]
        axes = "c" + axes
    data = da.transpose(data, tuple(axes.index(d) for d in "czyx"))
    data = data.rechunk((1, 1, min(1024, data.shape[-2]), min(1024, data.shape[-1])))
    z, origin, assumed = ome_spacing(tif.ome_metadata, meta)
    affine = np.eye(4)
    # Global XY uses pixels, while global transcript Z is in micrometres.
    affine[2, 2], affine[2, 3] = z, origin
    sdata.images["morphology_stack"] = Image3DModel.parse(
        data,
        dims=("c", "z", "y", "x"),
        c_coords=[f"morphology_{i}" for i in range(data.shape[0])],
        transformations={
            "global": Affine(
                affine,
                input_axes=("x", "y", "z"),
                output_axes=("x", "y", "z"),
            ),
        },
    )
    sdata.attrs["stack_z_origin_um"] = origin
    sdata.attrs["stack_z_origin_assumed_zero"] = assumed
    if tif.ome_metadata:
        sdata.tables["table"].uns["morphology_stack_ome_xml"] = tif.ome_metadata


def raster_levels(element):
    if hasattr(element, "data") and hasattr(element, "dims"):
        return {"scale0": element}
    return {
        name: next(iter(node.data_vars.values()))
        for name, node in element.children.items()
    }


def transformations(element, axes):
    from spatialdata.transformations import get_transformation

    return {
        name: np.asarray(t.to_affine_matrix(input_axes=axes, output_axes=axes))
        for name, t in get_transformation(element, get_all=True).items()
    }


def raster_snapshot(element):
    levels = {}
    for name, arr in raster_levels(element).items():
        blocks = []
        for c in sorted({0, arr.sizes.get("c", 1) - 1}):
            for z in sorted({0, arr.sizes.get("z", 1) - 1}):
                for position in (0, 0.5, 1):
                    index = {d: 0 for d in arr.dims if d not in {"x", "y", "z", "c"}}
                    if "c" in arr.dims:
                        index["c"] = c
                    if "z" in arr.dims:
                        index["z"] = z
                    for d in ("y", "x"):
                        start = int(max(0, arr.sizes[d] - 32) * position)
                        index[d] = slice(start, start + 32)
                    blocks.append((index, np.asarray(arr.isel(index).data.compute())))
        levels[name] = {
            "dims": tuple(arr.dims),
            "shape": tuple(arr.shape),
            "dtype": str(arr.dtype),
            "blocks": blocks,
            "channels": arr.coords["c"].values.tolist() if "c" in arr.coords else [],
        }
    first = next(iter(raster_levels(element).values()))
    axes = tuple(d for d in ("x", "y", "z") if d in first.dims)
    return {
        "levels": levels,
        "axes": axes,
        "transforms": transformations(element, axes),
    }


def point_samples(points):
    # Touch only edge partitions, not every transcript partition during validation.
    return [
        points.get_partition(0).head(8).reset_index(drop=True),
        points.get_partition(points.npartitions - 1).tail(8).reset_index(drop=True),
    ]


def source_label_mapping(bundle, native_ids):
    import zarr
    from zarr.storage import ZipStore

    with ZipStore(bundle / "cells.zarr.zip", mode="r") as store:
        group = zarr.open_group(store=store, mode="r")
        encoded = np.asarray(group["cell_id"][:])
        if encoded.ndim == 2 and encoded.shape[1] == 2:
            alphabet = str.maketrans("0123456789abcdef", "abcdefghijklmnop")
            ids = [
                f"{int(prefix):08x}".translate(alphabet) + f"-{int(suffix)}"
                for prefix, suffix in encoded
            ]
        else:
            ids = encoded.astype(str)
        array_equal(ids, native_ids, "Full cells.zarr/matrix cell IDs differ")
        if "polygon_sets" in group:
            order = np.asarray(group["polygon_sets/1/cell_index"][:], dtype=np.int64)
            array_equal(
                np.sort(order),
                np.arange(len(native_ids)),
                "Cell polygon mapping is not bijective",
            )
            labels = np.empty(len(native_ids), dtype=np.int64)
            labels[order] = np.arange(1, len(order) + 1)
        else:
            require("seg_mask_value" in group, "Unsupported cell label mapping")
            labels = np.asarray(group["seg_mask_value"][:])
    return labels


def build_object(bundle, sample_id, metadata, workers):
    dependencies()
    from spatialdata_io import xenium

    bundle = Path(bundle).resolve()
    resources = ExitStack()
    try:
        before = source_inventory(bundle)
        meta = json.loads((bundle / "experiment.xenium").read_text())
        mapping = bundle / "cell_id_map.csv.gz"
        if mapping.is_file():
            with gzip.open(
                bundle / "cell_feature_matrix/barcodes.tsv.gz",
                "rt",
            ) as stream:
                native_ids = [line.rstrip("\r\n") for line in stream]
            _, _, summary = read_cell_id_map(mapping, native_ids)
            say(
                f"MAP {sample_id}: {summary['n_active_cells']:,} output cells; {summary['n_removed_imported_cells']:,} removed input cells; {summary['n_created_cells']:,} created cells",
            )
            del native_ids
        say(
            f"READ {sample_id}: staging H5 locally; importing ALL features, transcripts, images and cells",
        )
        local = staged_bundle(bundle, resources)
        nuclei_file = bundle / "nucleus_boundaries.parquet"
        nuclei = (
            nuclei_file.is_file() and pq.ParquetFile(nuclei_file).metadata.num_rows > 0
        )
        with dask.config.set(scheduler="threads", num_workers=workers):
            sdata = xenium(
                local,
                gex_only=False,
                cells_table=True,
                cells_labels=True,
                cells_boundaries=True,
                nucleus_labels=nuclei,
                nucleus_boundaries=nuclei,
                cells_as_circles=False,
                transcripts=True,
                morphology_focus=True,
                morphology_mip=True,
                aligned_images=True,
            )
            table = sdata.tables["table"]
            validate_matrix_against_h5(table, local / "cell_feature_matrix.h5")
            _, aligned = enrich_table(table, bundle, sample_id, metadata)
            sdata.attrs["exporter"] = {
                "version": VERSION,
                "sample_id": sample_id,
                "source_bundle": str(bundle),
                "created_utc": datetime.now(timezone.utc).isoformat(),
                "packages": versions(),
                "filtering": "none; counts include gene and technical features",
                "nuclei_available": nuclei,
                "sample_metadata": metadata,
            }
            add_stack(sdata, bundle, meta, resources)
            features = pd.read_csv(
                bundle / "cell_feature_matrix/features.tsv.gz",
                sep="\t",
                header=None,
            )
            ids = table.obs.cell_id.astype(str).to_numpy()
            label_mapping = source_label_mapping(bundle, ids)
            array_equal(
                table.obs.cell_labels,
                label_mapping,
                "Imported table has incorrect source label mapping",
            )
            context = {
                "resources": resources,
                "bundle": bundle,
                "inventory": before,
                "workers": workers,
                "sample_id": sample_id,
                "cells": ids.copy(),
                "obs_names": table.obs_names.copy(),
                "features": features,
                "matrix_hash": matrix_digest(table.X),
                "obs_digests": column_digests(table.obs),
                "label_mapping": label_mapping,
                "spatial": aligned[["x_centroid", "y_centroid"]].to_numpy(dtype=float),
                "cell_metadata": aligned.copy(),
                "metadata": meta,
                "point_count": pq.ParquetFile(
                    bundle / "transcripts.parquet",
                ).metadata.num_rows,
                "point_samples": point_samples(sdata.points["transcripts"]),
                "rasters": {
                    kind: {
                        key: raster_snapshot(el)
                        for key, el in getattr(sdata, kind).items()
                    }
                    for kind in ("images", "labels")
                },
                "shapes": {
                    key: (
                        el.index.copy(),
                        geometry_digest(el),
                        transformations(el, ("x", "y")),
                    )
                    for key, el in sdata.shapes.items()
                },
                "point_transforms": transformations(
                    sdata.points["transcripts"],
                    ("x", "y", "z"),
                ),
            }
        require(
            before == source_inventory(bundle),
            "Source files changed during import",
        )
        return sdata, context
    except BaseException:
        resources.close()
        raise


def check_transforms(element, expected, axes):
    actual = transformations(element, axes)
    require(set(actual) == set(expected), "Coordinate-system names changed")
    for key in actual:
        require(
            np.allclose(actual[key], expected[key]),
            f"Coordinate transform changed: {key}",
        )


def validate_object(sdata, context, *, phase):
    dependencies()
    from spatialdata.models import get_model, get_table_keys

    table = sdata.tables["table"]
    for kind in ("images", "labels", "shapes", "points", "tables"):
        for element in getattr(sdata, kind).values():
            get_model(element, validate=True)
    sdata.validate_table_in_spatialdata(table)
    array_equal(
        table.obs.cell_id.astype(str),
        context["cells"],
        "Cell ID/order mismatch",
    )
    array_equal(
        table.obs_names.astype(str),
        context["obs_names"].astype(str),
        "Global cell ID mismatch",
    )
    require(table.obs_names.is_unique, "Global cell IDs are not unique")
    require(
        column_digests(table.obs) == context["obs_digests"],
        "Cell metadata changed",
    )
    array_equal(
        table.var.gene_ids.astype(str),
        context["features"].iloc[:, 0].astype(str),
        "Feature ID/order mismatch",
    )
    array_equal(
        table.var.feature_types.astype(str),
        context["features"].iloc[:, 2].astype(str),
        "Feature types changed",
    )
    require(
        table.n_obs == context["metadata"]["num_cells"],
        "Cell count differs from experiment metadata",
    )
    data = table.X.data
    for start in range(0, len(data), 1_000_000):
        block = data[start : start + 1_000_000]
        require(
            np.isfinite(block).all()
            and (block >= 0).all()
            and (block == np.floor(block)).all(),
            "Invalid RNA counts",
        )
    require(
        matrix_digest(table.X) == context["matrix_hash"],
        "Sparse count matrix content changed",
    )
    array_equal(
        table.obsm["spatial"],
        context["spatial"],
        "Spatial coordinates changed",
    )
    features = table.var.feature_types.astype(str)
    for kind, column in {
        "Gene Expression": "transcript_counts",
        "Negative Control Probe": "control_probe_counts",
        "Negative Control Codeword": "control_codeword_counts",
        "Genomic Control": "genomic_control_counts",
        "Unassigned Codeword": "unassigned_codeword_counts",
        "Deprecated Codeword": "deprecated_codeword_counts",
    }.items():
        if column in context["cell_metadata"]:
            total = np.asarray(
                table.X[:, (features == kind).to_numpy()].sum(axis=1),
            ).ravel()
            array_equal(
                total,
                context["cell_metadata"][column],
                f"Per-cell {kind} counts differ from cells.parquet",
            )
    if "total_counts" in context["cell_metadata"]:
        array_equal(
            np.asarray(table.X.sum(axis=1)).ravel(),
            context["cell_metadata"].total_counts,
            "Total cell counts differ",
        )
    regions, region_key, instance_key = get_table_keys(table)
    require(
        "cell_labels" in regions and instance_key == "cell_labels",
        "Primary table is not linked to cell labels",
    )
    require(
        table.obs[instance_key].is_unique and table.obs[instance_key].gt(0).all(),
        "Invalid cell label mapping",
    )
    array_equal(
        table.obs[instance_key],
        context["label_mapping"],
        "Cell-to-raster label IDs changed",
    )
    require(
        table.obs[region_key].astype(str).eq("cell_labels").all(),
        "Unexpected cell label target",
    )
    require(
        set(sdata.shapes["cell_boundaries"].index.astype(str)) == set(context["cells"]),
        "Boundary/cell IDs differ",
    )
    for kind in ("images", "labels"):
        actual = getattr(sdata, kind)
        require(set(actual) == set(context["rasters"][kind]), f"Missing/extra {kind}")
        for key, expected in context["rasters"][kind].items():
            levels = raster_levels(actual[key])
            require(
                set(levels) == set(expected["levels"]),
                f"Pyramid levels changed: {key}",
            )
            check_transforms(actual[key], expected["transforms"], expected["axes"])
            for name, spec in expected["levels"].items():
                arr = levels[name]
                require(
                    tuple(arr.dims) == spec["dims"]
                    and tuple(arr.shape) == spec["shape"]
                    and str(arr.dtype) == spec["dtype"],
                    f"Raster schema changed: {key}/{name}",
                )
                channels = arr.coords["c"].values.tolist() if "c" in arr.coords else []
                require(channels == spec["channels"], f"Image channels changed: {key}")
                for index, block in spec["blocks"]:
                    array_equal(
                        arr.isel(index).data.compute(),
                        block,
                        f"Sampled pixels changed: {key}/{name}",
                    )
    require(set(sdata.shapes) == set(context["shapes"]), "Shape layers changed")
    for key, (index, digest, transforms) in context["shapes"].items():
        frame = sdata.shapes[key]
        array_equal(frame.index, index, f"Shape instances changed: {key}")
        require(geometry_digest(frame) == digest, f"Shape geometry changed: {key}")
        check_transforms(frame, transforms, ("x", "y"))
    require(set(sdata.points) == {"transcripts"}, "Transcript points missing/extra")
    check_transforms(
        sdata.points["transcripts"],
        context["point_transforms"],
        ("x", "y", "z"),
    )
    for actual, expected in zip(
        point_samples(sdata.points["transcripts"]),
        context["point_samples"],
    ):
        pd.testing.assert_frame_equal(
            actual.astype(object),
            expected.astype(object),
            check_dtype=False,
            check_categorical=False,
        )
    say(
        f"PASS [{phase}] {context['sample_id']}: {table.n_obs:,} cells; {table.n_vars:,} features; ALL sparse counts, IDs, cell QC totals, shapes and coordinate transforms checked",
    )
    say(
        f"PASS [{phase}] image/label dimensions, dtypes, channels and pyramids checked; deterministic PIXEL BLOCKS and TRANSCRIPT ROWS sampled (not full-content checksums)",
    )
    return {
        "cells": table.n_obs,
        "features": table.n_vars,
        "matrix_sha256": context["matrix_hash"],
        "transcript_rows": context["point_count"],
    }


def exported_point_count(destination):
    files = sorted(
        p
        for p in (destination / "points" / "transcripts").rglob("*.parquet")
        if p.is_file()
    )
    require(bool(files), "No saved transcript Parquet partitions")
    return sum(pq.ParquetFile(path).metadata.num_rows for path in files)


def export_bundle(bundle, destination, *, sample_id=None, workers=2, metadata=None):
    dependencies()
    bundle, destination = (
        Path(bundle).expanduser().resolve(),
        Path(destination).expanduser().absolute(),
    )
    require(
        not destination.exists(),
        f"Destination already exists; refusing to overwrite: {destination}",
    )
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(
        f".{destination.stem}.partial-{uuid.uuid4().hex}.zarr",
    )
    sdata, context = build_object(
        bundle,
        sample_id or sample_name(bundle),
        metadata or {},
        workers,
    )
    try:
        with dask.config.set(scheduler="threads", num_workers=workers):
            validate_object(sdata, context, phase="before-write")
            say(
                f"WRITE {temporary}: full images/stack and all {context['point_count']:,} transcript records; this can be large",
            )
            sdata.write(temporary)
            del sdata  # Reopen one count matrix, without retaining a second large copy.
            saved = sd.read_zarr(temporary)
            result = validate_object(saved, context, phase="read-back")
            require(
                exported_point_count(temporary) == context["point_count"],
                "Saved transcript row count differs from source Parquet footer",
            )
            say(
                f"PASS [read-back] ALL {context['point_count']:,} transcript rows accounted for by Parquet metadata",
            )
        require(
            context["inventory"] == source_inventory(bundle),
            "Source changed during export",
        )
        report = {
            "exporter_version": VERSION,
            "source": str(bundle),
            "destination": str(destination),
            "packages": versions(),
            "source_file_sizes_mtimes": context["inventory"],
            "validation": result,
            "validation_scope": "Exact counts/IDs/geometry/schema/transforms; point row-count metadata; sampled pixels/point values. Not a full pixel/transcript checksum.",
        }
        (temporary / "export_validation.json").write_text(json.dumps(report, indent=2))
        require(
            not destination.exists(),
            f"Destination appeared during export: {destination}",
        )
        temporary.rename(destination)
        say(f"SUCCESS {context['sample_id']}: {destination}")
        return report
    finally:
        context["resources"].close()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=f"%(prog)s {VERSION}")
    parser.add_argument(
        "--input",
        default=DEFAULT_INPUT,
        help="Parent of sample bundles, or one bundle",
    )
    parser.add_argument(
        "--outdir",
        required=True,
        help="Objects are written under OUTDIR/spatialdata",
    )
    parser.add_argument(
        "--sample",
        action="append",
        help="Select sample ID, e.g. DU13; repeatable",
    )
    parser.add_argument(
        "--sample-metadata",
        type=Path,
        help="CSV keyed by sample_id; additional columns become cell annotations",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=2,
        help="Threads within one sample (samples are sequential)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="List inputs and outputs without importing dependencies or writing",
    )
    parser.add_argument(
        "--validate-only",
        action="store_true",
        help="Reopen existing stores and compare against their source bundles",
    )
    args = parser.parse_args(argv)
    require(args.workers >= 1, "--workers must be positive")
    bundles = discover_bundles(args.input)
    if args.sample:
        wanted = set(args.sample)
        bundles = [b for b in bundles if sample_name(b) in wanted]
        require(
            wanted == {sample_name(b) for b in bundles},
            "One or more requested samples were not found",
        )
    require(
        len({sample_name(b) for b in bundles}) == len(bundles),
        "Duplicate sample IDs; use distinct input directories",
    )
    destination = Path(args.outdir).expanduser().absolute() / "spatialdata"
    for bundle in bundles:
        say(
            f"PLAN {sample_name(bundle)}: {bundle} -> {destination / (safe_name(sample_name(bundle)) + '.zarr')}",
        )
    if args.dry_run:
        return 0
    dependencies()
    metadata = {}
    if args.sample_metadata:
        sheet = pd.read_csv(
            args.sample_metadata,
            dtype=str,
            keep_default_na=False,
        ).set_index("sample_id", verify_integrity=True)
        require(
            {sample_name(b) for b in bundles} <= set(sheet.index),
            "Missing selected samples in metadata CSV",
        )
        metadata = sheet.to_dict("index")
    failures = 0
    for bundle in bundles:
        name = sample_name(bundle)
        target = destination / (safe_name(name) + ".zarr")
        try:
            if args.validate_only:
                require(target.is_dir(), f"Saved store unavailable: {target}")
                obj, context = build_object(
                    bundle,
                    name,
                    metadata.get(name, {}),
                    args.workers,
                )
                try:
                    del obj
                    with dask.config.set(scheduler="threads", num_workers=args.workers):
                        validate_object(
                            sd.read_zarr(target),
                            context,
                            phase="validate-only",
                        )
                        require(
                            exported_point_count(target) == context["point_count"],
                            "Saved transcript row count differs",
                        )
                finally:
                    context["resources"].close()
            else:
                export_bundle(
                    bundle,
                    target,
                    sample_id=name,
                    workers=args.workers,
                    metadata=metadata.get(name, {}),
                )
        except Exception as exc:
            failures += 1
            say(f"FAIL {name}: {type(exc).__name__}: {exc}")
            traceback.print_exc(file=sys.stdout)
    say(f"FINISHED: {len(bundles) - failures} passed; {failures} failed")
    return int(failures > 0)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, ImportError) as exc:
        say(f"ERROR: {exc}")
        raise SystemExit(2)
