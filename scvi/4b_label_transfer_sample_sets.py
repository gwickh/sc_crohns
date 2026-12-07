#!/usr/bin/env python3
"""Adapt the saved GCA scANVI model to one query sample set."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory


ANALYSIS_DIR = Path.home() / "project-area/data/crohns_scrnaseq/10c_14n_analysis"
QUERY_PATH = ANALYSIS_DIR / "scanpy" / "adata_umap.h5ad"
REFERENCE_MODEL = ANALYSIS_DIR / "scvi_tools_10x" / "scanvi_model_ref"
OUTPUT_ROOT = ANALYSIS_DIR / "scvi_label_transfer"


def main() -> None:
    """Train and save one query model in its own output folder."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sample_set",
        choices=("10x", "parse", "combined"),
        default="10x",
        help="Query cohort to adapt the reference to (default: 10x).",
    )
    sample_set = parser.parse_args().sample_set
    output_dir = OUTPUT_ROOT / sample_set

    if output_dir.exists():
        raise FileExistsError(f"Output already exists: {output_dir}")
    for path in (QUERY_PATH, REFERENCE_MODEL / "model.pt"):
        if not path.is_file():
            raise FileNotFoundError(f"Required input file not found: {path}")

    from utils.scANVI_sample_set_utils import run_label_transfer

    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=OUTPUT_ROOT, prefix=f".{sample_set}-") as work_dir:
        # Publish the directory only once the model and both outputs are ready.
        work_path = Path(work_dir)
        run_label_transfer(QUERY_PATH, REFERENCE_MODEL, sample_set, work_path)
        work_path.rename(output_dir)
    print(f"Saved {sample_set} label transfer to {output_dir}", flush=True)


if __name__ == "__main__":
    main()
