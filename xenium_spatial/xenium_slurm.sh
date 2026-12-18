#!/bin/bash

# SLURM directives
#SBATCH --job-name=xenium_copy
#SBATCH --output=xenium__analysis%j.SLURM.stdout
#SBATCH --error=xenium__analysis%j.SLURM.stderr
#SBATCH --cpus-per-task=16
#SBATCH --mem=450GB
#SBATCH --time=172:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=yep25yan@nbi.ac.uk
#SBATCH --partition=ei-compute

# Usage: sbatch sc_crohns/xenium_spatial/xenium_slurm.sh sc_crohns/xenium_spatial/ project-area/data/crohns_spatial_xenium

# Arguments
SCRIPT_DIR="$1"
OUT_DIR="$2"

# Create output directory if it doesn't exist
mkdir -p "${OUT_DIR}"

source ~/.bashrc
conda activate xenium_scripts
source "$HOME/.bashrc"
set -e
conda activate xenium_scripts

scripts="$1"
run="$2"
data="$HOME/project-area/data"
xenium="$data/crohns_spatial_xenium"
ref="$data/crohns_scrnaseq/10c_14n_analysis/scvi_tools_10x_old"
workers="${SLURM_CPUS_PER_TASK:-4}"

# python "$scripts/01_preprocess_xenium.py" \
#   --input "$xenium/spatialdata" \
#   --outdir "$run" \
#   --workers "$workers"

python "$scripts/02_transfer_scanvi.py" \
  --input "$run/preprocessing/combined_preprocessed.h5ad" \
  --outdir "$run/annotation" \
  --reference-model "$ref/scanvi_model_ref" \
  --reference-data "$ref/obj_healthy_adult_pediatric_TIL.h5ad" \
  --accelerator cpu \
  --workers "$workers" \
  --mode panel-refit