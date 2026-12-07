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

scripts=(
    "1_create_analysis_object.py"
    "2_xenium_preprocessing.py"
)

for script in "${scripts[@]}"; do
    echo "Running ${script}"
    python "${SCRIPT_DIR}/${script}" --outdir "${OUT_DIR}" \
            1> "${OUT_DIR}/${script}.stdout" \
            2> "${OUT_DIR}/${script}.stderr"
    echo "${script} completed"
done

conda deactivate