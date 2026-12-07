#!/bin/bash

# SLURM directives
#SBATCH --job-name=cellchat
#SBATCH --output=cellchat_%j.SLURM.stdout
#SBATCH --error=cellchat_%j.SLURM.stderr
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=yep25yan@nbi.ac.uk
#SBATCH --partition=ei-compute

# Usage: sbatch sc_crohns/cellchat/cellchat_slurm.sh sc_crohns/cellchat/ project-area/data/crohns_scrnaseq/10c_14n_analysis/cellchat_output/

source "$HOME/.bashrc"
set -e
conda activate cellchat_r46
export R_LIBS_USER="$HOME/project-area/data/crohns_scrnaseq/r-libraries/cellchat_r46"
export RETICULATE_PYTHON="$CONDA_PREFIX/bin/python"

# Arguments
SCRIPT_DIR="$1"
OUT_DIR="$2"

# Create output directory if it doesn't exist
mkdir -p "${OUT_DIR}"


scripts=(
    # "convert_h5_seurat.R"
    # "1a_cellchat_calculate_interactions.R"
    "1b_cellchat_compare.R"
    "1c_cellchat_LR_interactions.R"
)

for script in "${scripts[@]}"; do
    echo "Running ${script}"
    Rscript "${SCRIPT_DIR}/${script}" \
            1> "${OUT_DIR}/${script}.stdout" \
            2> "${OUT_DIR}/${script}.stderr"
    echo "${script} completed"
done

exit 0