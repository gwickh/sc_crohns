#!/bin/bash

# SLURM directives
#SBATCH --job-name=xenium_copy
#SBATCH --output=1_clustering_%j.SLURM.stdout
#SBATCH --error=1_clustering_%j.SLURM.stderr
#SBATCH --cpus-per-task=8
#SBATCH --mem=128GB
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=yep25yan@nbi.ac.uk
#SBATCH --partition=ei-compute

source ~/.bashrc
conda activate python_scripts

cd ~/project-area/data/data_transfers/
rsync -am --include="*/" --include="*.ome.tif" --exclude="*" transfer_sanger_spatial_261015/ omero_files/
