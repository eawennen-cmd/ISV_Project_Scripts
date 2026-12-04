#!/bin/bash
#SBATCH --job-name=mkblast
#SBATCH --partition=amilan
#SBATCH --ntasks=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=mkblast_%j.log
eval "$(conda shell.bash hook)"
conda env create -p /scratch/alpine/c837142097@colostate.edu/conda_envs/blastx \
  -f ../envs/blastx.history.yml --solver=libmamba
