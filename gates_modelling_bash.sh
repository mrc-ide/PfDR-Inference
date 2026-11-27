#!/bin/bash
#SBATCH --job-name=pipeline
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --array=1-10%4
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=3988
#SBATCH --output=/mnt/gpu-storage/homes/madeoye/gates_modelling/pipeline_%A_%a.out.stdout
#SBATCH --error=/mnt/gpu-storage/homes/madeoye/gates_modelling/pipeline_%A_%a.out.stderr

export PATH=/modules/software/R/4.4.2-gfbf-2024a/bin:$PATH

Rscript /mnt/gpu-storage/homes/madeoye/gates_modelling/StarealFits_pipeline.R