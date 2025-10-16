#!/bin/bash
#SBATCH --job-name=Pal-EA-v
#SBATCH --output=./EnrichmentAnalysis/Pal-EA-2A6vs1A5-output_%j.txt
#SBATCH --error=./EnrichmentAnalysis/Pal-EA-2A6vs1A5-error_%j.txt
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --account=def-kuzminel

module load r/4.4.0
module load python/3.13.2

Rscript Enrichment_Analysis.R
