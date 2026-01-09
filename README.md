
# EGT1 Pipeline (Snakemake Version)

This version refactors the full EGT1 design pipeline into a **Snakemake workflow**.

## Run
conda activate egt1_pipeline
snakemake -j 8 --rerun-incomplete

## Features
- Parallel execution
- Resume from failure
- Rosetta cartesian_ddg–based ΔΔG evaluation
