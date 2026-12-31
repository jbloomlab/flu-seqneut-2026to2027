#!/bin/bash
#
#SBATCH -c 1

snakemake --profile profiles/slurm
