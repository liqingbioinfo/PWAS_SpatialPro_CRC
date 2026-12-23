#!/bin/bash
#SBATCH --job-name=EUREAS250K_PEER1_noinv
#SBATCH --error=%x-%j.error
#SBATCH --out=%x-%j.out
#SBATCH --mem=12G
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=7-0:0:0

Rscript $1 $2
