#!/bin/bash
#SBATCH --job-name=NTBPt_relax
#SBATCH --partition=multi
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=NTBPt.log
#SBATCH --error=NTBPt.err

module load quantum-espresso/7.2

mkdir -p tmp
srun pw.x -in relax_DWNT_small.in > relax_DWNT_small.out
