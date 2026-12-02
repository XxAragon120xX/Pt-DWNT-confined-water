#!/bin/bash
#SBATCH --job-name=rep1_5ns
#SBATCH --partition=multi
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --time=2-00:00
#SBATCH --output=rep1_%j.out
#SBATCH --error=rep1_%j.err

. /etc/profile
module purge
module load gcc/12.3.0
module load openmpi/4.1.6
module load lammps/20230802

echo "Replica 1 | Job $SLURM_JOB_ID | $(date)"
srun lmp -in final_rep1.in -log log_rep1.log
echo "Fin: $(date)"
