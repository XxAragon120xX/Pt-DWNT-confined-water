#!/bin/bash
#SBATCH --job-name=reaxff_15l
#SBATCH --partition=multi
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --output=reaxff_15l_%j.out
#SBATCH --error=reaxff_15l_%j.err

. /etc/profile
module purge
module load gcc/12.3.0
module load openmpi/4.1.6
module load lammps/20230802

echo "ReaxFF 15 layers | Job $SLURM_JOB_ID | $(date)"
srun lmp -in in.reaxff_15layers.lammps -log log_reaxff_15l.log
echo "Fin: $(date)"

