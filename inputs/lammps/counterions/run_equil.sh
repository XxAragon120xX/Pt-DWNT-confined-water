#!/bin/bash
# Uso:  sbatch run_equil.sh acido      (y luego)   sbatch run_equil.sh basico
#SBATCH --job-name=eq_contra
#SBATCH --partition=batch            # Helvetios: batch (limite 2 dias)
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=36         # nodos skl de Helvetios: 36 nucleos
#SBATCH --time=1-00:00
#SBATCH --output=eq_%x_%j.out
#SBATCH --error=eq_%x_%j.err

. /etc/profile
module purge
# <- cambiar por los modulos que muestre "module avail lammps" en Helvetios
module load EESSI/2023.06
module load LAMMPS/2Aug2023_update2-foss-2023a-kokkos

SYS=$1
cd $SLURM_SUBMIT_DIR
echo "Equilibracion $SYS | Job $SLURM_JOB_ID | $(date)"
mpirun -np $SLURM_NTASKS lmp -var SYS $SYS -in equil.in -log log_equil_$SYS.log
echo "Fin: $(date)"
