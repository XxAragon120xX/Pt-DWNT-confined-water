#!/bin/bash
# Uso:  sbatch run_prod.sh acido 1   ...   sbatch run_prod.sh basico 3
#SBATCH --job-name=prod_contra
#SBATCH --partition=batch            # Helvetios: batch (limite 2 dias)
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=36
#SBATCH --time=2-00:00
#SBATCH --output=prod_%j.out
#SBATCH --error=prod_%j.err

. /etc/profile
module purge
module load EESSI/2023.06
module load LAMMPS/2Aug2023_update2-foss-2023a-kokkos

SYS=$1; REP=$2
cd $SLURM_SUBMIT_DIR
echo "Produccion $SYS replica $REP | Job $SLURM_JOB_ID | $(date)"
mpirun -np $SLURM_NTASKS lmp -var SYS $SYS -var REP $REP -in prod.in -log log_prod_${SYS}_r${REP}.log
echo "Fin: $(date)"
