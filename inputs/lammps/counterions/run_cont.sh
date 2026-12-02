#!/bin/bash
# Solo si una produccion se corto por tiempo:
#   ls -lt acido_r1_*.restart          (elegir el mas reciente)
#   sbatch run_cont.sh acido 1 acido_r1_b.restart
#SBATCH --job-name=cont_contra
#SBATCH --partition=batch            # Helvetios: batch (limite 2 dias)
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=36
#SBATCH --time=2-00:00
#SBATCH --output=cont_%j.out
#SBATCH --error=cont_%j.err

. /etc/profile
module purge
module load EESSI/2023.06
module load LAMMPS/2Aug2023_update2-foss-2023a-kokkos

SYS=$1; REP=$2; RST=$3
cd $SLURM_SUBMIT_DIR
mpirun -np $SLURM_NTASKS lmp -var SYS $SYS -var REP $REP -var RST $RST -in cont.in -log log_cont_${SYS}_r${REP}.log
