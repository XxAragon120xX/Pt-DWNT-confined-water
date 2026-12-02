#!/bin/bash
# Uso: sbatch run_bulkSWM4.sh
# Si se corta por tiempo:  sbatch run_bulkSWM4.sh restart_bulkSWM4_a.bin   (el restart mas reciente: ls -lt *.bin)
#SBATCH --job-name=SWM4_bulk
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=36
#SBATCH --time=2-00:00
#SBATCH --output=bulkSWM4_%j.out
#SBATCH --error=bulkSWM4_%j.err

. /etc/profile
module purge
module load EESSI/2023.06
module load LAMMPS/2Aug2023_update2-foss-2023a-kokkos
cd $SLURM_SUBMIT_DIR
echo "Bulk SWM4-NDP | Job $SLURM_JOB_ID | $(date)"
if [ -z "$1" ]; then
    mpirun -np $SLURM_NTASKS lmp -in bulk_SWM4.in -log log.bulkSWM4
else
    mpirun -np $SLURM_NTASKS lmp -var RST $1 -in cont_bulk_SWM4.in -log log.bulkSWM4_cont
fi
echo "Fin: $(date)"
