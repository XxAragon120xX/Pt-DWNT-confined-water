#!/bin/bash
#SBATCH --job-name=Drude_PtFijo
#SBATCH --partition=multi
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --gres=gpu:1
#SBATCH --time=48:00:00

cd $SLURM_SUBMIT_DIR
# Primera vez:      sbatch run_PtFijo.sh
# Para continuar:   sbatch run_PtFijo.sh restart_PtFijo.500000.bin   (el ultimo .bin que exista)
if [ -z "$1" ]; then
    ./lmp -in prod_PtFijo.in -log log.PtFijo
else
    ./lmp -in restart_PtFijo.in -var rst $1 -log log.PtFijo_cont
fi
