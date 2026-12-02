#!/bin/bash
# ============================================================
# Cadena completa en UN solo trabajo de 2 dias (sin volver a la cola):
#   equilibracion -> replica 1 -> replica 2 -> replica 3 -> (4, 5, 6 si sobra tiempo)
# Uso:  sbatch run_cadena.sh acido      y      sbatch run_cadena.sh basico
# Si el trabajo se corta, volver a lanzar el MISMO comando: salta lo que ya termino
# y continua la replica a medias desde su ultimo restart.
# ============================================================
#SBATCH --job-name=cadena
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=36
#SBATCH --time=2-00:00
#SBATCH --output=cadena_%j.out
#SBATCH --error=cadena_%j.err

. /etc/profile
module purge
module load EESSI/2023.06
module load LAMMPS/2Aug2023_update2-foss-2023a-kokkos

SYS=$1
LIMITE=$((48*3600))          # segundos del trabajo
MAXREP=6                     # 3 obligatorias + hasta 3 extra si alcanza el tiempo
LMP="mpirun -np $SLURM_NTASKS lmp"
cd $SLURM_SUBMIT_DIR
echo "Cadena $SYS | Job $SLURM_JOB_ID | nodo $(hostname) | $(date)"

# 1) equilibracion (solo si no existe)
if [ ! -f equil_${SYS}.restart ]; then
    echo "[$(date +%F' '%T)] equilibracion"
    $LMP -var SYS $SYS -in equil.in -log log_equil_${SYS}.log
    [ -f equil_${SYS}.restart ] || { echo "ERROR: la equilibracion no termino"; exit 1; }
fi

# 2) replicas una tras otra
ULTIMA=0                     # duracion (s) de la ultima replica completa
for r in $(seq 1 $MAXREP); do
    if [ -f ${SYS}_r${r}_final.restart ]; then echo "replica $r ya terminada"; continue; fi
    RESTA=$((LIMITE - SECONDS))
    # las replicas 4-6 solo se empiezan si queda tiempo para terminarlas (+15 % de margen)
    if [ $r -gt 3 ] && [ $RESTA -lt $((ULTIMA * 115 / 100)) ]; then
        echo "[$(date +%F' '%T)] no alcanza el tiempo para la replica $r (quedan $((RESTA/3600)) h); fin"
        break
    fi
    T0=$SECONDS
    RST=$(ls -t ${SYS}_r${r}_a.restart ${SYS}_r${r}_b.restart 2>/dev/null | head -1)
    if [ -n "$RST" ]; then
        echo "[$(date +%F' '%T)] replica $r: continua desde $RST"
        $LMP -var SYS $SYS -var REP $r -var RST $RST -in cont.in -log log_cont_${SYS}_r${r}.log
    else
        echo "[$(date +%F' '%T)] replica $r: produccion 5 ns"
        $LMP -var SYS $SYS -var REP $r -in prod.in -log log_prod_${SYS}_r${r}.log
    fi
    ULTIMA=$((SECONDS - T0))
    echo "[$(date +%F' '%T)] replica $r: $((ULTIMA/3600)) h $(((ULTIMA%3600)/60)) min"
    gzip -f traj_${SYS}_r${r}.lammpstrj 2>/dev/null &      # comprimir mientras corre la siguiente
done
wait
echo "Fin: $(date)"
