#!/bin/bash
# Reduce todas las trayectorias que faltan para recalcular las Tablas 1-4 con D_z.
# Uso (en el login de Serafin):   cd ~ && nohup bash reducir_todo.sh > reducir_todo.log 2>&1 &
# Seguir el avance:               tail -f ~/reducir_todo.log
# Resultado: carpeta ~/reducidas con archivos *_O.lammpstrj.gz
set -u
OUT=$HOME/reducidas; mkdir -p "$OUT"
R="nice -n 19 python $HOME/electrode/reducir_traj.py"

red () {   # red <trayectoria> <nombre_salida> <tipos...>
    local src=$1 name=$2; shift 2
    if [ -f "$OUT/$name.lammpstrj.gz" ]; then echo "ya existe $name"; return; fi
    if [ -f "$src" ]; then $R "$src" "$OUT/$name.lammpstrj.gz" --types "$@" --every 2
    else echo "NO ENCONTRADO: $src"; fi
}

# ---------- Tabla 1: TIP4P/2005, replicas a 0 V (O agua=1, O H3O+=4, O OH-=6) ----------
cd $HOME/replicas
red rep1/traj_rep1.lammpstrj        T1_rep1  1 4 6
red rep2/traj_final_rep2.lammpstrj  T1_rep2  1 4 6
red rep3/traj_rep3.lammpstrj        T1_rep3  1 4 6
for i in 5 6 7 8 9 10 11 12 13 14 15 16; do
    red extra/rep$i/traj_extra_rep$i.lammpstrj T1_extra$i 1 4 6
done

# ---------- Tabla 4: carga superficial (V00 ya esta hecho) ----------
cd $HOME/electrode
red traj_Vm05.lammpstrj                                   T4_Vm05_rep1 1 4 6
red traj_Vm05_cont.lammpstrj                              T4_Vm05_rep1cont 1 4 6
red replicas_volt/Vm05/rep2/traj_Vm05_rep2.lammpstrj      T4_Vm05_rep2 1 4 6
red replicas_volt/Vm05/rep3/traj_Vm05_rep3.lammpstrj      T4_Vm05_rep3 1 4 6
red traj_Vp05_clean.lammpstrj                             T4_Vp05_rep1 1 4 6
red replicas_volt/Vp05/rep2/traj_Vp05_rep2_clean.lammpstrj T4_Vp05_rep2 1 4 6
red replicas_volt/Vp05/rep3/traj_Vp05_rep3_clean.lammpstrj T4_Vp05_rep3 1 4 6
red replicas_volt/Vp05/rep4/traj_Vp05_rep4_clean.lammpstrj T4_Vp05_rep4 1 4 6
red traj_Vp10.lammpstrj                                   T4_Vp10_rep1 1 4 6
red replicas_volt/Vp10/rep2/traj_Vp10_rep2.lammpstrj      T4_Vp10_rep2 1 4 6
red replicas_volt/Vp10/rep3/traj_Vp10_rep3.lammpstrj      T4_Vp10_rep3 1 4 6

# ---------- Tablas 2-3: ReaxFF (Pt=1, O=2, H=3); se guardan O y H para poder identificar especies ----------
cd $HOME/replicas
for i in 1 2 3 4; do red rep$i/traj_reaxff_15l.lammpstrj RX_mixto_rep$i 2 3; done
for s in neutro acido basico; do
    red pH_$s/traj_reaxff_15l.lammpstrj RX_${s}_rep1 2 3
    for i in 2 3 4; do red pH_${s}_rep$i/traj_reaxff_15l.lammpstrj RX_${s}_rep$i 2 3; done
done
red pH_basico/traj_cont_basico.lammpstrj RX_basico_rep1cont 2 3
for i in 2 3 4; do red pH_basico_rep$i/traj_cont_basico.lammpstrj RX_basico_rep${i}cont 2 3; done

echo; echo "=== LISTO ==="; ls -lh "$OUT"; du -sh "$OUT"
