# ---------- campo de fuerza y grupos (comun a prod y restart) ----------
pair_style      hybrid/overlay lj/cut/coul/long 12.0 eam/alloy
kspace_style    pppm 1.0e-4
pair_coeff      * * eam/alloy Pt_Zhou04.eam.alloy NULL NULL Pt NULL NULL
pair_coeff      1 1 lj/cut/coul/long 0.210939 3.183950
pair_coeff      1 2 lj/cut/coul/long 0.000000 1.000000
pair_coeff      1 3 lj/cut/coul/long 0.250400 2.850000
pair_coeff      1 4 lj/cut/coul/long 0.000000 1.000000
pair_coeff      1 5 lj/cut/coul/long 0.000000 1.000000
pair_coeff      2 2 lj/cut/coul/long 0.000000 1.000000
pair_coeff      2 3 lj/cut/coul/long 0.000000 1.000000
pair_coeff      2 4 lj/cut/coul/long 0.000000 1.000000
pair_coeff      2 5 lj/cut/coul/long 0.000000 1.000000
pair_coeff      3 3 lj/cut/coul/long 0.000000 1.000000
pair_coeff      3 4 lj/cut/coul/long 0.000000 1.000000
pair_coeff      3 5 lj/cut/coul/long 0.000000 1.000000
pair_coeff      4 4 lj/cut/coul/long 0.000000 1.000000
pair_coeff      4 5 lj/cut/coul/long 0.000000 1.000000
pair_coeff      5 5 lj/cut/coul/long 0.000000 1.000000

neighbor        3.0 bin
comm_modify     vel yes
neigh_modify    every 1 delay 0 check yes
# Pt congelado: no hace falta calcular Pt-Pt (EAM) -> mas rapido
neigh_modify    exclude type 3 3

group           Pt          type 3
group           water_atoms type 1 2 4
group           drude_p     type 5
group           O_atoms     type 1
group           mobile      union water_atoms drude_p

# ---------- PARED RIGIDA, igual que en las corridas TIP4P/2005 ----------
velocity        Pt set 0.0 0.0 0.0
fix             FREEZE Pt setforce 0.0 0.0 0.0
# (sin 'fix nve' sobre Pt -> el Pt no se integra y queda fijo)

compute         T_DRUDE all temp/drude
# Termostato solo sobre agua + Drudes (el Pt queda fuera)
fix             LANG mobile langevin/drude 300.0 100.0 12345 1.0 20.0 54321
fix             RIGID_W water_atoms rigid/nve/small molecule
fix             NVE_DRUDE drude_p nve

thermo          1000
thermo_style    custom step c_T_DRUDE[1] c_T_DRUDE[2] pe etotal
