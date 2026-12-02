# ============================================================
# Campo de fuerza comun: Pt-DWNT + TIP4P/2005 + H3O+/OH- + Na+/Cl-
# Tipos: 1 O_agua 2 H_agua 3 Pt 4 O_H3O+ 5 H_H3O+ 6 O_OH- 7 H_OH- 8 Na+ 9 Cl-
# Pares 1-7: identicos a las corridas TIP4P/2005 del paper.
# Na+/Cl-: Joung & Cheatham 2008 (parametros para TIP4P-Ew, carga completa +-1)
#   Na+: Rmin/2 = 1.226 A, eps = 0.1684375 kcal/mol  -> sigma = 2.18448 A
#   Cl-: Rmin/2 = 2.760 A, eps = 0.0116615 kcal/mol  -> sigma = 4.91776 A
# Pt-ion: Lorentz-Berthelot con los parametros efectivos del Pt implicitos en Pt-O
#   (eps_Pt = 0.33855 kcal/mol, sigma_Pt = 2.5411 A, que reproducen Pt-O = 0.2504 / 2.85)
# ============================================================
pair_style      hybrid/overlay lj/cut/tip4p/long 1 2 1 1 0.1546 12.0 eam/alloy
pair_coeff      * * eam/alloy Pt_Zhou04.eam.alloy NULL NULL Pt NULL NULL NULL NULL NULL NULL
pair_coeff  1  1 lj/cut/tip4p/long 0.185200 3.15890
pair_coeff  1  2 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  1  3 lj/cut/tip4p/long 0.250400 2.85000
pair_coeff  1  4 lj/cut/tip4p/long 0.185200 3.15890
pair_coeff  1  5 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  1  6 lj/cut/tip4p/long 0.197300 3.15615
pair_coeff  1  7 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  1  8 lj/cut/tip4p/long 0.176620 2.67169  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
pair_coeff  1  9 lj/cut/tip4p/long 0.046473 4.03833  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
pair_coeff  2  2 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  2  3 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  2  4 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  2  5 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  2  6 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  2  7 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  2  8 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  2  9 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  3  4 lj/cut/tip4p/long 0.250400 2.85000
pair_coeff  3  5 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  3  6 lj/cut/tip4p/long 0.250400 2.85000
pair_coeff  3  7 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  3  8 lj/cut/tip4p/long 0.238799 2.36279  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
pair_coeff  3  9 lj/cut/tip4p/long 0.062833 3.72943  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
pair_coeff  4  4 lj/cut/tip4p/long 0.185200 3.15890
pair_coeff  4  5 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  4  6 lj/cut/tip4p/long 0.197300 3.15615
pair_coeff  4  7 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  4  8 lj/cut/tip4p/long 0.176620 2.67169  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
pair_coeff  4  9 lj/cut/tip4p/long 0.046473 4.03833  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
pair_coeff  5  5 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  5  6 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  5  7 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  5  8 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  5  9 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  6  6 lj/cut/tip4p/long 0.210000 3.15340
pair_coeff  6  7 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  6  8 lj/cut/tip4p/long 0.188074 2.66894  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
pair_coeff  6  9 lj/cut/tip4p/long 0.049487 4.03558  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
pair_coeff  7  7 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  7  8 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  7  9 lj/cut/tip4p/long 0.000000 1.00000
pair_coeff  8  8 lj/cut/tip4p/long 0.168437 2.18448  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
pair_coeff  8  9 lj/cut/tip4p/long 0.044320 3.55112  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
pair_coeff  9  9 lj/cut/tip4p/long 0.011661 4.91776  # nuevo (ion Joung-Cheatham, mezcla Lorentz-Berthelot)
kspace_style    pppm/tip4p 1.0e-5

bond_style      harmonic
angle_style     harmonic
bond_coeff      1 0.0 0.9572
bond_coeff      2 0.0 0.9800
angle_coeff     1 0.0 104.52
angle_coeff     2 0.0 113.00
fix             SHAKE all shake 1.0e-4 20 0 b 1 2 a 1 2

group           Pt      type 3
group           water   type 1 2
group           h3o_O   type 4
group           oh_O    type 6
group           na      type 8
group           cl      type 9
group           mobile  type 1 2 4 5 6 7 8 9
group           salida  type 1 4 6 8 9
fix             freeze_Pt Pt setforce 0.0 0.0 0.0
# temperatura solo de los atomos moviles (la "temp" de thermo incluye el Pt congelado y sale ~195 K)
compute         Tmob mobile temp
