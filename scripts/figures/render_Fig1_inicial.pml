# ============================================================
# Pt-DWNT + electrolito: Figura 1 en PyMOL
# Uso:  pymol -cq render_Fig1.pml
# Entrada: PtDWNT_V00_5ns.pdb (configuracion inicial equilibrada, 0 V)
# Salida: fig1a_inicial_corte_lateral.png, fig1b_inicial_seccion.png
# ============================================================
reinitialize
load PtDWNT_V00_5ns.pdb, sys
bg_color white
hide everything

# ---- selecciones ----
select pt,   resn PT
select wat,  resn HOH
select h3o,  resn H3O
select ohx,  resn OHX
select ions, h3o or ohx
unbond pt, all
deselect

# ---- radios ----
alter pt,  vdw=1.39
alter elem O, vdw=1.52
alter elem H, vdw=1.10
rebuild

# ---- colores ----
set_color c_pt,  [0.62, 0.62, 0.64]
set_color c_ow,  [0.85, 0.15, 0.12]
set_color c_hw,  [0.95, 0.95, 0.95]
set_color c_h3o, [0.12, 0.37, 0.75]
set_color c_ohx, [0.18, 0.55, 0.34]
color c_pt,  pt
color c_ow,  wat and elem O
color c_hw,  elem H
color c_h3o, h3o and elem O
color c_ohx, ohx and elem O

# ---- estilo ----
set sphere_quality, 3
set stick_radius, 0.14
set stick_ball, 0
set orthoscopic, 1
set ray_opaque_background, 1
set antialias, 2
set ray_trace_mode, 1
set ray_trace_gain, 0.06
set ray_shadows, 0
set ambient, 0.35
set direct, 0.55
set specular, 0.2
set depth_cue, 0

# Pt en esferas, agua en bolas y barras, iones en esferas grandes
show spheres, pt
show sticks, wat
show spheres, wat
set sphere_scale, 0.32, wat and elem O
set sphere_scale, 0.22, wat and elem H
show spheres, ions
set sphere_scale, 1.0, pt
set sphere_scale, 0.75, ions and elem O
set sphere_scale, 0.45, ions and elem H

# ============ (a) corte longitudinal =============
# se oculta la mitad frontal del tubo (x < 0) y el agua de esa mitad
# para ver el interior del canal. Los iones se muestran todos.
hide spheres, pt and x < 0
hide sticks,  wat and x < -2
hide spheres, wat and x < -2
hide everything, byres ((wat or ions) and (elem O) and (z > 67.6 or z < -0.4))
set_view (0,0,-1, 0,1,0, 1,0,0, 0,0,-260, 0,0,34.8, 200,320,0)
zoom sys, -2
ray 3000, 1700
png fig1a_inicial_corte_lateral.png, dpi=600

# ============ (b) seccion transversal (rebanada de 12 A) =============
hide everything
show spheres, pt and z > 45 and z < 57
show sticks,  wat and z > 45 and z < 57
show spheres, wat and z > 45 and z < 57
show spheres, ions and z > 45 and z < 57
set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-260, 0,0,51, 200,320,0)
zoom pt and z > 45 and z < 57, 3
ray 2000, 2000
png fig1b_inicial_seccion.png, dpi=600
