# ============================================================
# Pt-DWNT: render de la Figura 2 en PyMOL
# Uso (en la carpeta con los .pdb):   pymol -cq render_PtDWNT.pml
# Genera: fig2a_inicial_top.png, fig2b_DFT_top.png,
#         fig2c_DFT_perspectiva.png, fig2d_DFT_desplazamiento.png
# B-factor de PtDWNT_DFT.pdb = desplazamiento radial (A); negativo = hacia adentro
# ============================================================
reinitialize
load PtDWNT_inicial.pdb, ini
load PtDWNT_DFT.pdb, dft

# ---- estilo general ----
bg_color white
hide everything
show spheres
alter all, vdw=1.39            # radio metalico del Pt
rebuild
set sphere_quality, 4
set orthoscopic, 1
set ray_opaque_background, 1
set antialias, 2
set ray_trace_mode, 1          # contorno negro fino, estilo publicacion
set ray_trace_gain, 0.08
set ray_trace_color, black
set ray_shadows, 0
set ambient, 0.35
set direct, 0.55
set reflect, 0.25
set specular, 0.25
set shininess, 30
set depth_cue, 0

# ---- colores por pared (mismos de las graficas) ----
set_color c_inner, [0.122, 0.373, 0.749]
set_color c_outer, [0.820, 0.384, 0.106]
color c_inner, chain A
color c_outer, chain B

# ============ (a) inicial, vista superior =============
# en las vistas superiores se muestran solo 3 capas para que la seccion se lea limpia
disable dft
enable ini
hide spheres
show spheres, resi 28-30
set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-190, 0,0,0, 150,230,0)
zoom ini and resi 28-30, 3
ray 2000, 2000
png fig2a_inicial_top.png, dpi=600

# ============ (b) optimizada, vista superior =============
disable ini
enable dft
set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-190, 0,0,0, 150,230,0)
zoom dft and resi 28-30, 3
ray 2000, 2000
png fig2b_DFT_top.png, dpi=600

# ============ (c) optimizada, perspectiva =============
set orthoscopic, 0
set field_of_view, 20
hide spheres
show spheres, dft and resi 1-18
set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-190, 0,0,0, 150,230,0)
turn x, -58
turn y, 12
zoom dft and resi 1-18, 18
ray 2400, 2000
png fig2c_DFT_perspectiva.png, dpi=600

# ============ (d) optimizada, color por desplazamiento radial =============
set orthoscopic, 1
set field_of_view, 20
spectrum b, blue_white_red, dft, minimum=-3.4, maximum=3.4
hide spheres
show spheres, dft and resi 28-30
set_view (1,0,0, 0,1,0, 0,0,1, 0,0,-190, 0,0,0, 150,230,0)
zoom dft and resi 28-30, 3
ray 2000, 2000
png fig2d_DFT_desplazamiento.png, dpi=600
