#!/usr/bin/env python3
"""
build_pH_systems.py — Construye sistemas ReaxFF a distintos pH
partiendo de reaxff_dedup.lammps.

Sistemas generados:
  1. neutro_puro  : 1625 H₂O, 0 H₃O⁺, 0 OH⁻  (3250 H)
  2. acido        : 1609 H₂O, 16 H₃O⁺, 0 OH⁻  (3274 H)
  3. basico       : 1609 H₂O, 0 H₃O⁺, 16 OH⁻  (3234 H)

Estrategia:
  - Identificar moléculas (O + sus H enlazados a < 1.2 Å)
  - OH⁻ existentes (1 H) → convertir a H₂O agregando H
  - Para ácido: seleccionar 16 H₂O alejadas entre sí → agregar H
  - Para básico: seleccionar 16 H₂O alejadas entre sí → quitar 1 H
  - Nuevo H se coloca a 0.96 Å del O en dirección perpendicular a los H existentes

Uso:
  python3 build_pH_systems.py reaxff_dedup.lammps
  → genera: reaxff_neutro_puro.lammps, reaxff_acido.lammps, reaxff_basico.lammps
"""

import sys
import math
import numpy as np
from collections import defaultdict

# ── Parámetros ────────────────────────────────────────────────────────────────
INPUT       = "reaxff_dedup.lammps" if len(sys.argv) < 2 else sys.argv[1]
OH_BOND     = 0.96    # Å — longitud O-H para H nuevo
H_CUTOFF    = 1.2     # Å — cutoff para asignar H a O
N_IONS      = 16      # número de iones en sistemas ácido/básico
MIN_ION_SEP = 8.0     # Å — separación mínima entre iones seleccionados
np.random.seed(42)

# ── Leer data file ────────────────────────────────────────────────────────────
def read_lammps(fname):
    header = []
    atoms = {}
    in_atoms = False
    with open(fname) as f:
        for line in f:
            s = line.strip()
            if s.startswith("Atoms"):
                in_atoms = True
                continue
            if in_atoms:
                p = s.split()
                if len(p) >= 6:
                    try:
                        aid = int(p[0])
                        atoms[aid] = {
                            'id': aid, 'type': int(p[1]), 'q': float(p[2]),
                            'x': float(p[3]), 'y': float(p[4]), 'z': float(p[5])
                        }
                    except ValueError:
                        pass
            else:
                header.append(line.rstrip('\n'))
    return header, atoms

# ── Identificar moléculas ─────────────────────────────────────────────────────
def find_molecules(atoms):
    """Retorna lista de moléculas: cada una es dict con o_id y lista h_ids."""
    oxygens   = {i:a for i,a in atoms.items() if a['type']==2}
    hydrogens = {i:a for i,a in atoms.items() if a['type']==3}

    mols = []
    used_h = set()
    for o_id, o in oxygens.items():
        h_ids = []
        for h_id, h in hydrogens.items():
            if h_id in used_h:
                continue
            d = math.sqrt((o['x']-h['x'])**2+(o['y']-h['y'])**2+(o['z']-h['z'])**2)
            if d < H_CUTOFF:
                h_ids.append(h_id)
                used_h.add(h_id)
        mols.append({'o_id': o_id, 'h_ids': h_ids, 'n_h': len(h_ids)})
    return mols

# ── Seleccionar moléculas dispersas ──────────────────────────────────────────
def select_dispersed(candidates, atoms, n, min_sep):
    """Selecciona n moléculas de 'candidates' separadas al menos min_sep Å."""
    selected = []
    positions = []
    # Barajar para selección aleatoria reproducible
    cands = list(candidates)
    np.random.shuffle(cands)
    for mol in cands:
        o = atoms[mol['o_id']]
        pos = np.array([o['x'], o['y'], o['z']])
        ok = True
        for p in positions:
            if np.linalg.norm(pos - p) < min_sep:
                ok = False
                break
        if ok:
            selected.append(mol)
            positions.append(pos)
        if len(selected) == n:
            break
    return selected

# ── Generar posición para H nuevo ────────────────────────────────────────────
def new_h_position(o, existing_h_atoms, bond_len=OH_BOND):
    """Coloca nuevo H a bond_len Å del O, en dirección opuesta al promedio de H existentes."""
    o_pos = np.array([o['x'], o['y'], o['z']])
    if existing_h_atoms:
        h_dirs = []
        for h in existing_h_atoms:
            h_pos = np.array([h['x'], h['y'], h['z']])
            v = h_pos - o_pos
            norm = np.linalg.norm(v)
            if norm > 0:
                h_dirs.append(v / norm)
        mean_dir = np.mean(h_dirs, axis=0)
        norm = np.linalg.norm(mean_dir)
        if norm > 0.01:
            new_dir = -mean_dir / norm
        else:
            new_dir = np.array([0, 0, 1])
    else:
        new_dir = np.array([0, 0, 1])
    new_pos = o_pos + bond_len * new_dir
    return new_pos

# ── Escribir data file ────────────────────────────────────────────────────────
def write_lammps(fname, header, atoms, label):
    atom_list = sorted(atoms.values(), key=lambda a: a['id'])
    n = len(atom_list)
    # Renumerar
    for new_id, a in enumerate(atom_list, 1):
        a['id'] = new_id

    with open(fname, 'w') as f:
        # Header — actualizar número de átomos
        for line in header:
            s = line.strip().split()
            if len(s) == 2 and s[1] == 'atoms' and s[0].isdigit():
                f.write(f" {n} atoms\n")
            else:
                f.write(line + '\n')
        f.write('\nAtoms # charge\n\n')
        for a in atom_list:
            f.write(f"  {a['id']}  {a['type']}  {a['q']:.6f}  "
                    f"{a['x']:.6f}  {a['y']:.6f}  {a['z']:.6f}\n")

    # Estadísticas
    from collections import Counter
    types = Counter(a['type'] for a in atom_list)
    o_count = types[2]
    h_count = types[3]
    pt_count = types[1]
    print(f"\n  [{label}] → {fname}")
    print(f"    Pt={pt_count}, O={o_count}, H={h_count}, total={n}")
    print(f"    H/O ratio = {h_count/o_count:.4f}  (H₂O=2.000, H₃O⁺=3.000, OH⁻=1.000)")

# ── Main ──────────────────────────────────────────────────────────────────────
print(f"\n{'='*60}")
print(f"  build_pH_systems.py  |  {INPUT}")
print(f"{'='*60}")

print("\n[1] Leyendo data file...")
header, atoms = read_lammps(INPUT)
print(f"    {len(atoms)} átomos leídos")

print("\n[2] Identificando moléculas...")
mols = find_molecules(atoms)
h2o  = [m for m in mols if m['n_h'] == 2]
ohm  = [m for m in mols if m['n_h'] == 1]
h3o  = [m for m in mols if m['n_h'] == 3]
print(f"    H₂O (2H): {len(h2o)}")
print(f"    OH⁻ (1H): {len(ohm)}")
print(f"    H₃O⁺(3H): {len(h3o)}")
print(f"    O sin H : {sum(1 for m in mols if m['n_h']==0)}")

# ── Sistema 1: Neutro puro ────────────────────────────────────────────────────
print("\n[3] Construyendo sistema NEUTRO PURO...")
import copy
atoms_neutro = copy.deepcopy(atoms)
max_id = max(atoms_neutro.keys())

# Convertir OH⁻ en H₂O (agregar 1 H a cada OH⁻)
for mol in ohm:
    o = atoms_neutro[mol['o_id']]
    existing_hs = [atoms_neutro[hid] for hid in mol['h_ids']]
    pos = new_h_position(o, existing_hs)
    max_id += 1
    atoms_neutro[max_id] = {
        'id': max_id, 'type': 3, 'q': 0.0,
        'x': float(pos[0]), 'y': float(pos[1]), 'z': float(pos[2])
    }
print(f"    Convertidos {len(ohm)} OH⁻ → H₂O")
write_lammps("reaxff_neutro_puro.lammps", header, atoms_neutro, "NEUTRO PURO")

# ── Sistema 2: Ácido (16 H₃O⁺) ──────────────────────────────────────────────
print("\n[4] Construyendo sistema ÁCIDO (16 H₃O⁺)...")
atoms_acido = copy.deepcopy(atoms_neutro)  # partir del neutro puro
mols_neutro = find_molecules(atoms_acido)
h2o_neutro  = [m for m in mols_neutro if m['n_h'] == 2]

# Seleccionar 16 H₂O dispersas
selected_acid = select_dispersed(h2o_neutro, atoms_acido, N_IONS, MIN_ION_SEP)
if len(selected_acid) < N_IONS:
    print(f"    ⚠ Solo se encontraron {len(selected_acid)} moléculas dispersas (pedido: {N_IONS})")

max_id = max(atoms_acido.keys())
for mol in selected_acid:
    o = atoms_acido[mol['o_id']]
    existing_hs = [atoms_acido[hid] for hid in mol['h_ids']]
    pos = new_h_position(o, existing_hs)
    max_id += 1
    atoms_acido[max_id] = {
        'id': max_id, 'type': 3, 'q': 0.0,
        'x': float(pos[0]), 'y': float(pos[1]), 'z': float(pos[2])
    }
print(f"    Convertidas {len(selected_acid)} H₂O → H₃O⁺")
write_lammps("reaxff_acido.lammps", header, atoms_acido, "ÁCIDO")

# ── Sistema 3: Básico (16 OH⁻) ───────────────────────────────────────────────
print("\n[5] Construyendo sistema BÁSICO (16 OH⁻)...")
atoms_basico = copy.deepcopy(atoms_neutro)  # partir del neutro puro
mols_neutro2 = find_molecules(atoms_basico)
h2o_neutro2  = [m for m in mols_neutro2 if m['n_h'] == 2]

# Seleccionar 16 H₂O dispersas
selected_base = select_dispersed(h2o_neutro2, atoms_basico, N_IONS, MIN_ION_SEP)
if len(selected_base) < N_IONS:
    print(f"    ⚠ Solo se encontraron {len(selected_base)} moléculas dispersas (pedido: {N_IONS})")

# Quitar 1 H de cada molécula seleccionada
for mol in selected_base:
    h_to_remove = mol['h_ids'][0]  # quitar el primer H
    del atoms_basico[h_to_remove]
print(f"    Convertidas {len(selected_base)} H₂O → OH⁻")
write_lammps("reaxff_basico.lammps", header, atoms_basico, "BÁSICO")

# ── Verificación final ────────────────────────────────────────────────────────
print(f"\n{'='*60}")
print("  RESUMEN FINAL")
print(f"{'='*60}")
print(f"  reaxff_neutro_puro.lammps  — verificar H/O = 2.000")
print(f"  reaxff_acido.lammps        — verificar H/O > 2.000")
print(f"  reaxff_basico.lammps       — verificar H/O < 2.000")
print(f"\n  Verificar con:")
print(f"  python3 build_pH_systems.py  # ya imprime H/O ratio")
print(f"{'='*60}\n")

