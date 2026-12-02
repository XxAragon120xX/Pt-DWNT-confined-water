"""Reduce un dump de LAMMPS (texto) a ciertos tipos de atomo y 1 de cada N frames, comprimido en .gz.
Uso:  python reducir_traj.py traj_V00.lammpstrj traj_V00_O.lammpstrj.gz --types 1 4 6 --every 2
No carga el archivo en memoria: lo lee frame por frame.
"""
import argparse, gzip

ap = argparse.ArgumentParser()
ap.add_argument('src'); ap.add_argument('dst')
ap.add_argument('--types', type=int, nargs='+', required=True)
ap.add_argument('--every', type=int, default=1)
a = ap.parse_args()
keep = set(str(t) for t in a.types)

n_in = n_out = 0
with open(a.src) as f, gzip.open(a.dst, 'wt', compresslevel=6) as g:
    while True:
        line = f.readline()
        if not line:
            break
        if not line.startswith('ITEM: TIMESTEP'):
            continue
        step = f.readline()
        f.readline(); nat = int(f.readline())
        box_hdr = f.readline(); box = [f.readline() for _ in range(3)]
        atoms_hdr = f.readline()
        cols = atoms_hdr.split()[2:]; it = cols.index('type')
        lines = [f.readline() for _ in range(nat)]
        n_in += 1
        if (n_in - 1) % a.every:
            continue
        sel = [l for l in lines if l.split()[it] in keep]
        g.write('ITEM: TIMESTEP\n' + step + 'ITEM: NUMBER OF ATOMS\n%d\n' % len(sel))
        g.write(box_hdr + ''.join(box) + atoms_hdr + ''.join(sel))
        n_out += 1
print(f'{a.src}: {n_in} frames leidos, {n_out} escritos, {len(sel)} atomos por frame -> {a.dst}')
