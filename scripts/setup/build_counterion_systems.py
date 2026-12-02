"""Build the acid (8 H3O+ + 8 Cl-) and basic (8 Na+ + 8 OH-) Pt-DWNT systems from the
equilibrated mixed-ion configuration used for all TIP4P/2005 replicas.

  acid : the 8 OH- are removed and 8 water molecules in the channel core, as far as possible from the
         H3O+ ions and from each other, are replaced by Cl- (Cl at the water oxygen, its 2 H removed).
         (Putting Cl- at the old OH- sites would start it in contact with H3O+, since most OH- were paired.)
  basic: the same with the roles swapped: the 8 H3O+ are removed and 8 core water molecules, far from the
         OH- ions and from each other, are replaced by Na+.
  both : the duplicated Pt ring at z = 0 (116 atoms) is removed

Atom types (same numbering in both systems, so the analysis scripts keep working):
 1 O water  2 H water  3 Pt  4 O H3O+  5 H H3O+  6 O OH-  7 H OH-  8 Na+  9 Cl-
Usage: python build_counterion_systems.py equilibrated.lammps
"""
import sys
from collections import Counter

SRC = sys.argv[1]
L = open(SRC).read().split('\n')


def section(name):
    i = L.index(name) + 2; out = []
    while i < len(L) and L[i].strip():
        out.append(L[i].split()); i += 1
    return out


atoms = section('Atoms # full')
bonds = section('Bonds')
angles = section('Angles')
box = [l for l in L[:15] if 'lo' in l]
masses = {1: 15.9994, 2: 1.008, 3: 195.08, 4: 15.9994, 5: 1.008, 6: 15.9994, 7: 1.008, 8: 22.98977, 9: 35.453}

# duplicated Pt ring: same (x, y, z) twice -> drop the second copy
seen, drop_pt = set(), set()
for a in atoms:
    if a[2] == '3':
        key = (a[4], a[5], a[6])
        if key in seen: drop_pt.add(a[0])
        seen.add(key)

nbr = {}
for b in bonds:
    nbr.setdefault(b[2], set()).add(b[3]); nbr.setdefault(b[3], set()).add(b[2])


import numpy as np
BOX = np.array([float(b.split()[1]) - float(b.split()[0]) for b in box])


def pick_waters(avoid_type, n=8, rmax=14.0):
    X = {a[0]: np.array([float(v) for v in a[4:7]]) for a in atoms}
    pt = np.array([X[a[0]] for a in atoms if a[2] == '3'])
    cxy = pt[:, :2].mean(0)
    h3o = [X[a[0]] for a in atoms if a[2] == avoid_type]
    cand = [a[0] for a in atoms if a[2] == '1' and np.linalg.norm(X[a[0]][:2] - cxy) < rmax]
    def dmin(x, others):
        if not others: return 1e9
        d = np.array(others) - x; d -= BOX * np.round(d / BOX)
        return np.sqrt((d ** 2).sum(1)).min()
    chosen = []
    for _ in range(n):
        best = max(cand, key=lambda c: min(dmin(X[c], h3o), dmin(X[c], [X[k] for k in chosen]) ))
        chosen.append(best); cand.remove(best)
    print('counterion sites: min distance to the other ion %.1f A, to other Cl- %.1f A' % (
        min(dmin(X[c], h3o) for c in chosen),
        min(dmin(X[c], [X[k] for k in chosen if k != c]) for c in chosen)))
    return chosen


def build(kind):
    remove = set(drop_pt); retype = {}
    gone, keep_ion, new = (('6', '7'), '4', ('9', '-1.0')) if kind == 'acido' else (('4', '5'), '6', ('8', '1.0'))
    for a in atoms:
        if a[2] in gone: remove.add(a[0])                     # remove OH- (acid) or H3O+ (basic)
    for o in pick_waters(keep_ion):
        retype[o] = new; remove |= nbr[o]                    # water -> Cl- (acid) or Na+ (basic)
    ions = set(retype)
    keep = sorted([a for a in atoms if a[0] not in remove], key=lambda a: int(a[0]))   # TIP4P needs H ids = O id + 1, + 2
    newid = {a[0]: str(k + 1) for k, a in enumerate(keep)}
    # molecule ids: renumber consecutively
    mols = {}
    for a in keep:
        mols.setdefault(a[1], str(len(mols) + 1))
    A = []
    for a in keep:
        t, q = retype.get(a[0], (a[2], a[3]))
        img = a[7:10] if len(a) >= 10 else ['0', '0', '0']
        A.append(' '.join([newid[a[0]], mols[a[1]], t, q, a[4], a[5], a[6]] + img))
    B = [b for b in bonds if b[2] not in remove | ions and b[3] not in remove | ions]
    G = [g for g in angles if not (set(g[2:5]) & (remove | ions))]
    B = [' '.join([str(k + 1), b[1], newid[b[2]], newid[b[3]]]) for k, b in enumerate(B)]
    G = [' '.join([str(k + 1), g[1], newid[g[2]], newid[g[3]], newid[g[4]]]) for k, g in enumerate(G)]
    cnt = Counter(l.split()[2] for l in A)
    qtot = sum(float(l.split()[3]) for l in A)
    out = [f'Pt-DWNT {kind}: built from {SRC} (duplicate Pt ring removed; counterions in place of the opposite ion)', '',
           f'{len(A)} atoms', '9 atom types', f'{len(B)} bonds', '2 bond types', f'{len(G)} angles', '2 angle types', '',
           *box, '', 'Masses', '', *[f'{k} {v}' for k, v in masses.items()], '',
           'Atoms # full', '', *A, '', 'Bonds', '', *B, '', 'Angles', '', *G, '']
    fn = f'PtDWNT_{kind}.lammps'
    open(fn, 'w').write('\n'.join(out))
    print(f'{fn}: {len(A)} atoms, types {dict(sorted(cnt.items(), key=lambda x: int(x[0])))}, '
          f'bonds {len(B)}, angles {len(G)}, total charge {qtot:+.4f}')


print(f'duplicate Pt atoms removed: {len(drop_pt)}')
build('acido'); build('basico')
