"""D_z (multi-origin, water-COM removed, fit 40-1000 ps) and pairing for the counterion runs.
Usage: python contraiones_dz.py traj.lammpstrj.gz out.json"""
import sys, gzip, json
import numpy as np

def read(path):
    X = []; steps = []; ids = typ = None
    with gzip.open(path, 'rt') as f:
        while True:
            l = f.readline()
            if not l: break
            if not l.startswith('ITEM: TIMESTEP'): continue
            step = int(f.readline()); f.readline(); n = int(f.readline())
            f.readline(); box = [list(map(float, f.readline().split())) for _ in range(3)]
            f.readline()
            a = np.loadtxt([f.readline() for _ in range(n)])
            if steps and step <= steps[-1]: continue
            a = a[np.argsort(a[:, 0])]
            if ids is None: ids, typ = a[:, 0].astype(int), a[:, 1].astype(int)
            L = np.array([b[1] - b[0] for b in box])
            X.append(a[:, 3:6] + a[:, 6:9] * L); steps.append(step)
    return np.array(X), typ, L, np.array(steps)

def msd_fft(x):  # x[T, N] -> MSD(t) averaged over particles, all origins
    T = x.shape[0]; n = 2 * T
    F = np.fft.rfft(x, n=n, axis=0); S = np.fft.irfft(F * F.conj(), n=n, axis=0)[:T].real
    S /= (T - np.arange(T))[:, None]
    D = np.square(x); Q = 2 * D.sum(0); out = np.zeros_like(S)
    for m in range(T):
        Q = Q - (D[m - 1] if m else 0) - (D[T - m] if m else 0)
        out[m] = Q / (T - m)
    return (out - 2 * S)

if len(sys.argv) > 3:   # original + continuation: cut the original at the restart step, then append
    X1, typ, L, s1 = read(sys.argv[1]); X2, typ2, _, s2 = read(sys.argv[2])
    assert (typ == typ2).all()
    k = s1 < s2[0]
    X = np.concatenate([X1[k], X2]); steps = np.concatenate([s1[k], s2])
    assert (np.diff(steps) == steps[1] - steps[0]).all(), 'gap in steps'
    jump = np.abs(X2[0] - X1[np.where(s1 == s2[0])[0][0]]).max() if (s1 == s2[0]).any() else -1
    print('joined: original frames kept', int(k.sum()), 'cont frames', len(s2), 'max |dx| at the join (A):', round(float(jump), 4))
    sys.argv[2] = sys.argv[3]
else:
    X, typ, L, steps = read(sys.argv[1])
dt = (steps[1] - steps[0]) * 2.0 / 1000.0
T = len(X); t = np.arange(T) * dt
w = typ == 1
comz = X[:, w, 2].mean(1)
z = X[:, :, 2] - comz[:, None]
s = (t >= 40) & (t <= min(1000, 0.5 * t[-1]))
res = {'frames': T, 'length_ps': float(t[-1]), 'com_max_disp_A': float(np.abs(comz - comz[0]).max())}
names = {1: 'H2O', 4: 'H3O+', 6: 'OH-', 8: 'Na+', 9: 'Cl-'}
for ty, nm in names.items():
    m = typ == ty
    if not m.any(): continue
    msd = msd_fft(z[:, m])
    Dall = np.polyfit(t[s], msd.mean(1)[s], 1)[0] / 2 * 100
    Dind = [np.polyfit(t[s], msd[s, k], 1)[0] / 2 * 100 for k in range(m.sum())] if m.sum() < 50 else []
    r = {'n': int(m.sum()), 'Dz': float(Dall)}
    if Dind: r.update({'Dz_per_ion': [round(v, 2) for v in Dind], 'sem': float(np.std(Dind, ddof=1) / np.sqrt(len(Dind)))})
    res[nm] = r
# radial position of ions and pairing
cxy = X[:, w, :2].mean((0, 1))
def rad(m): return np.hypot(*(X[:, m, :2] - cxy).transpose(2, 0, 1))
for ty, nm in names.items():
    m = typ == ty
    if m.any() and ty != 1:
        r = rad(m); res[nm]['frac_contact_r>19'] = float((r > 19).mean()); res[nm]['mean_r'] = float(r.mean())
cat = 4 if (typ == 4).any() else 8; an = 9 if (typ == 9).any() else 6
cut = 3.6 if cat == 4 else 3.2
d = X[:, typ == cat][:, :, None, :] - X[:, typ == an][:, None, :, :]
d -= L * np.round(d / L)
dm = np.sqrt((d ** 2).sum(-1)).min(2)
res['pairing'] = {'pair': f'{names[cat]}-{names[an]}', 'cutoff_A': cut, 'frac_cations_paired': float((dm < cut).mean()),
                  'frac_paired_last_half': float((dm[T // 2:] < cut).mean()),
                  'min_dist_hist': np.histogram(dm, bins=np.arange(2, 12.5, 0.5))[0].tolist()}
json.dump(res, open(sys.argv[2], 'w'), indent=1)
print(json.dumps({k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk not in ('Dz_per_ion', 'min_dist_hist')}) for k, v in res.items()}, indent=1))
