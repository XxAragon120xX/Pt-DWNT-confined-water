"""Curves for the SI from one counterion trajectory: MSD_z per species, pairing vs time, radial histograms."""
import sys, os, numpy as np
# usage: python si_curves.py acido|basico out.npz traj.lammpstrj.gz [traj_cont.lammpstrj.gz]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'contraiones_dz.py')).read()
ns = {}; exec(src.split('if len(sys.argv) > 3:')[0], ns)
read, msd_fft = ns['read'], ns['msd_fft']
sysname, out, files = sys.argv[1], sys.argv[2], sys.argv[3:]
if len(files) == 2:
    X1, typ, L, s1 = read(files[0]); X2, _, _, s2 = read(files[1]); k = s1 < s2[0]
    X = np.concatenate([X1[k], X2]); steps = np.concatenate([s1[k], s2])
else:
    X, typ, L, steps = read(files[0])
dt = (steps[1] - steps[0]) * 2e-3; T = len(X); t = np.arange(T) * dt
w = typ == 1; comz = X[:, w, 2].mean(1); z = X[:, :, 2] - comz[:, None]
res = {'t': t}
for ty, nm in {1: 'H2O', 4: 'H3O', 6: 'OH', 8: 'Na', 9: 'Cl'}.items():
    m = typ == ty
    if m.any(): res['msd_' + nm] = msd_fft(z[:, m]).mean(1)
cxy = X[:, w, :2].mean((0, 1)); edges = np.arange(0, 26.01, 0.5)
for ty, nm in {4: 'H3O', 6: 'OH', 8: 'Na', 9: 'Cl', 1: 'H2O'}.items():
    m = typ == ty
    if m.any():
        r = np.hypot(*(X[:, m, :2] - cxy).transpose(2, 0, 1)).ravel()
        h, _ = np.histogram(r, edges); res['rhist_' + nm] = h / (np.pi * (edges[1:] ** 2 - edges[:-1] ** 2)) / L[2] / T
cat, an, cut = (4, 9, 3.6) if sysname == 'acido' else (8, 6, 3.2)
d = X[:, typ == cat][:, :, None, :] - X[:, typ == an][:, None, :, :]; d -= L * np.round(d / L)
dm = np.sqrt((d ** 2).sum(-1)).min(2); res['paired'] = (dm < cut).mean(1); res['mindist_all'] = dm.ravel()[::7]
res['redges'] = edges
np.savez_compressed(out, **res); print(out, T)
