"""D_z (multi-origen, con/sin quitar el COM del agua) para todas las trayectorias reducidas.
Uso: python tablas_dz.py <carpeta_reducidas> <salida.json>
"""
import sys, os, json, glob, gzip
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ptdwnt_analysis as pa

SRC, OUT = sys.argv[1], sys.argv[2]


def read_types(path):
    """devuelve X[t,n,3] (z desenvuelto despues), tipos, Lz, pasos"""
    X, typ, boxes, steps, unw = pa.read_dump(path, [1, 2, 3, 4, 6])
    return X, typ, boxes[0, 2, 1] - boxes[0, 2, 0], steps


def fit(t, m, a, b, dim):
    s = (t >= a) & (t <= b)
    p = np.polyfit(t[s], m[s], 1)
    return p[0] / (2 * dim) * 100.0  # A^2/ps -> 1e-10 m^2/s


def analyse(name):
    files = [f'{SRC}/{name}.lammpstrj.gz']
    cont = f'{SRC}/{name}cont.lammpstrj.gz'
    reax = name.startswith('RX_')
    X, typ, Lz, steps = read_types(files[0])
    note = ''
    if os.path.exists(cont):
        X2, typ2, _, steps2 = read_types(cont)
        if steps2[0] >= steps[-1]:
            k = 1 if steps2[0] == steps[-1] else 0   # el primer frame del cont repite el ultimo
            X = np.concatenate([X, X2[k:]]); steps = np.concatenate([steps, steps2[k:]]); note = 'concatenated with cont'
        else:
            note = f'cont not appended (steps {steps2[0]} <= {steps[-1]})'
    dt = (0.5 if reax else 2.0) * (steps[1] - steps[0]) / 1000.0  # ps per frame (fs * steps)
    T = len(X); t = np.arange(T) * dt
    tw = typ == (2 if reax else 1)
    z = pa.unwrap_z(X[:, :, 2], Lz)
    comz = z[:, tw].mean(1)
    res = {'n_frames': T, 'dt_ps': dt, 'length_ps': float(t[-1]), 'note': note}
    if reax:
        a, b = 20.0, min(200.0, 0.4 * t[-1])
    else:
        a, b = 40.0, min(1000.0, 0.5 * t[-1])
    res['fit_window_ps'] = [a, b]
    species = {'H2O': tw} if reax else {'H2O': tw, 'H3O+': typ == 4, 'OH-': typ == 6}
    for sp, m in species.items():
        if m.sum() == 0:
            continue
        zz = z[:, m]
        raw = pa.msd_fft(zz)
        cor = pa.msd_fft(zz - comz[:, None] + comz[0])
        r = {'n': int(m.sum()), 'Dz_raw': fit(t, raw, a, b, 1), 'Dz_comcorr': fit(t, cor, a, b, 1)}
        # D_3D "como antes": un solo origen de tiempo, MSD 3D con COM del grupo removido, ajuste 0-1500 ps (TIP4P) o 0-500 ps (ReaxFF)
        P = X[:, m].copy(); P[:, :, 2] = zz
        d = P - P[0]; d = d - d.mean(1, keepdims=True)
        msd3 = (d ** 2).sum(2).mean(1)
        e = 500.0 if reax else 1500.0
        s = (t > 0) & (t <= min(e, t[-1]))
        r['D3D_singleorigin'] = np.polyfit(t[s], msd3[s], 1)[0] / 6 * 100.0
        res[sp] = r
    res['com_max_disp_A'] = float(np.abs(comz - comz[0]).max())
    print(name, json.dumps({k: (round(v['Dz_comcorr'], 2) if isinstance(v, dict) else v) for k, v in res.items()
                            if k in ('H2O', 'H3O+', 'OH-', 'length_ps')}), flush=True)
    return name, res


if __name__ == '__main__':
    names = sorted({os.path.basename(f).replace('.lammpstrj.gz', '') for f in glob.glob(f'{SRC}/*.lammpstrj.gz')})
    names = [n for n in names if not n.endswith('cont')]
    if len(sys.argv) > 3: names = [n for n in names if n.startswith(sys.argv[3])]
    with Pool(int(os.environ.get('NPROC', '4'))) as pool:
        out = dict(pool.map(analyse, names))
    json.dump(out, open(OUT, 'w'), indent=1, default=float)
