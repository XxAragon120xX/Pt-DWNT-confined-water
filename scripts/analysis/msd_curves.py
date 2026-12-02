"""Curvas MSD (axial con COM removido, radial, 3D) para la Figura 3. Uso: python msd_curves.py out.npz file1.gz file2.gz ..."""
import sys, os, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ptdwnt_analysis as pa
def one(f):
    X, typ, boxes, steps, unw = pa.read_dump(f, [1, 4, 6])
    Lz = boxes[0, 2, 1] - boxes[0, 2, 0]; z = pa.unwrap_z(X[:, :, 2], Lz)
    com = z[:, typ == 1].mean(1)
    out = {}
    for sp, t in (('H2O', 1), ('H3O', 4), ('OH', 6)):
        m = typ == t
        mz = pa.msd_fft(z[:, m] - com[:, None]); mx = pa.msd_fft(X[:, m, 0]); my = pa.msd_fft(X[:, m, 1])
        out[sp] = np.vstack([mz, mx + my])
    return out
if __name__ == '__main__':
    res = Pool(2).map(one, sys.argv[2:])
    T = min(r['H2O'].shape[1] for r in res)
    np.savez(sys.argv[1], t=np.arange(T) * 4.0, **{sp: np.array([r[sp][:, :T] for r in res]) for sp in ('H2O', 'H3O', 'OH')})
    print('done', len(res), T)
