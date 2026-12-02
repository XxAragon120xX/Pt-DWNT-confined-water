#!/usr/bin/env python3
"""
Post-processing of Pt-DWNT confined-electrolyte trajectories (LAMMPS dump).

Analyses (A1-A5 of the manuscript review):
  A1  MSD split into axial (z) and radial (xy) parts -> D_z, D_3D, alpha(t)
  A2  radial number density rho(r) of water O, H3O+ O, OH- O; 2D (r,z) map; rho(z) + FFT
  A3  ion residence in the wall-contact layer: occupancy, survival function, mean residence time
  A4  H3O+(O) - OH-(O) radial distribution and contact-pair fraction
  A5  layer-resolved axial diffusion (contact layer vs core)

Input: a LAMMPS text dump with columns 'id type' and either 'xu yu zu' (preferred)
or 'x y z' (wrapped; z is then unwrapped between consecutive frames, which needs
a dump interval short enough that no molecule moves > Lz/2 between frames).

Usage example:
  python ptdwnt_analysis.py traj.lammpstrj --dt-frame 1.0 \
      --type-pt 1 --type-ow 2 --type-oh3o 4 --type-ooh 6 --out results_rep01
(--dt-frame = time between saved frames in ps; run with -h for all options)
"""
import argparse, gzip, json, os, sys
import numpy as np

# ----------------------------------------------------------------- dump reader
def read_dump(path, keep_types, stride=1, max_frames=None):
    op = gzip.open if path.endswith('.gz') else open
    frames, boxes, steps = [], [], []
    ids_ref = types_ref = None
    with op(path, 'rt') as f:
        nread = 0
        while True:
            line = f.readline()
            if not line:
                break
            if not line.startswith('ITEM: TIMESTEP'):
                continue
            step = int(f.readline()); f.readline()
            nat = int(f.readline())
            f.readline()  # ITEM: BOX BOUNDS
            b = [list(map(float, f.readline().split()[:2])) for _ in range(3)]
            hdr = f.readline().split()[2:]
            block = [f.readline() for _ in range(nat)]
            # restarts with 'dump_modify append yes' repeat frames: keep the newest copy
            while steps and steps[-1] >= step:
                frames.pop(); boxes.pop(); steps.pop()
            nread += 1
            if (nread - 1) % stride:
                continue
            arr = np.loadtxt(block)
            col = {c: i for i, c in enumerate(hdr)}
            if 'xu' in col:
                xyz = arr[:, [col['xu'], col['yu'], col['zu']]]; unwrapped = True
            else:
                xyz = arr[:, [col['x'], col['y'], col['z']]]; unwrapped = False
                if 'xs' in col:
                    raise SystemExit('scaled coords not supported; dump x y z or xu yu zu')
            ids = arr[:, col['id']].astype(int); typ = arr[:, col['type']].astype(int)
            order = np.argsort(ids); ids, typ, xyz = ids[order], typ[order], xyz[order]
            if ids_ref is None:
                ids_ref, types_ref = ids, typ
                mask = np.isin(typ, keep_types)
            frames.append(xyz[mask]); boxes.append(np.array(b)); steps.append(step)
            if max_frames and len(frames) >= max_frames:
                break
    X = np.array(frames)
    return X, types_ref[np.isin(types_ref, keep_types)], np.array(boxes), np.array(steps), unwrapped

def unwrap_z(z, Lz):
    dz = np.diff(z, axis=0)
    dz -= Lz * np.round(dz / Lz)
    return np.concatenate([z[:1], z[:1] + np.cumsum(dz, axis=0)], axis=0)

# ----------------------------------------------------------------- MSD helpers
def msd_fft(x):
    """MSD of 1D trajectories x[t, n] via FFT (all time origins). Returns MSD[t]."""
    T = x.shape[0]
    def acf(a):
        F = np.fft.rfft(a, n=2 * T, axis=0)
        r = np.fft.irfft(F * np.conj(F), axis=0)[:T]
        return r / (T - np.arange(T))[:, None]
    D = x ** 2
    Q = 2 * D.sum(0)
    S1 = np.zeros((T, x.shape[1]))
    S1[0] = Q / T
    for m in range(1, T):
        Q = Q - D[m - 1] - D[T - m]
        S1[m] = Q / (T - m)
    return (S1 - 2 * acf(x)).mean(1)

def fit_D(t, msd, t0, t1, dim):
    m = (t >= t0) & (t <= t1)
    p = np.polyfit(t[m], msd[m], 1)
    pred = np.polyval(p, t[m]); ss = ((msd[m] - pred) ** 2).sum(); st = ((msd[m] - msd[m].mean()) ** 2).sum()
    return p[0] / (2 * dim) * 1e-20 / 1e-12 / 1e-10, 1 - ss / st   # Å^2/ps -> 1e-10 m^2/s

def local_alpha(t, msd):
    lt, lm = np.log(t[1:]), np.log(np.clip(msd[1:], 1e-12, None))
    return t[1:], np.gradient(lm, lt)

# ----------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('dump')
    ap.add_argument('--dt-frame', type=float, required=True, help='ps between saved frames (after stride)')
    ap.add_argument('--type-pt', type=int, nargs='+', default=[], help='Pt types (omit if the dump has no Pt; axis then taken from water)')
    ap.add_argument('--type-ow', type=int, required=True, help='water oxygen type')
    ap.add_argument('--type-oh3o', type=int, default=None, help='hydronium oxygen type')
    ap.add_argument('--type-ooh', type=int, default=None, help='hydroxide oxygen type')
    ap.add_argument('--stride', type=int, default=1)
    ap.add_argument('--max-frames', type=int, default=None)
    ap.add_argument('--fit', type=float, nargs=2, default=None, help='fit window ps (default 10%%-50%% of trajectory)')
    ap.add_argument('--dr', type=float, default=0.25)
    ap.add_argument('--dz', type=float, default=0.10)
    ap.add_argument('--contact', type=float, default=None, help='contact-layer inner radius Å (default: from first water peak)')
    ap.add_argument('--out', default='ptdwnt_results')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'serif', 'font.size': 10})

    species = {'H2O': a.type_ow}
    if a.type_oh3o: species['H3O+'] = a.type_oh3o
    if a.type_ooh: species['OH-'] = a.type_ooh
    colors = {'H2O': '#1f5fbf', 'H3O+': '#d1621b', 'OH-': '#2e8b57'}
    keep = list(a.type_pt) + list(species.values())
    print('reading dump ...', flush=True)
    X, typ, boxes, steps, unwrapped = read_dump(a.dump, keep, a.stride, a.max_frames)
    T = X.shape[0]; t = np.arange(T) * a.dt_frame
    Lz = boxes[0, 2, 1] - boxes[0, 2, 0]
    print(f'{T} frames, {X.shape[1]} atoms kept, Lz = {Lz:.3f} Å, unwrapped dump = {unwrapped}')
    pt = np.isin(typ, a.type_pt)
    if pt.any():
        cx, cy = X[:, pt, 0].mean(), X[:, pt, 1].mean()
        rpt = np.hypot(X[0, pt, 0] - cx, X[0, pt, 1] - cy)
        Rin = np.sort(rpt)[: max(1, int(0.45 * pt.sum()))].mean()  # mean radius of inner shell (approx.)
    else:  # no Pt in the dump: axis = centre of the water column, wall radius from outermost water
        ow = typ == a.type_ow
        xy = X[:, ow, :2] - np.floor(X[:, ow, :2] / boxes[0, :2, 1]) * boxes[0, :2, 1]
        cx, cy = xy[..., 0].mean(), xy[..., 1].mean()
        Rin = np.percentile(np.hypot(xy[..., 0] - cx, xy[..., 1] - cy), 99.9) + 2.5
        print(f'no Pt in dump: axis from water ({cx:.2f}, {cy:.2f}), R_wall ~ {Rin:.2f} A')
    res = {'n_frames': T, 'dt_frame_ps': a.dt_frame, 'Lz_A': Lz, 'axis_xy': [cx, cy], 'R_inner_mean_A': Rin}

    def coords(tp):
        s = typ == tp
        P = X[:, s, :].copy()
        if not unwrapped:
            P[:, :, 2] = unwrap_z(P[:, :, 2], Lz)
            # x,y never cross the box inside a tube; no unwrapping needed
        return P

    # ---------------- A1: MSD axial / radial
    fit = a.fit or (0.1 * t[-1], 0.5 * t[-1])
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    res['diffusion'] = {}
    P_cache = {}
    for name, tp in species.items():
        P = coords(tp); P_cache[name] = P
        mz = msd_fft(P[:, :, 2]); mx = msd_fft(P[:, :, 0]); my = msd_fft(P[:, :, 1])
        m3 = mx + my + mz
        Dz, R2z = fit_D(t, mz, *fit, dim=1)
        D3, R23 = fit_D(t, m3, *fit, dim=3)
        Dxy_s, _ = fit_D(t, mx + my, t[1], min(t[-1], 10 * a.dt_frame + t[1]), dim=2)
        res['diffusion'][name] = {'n_molecules': P.shape[1], 'D_z': Dz, 'R2_z': R2z, 'D_3D_naive': D3, 'R2_3D': R23,
                                  'D_xy_short_time': Dxy_s, 'fit_window_ps': list(fit),
                                  'MSD_xy_plateau_A2': float((mx + my)[-T // 5:].mean())}
        np.savetxt(f'{a.out}/msd_{name}.dat', np.c_[t, mz, mx + my, m3], header='t_ps MSD_z MSD_xy MSD_3D (A^2)')
        ax[0].loglog(t[1:], mz[1:], color=colors[name], lw=2, label=f'{name} axial (z)')
        ax[0].loglog(t[1:], (mx + my)[1:], color=colors[name], lw=1.5, ls='--', label=f'{name} radial (xy)')
        ta, al = local_alpha(t, mz)
        ax[1].semilogx(ta, al, color=colors[name], lw=2, label=name)
    ax[0].axvspan(*fit, color='0.9', zorder=0)
    ax[0].set_xlabel('t (ps)'); ax[0].set_ylabel('MSD (Å$^2$)'); ax[0].legend(frameon=False, fontsize=8)
    ax[1].axhline(1, color='0.5', lw=0.8); ax[1].set_ylim(0, 2)
    ax[1].set_xlabel('t (ps)'); ax[1].set_ylabel(r'$\alpha(t)=d\,\ln MSD_z/d\,\ln t$'); ax[1].legend(frameon=False)
    fig.tight_layout(); fig.savefig(f'{a.out}/A1_msd_axial_radial.png', dpi=300); plt.close(fig)

    # ---------------- A2: radial density, (r,z) map, rho(z) FFT
    rmax = Rin + 1.0
    redges = np.arange(0, rmax + a.dr, a.dr); rc = 0.5 * (redges[1:] + redges[:-1])
    shell_vol = np.pi * (redges[1:] ** 2 - redges[:-1] ** 2) * Lz
    fig, ax = plt.subplots(figsize=(5.5, 4))
    rho_r = {}
    for name in species:
        P = P_cache[name]
        r = np.hypot(P[:, :, 0] - cx, P[:, :, 1] - cy).ravel()
        h, _ = np.histogram(r, redges)
        rho = h / shell_vol / T
        rho_r[name] = rho
        np.savetxt(f'{a.out}/rho_r_{name}.dat', np.c_[rc, rho], header='r_A number_density_A^-3')
    w = rho_r['H2O']; ax.plot(rc, w / 0.03343, color=colors['H2O'], lw=2, label='H$_2$O (O) / bulk')
    ax2 = ax.twinx() if len(species) > 1 else None
    for name in species:
        if name == 'H2O': continue
        ax2.plot(rc, rho_r[name] / rho_r[name][rc < Rin - 6].mean(), color=colors[name], lw=1.5, label=f'{name} (O), norm. to core')
    ax.set_xlabel('r (Å)'); ax.set_ylabel(r'$\rho_{O}(r)/\rho_{bulk}$')
    if ax2: ax2.set_ylabel('ion density / core density'); ax2.legend(frameon=False, fontsize=8, loc='center left')
    ax.legend(frameon=False, fontsize=8, loc='upper left')
    fig.tight_layout(); fig.savefig(f'{a.out}/A2_radial_density.png', dpi=300); plt.close(fig)
    # contact layer: water first peak beyond core and its following minimum
    peak = np.argmax(np.where(rc > Rin - 6, w, 0))
    after = peak + np.argmin(w[peak:peak + int(4 / a.dr)])
    before = peak - np.argmin(w[max(0, peak - int(4 / a.dr)):peak + 1][::-1])
    r_contact = a.contact or rc[before]
    res['radial'] = {'water_first_peak_r_A': rc[peak], 'contact_layer_inner_r_A': r_contact,
                     'first_min_after_peak_r_A': rc[after],
                     'core_water_density_rel_bulk': float(w[rc < Rin - 8].mean() / 0.03343)}
    # (r, z) map and rho(z)
    P = P_cache['H2O']
    zf = np.mod(P[:, :, 2] - boxes[0, 2, 0], Lz).ravel()
    r = np.hypot(P[:, :, 0] - cx, P[:, :, 1] - cy).ravel()
    zedges = np.arange(0, Lz + a.dz, a.dz)
    H, _, _ = np.histogram2d(r, zf, [redges, zedges])
    H = H / (np.pi * (redges[1:] ** 2 - redges[:-1] ** 2))[:, None] / a.dz / T / 0.03343
    np.save(f'{a.out}/rz_map_H2O.npy', H)
    fig, ax = plt.subplots(figsize=(7, 3.6))
    zw = min(Lz, 15.0)
    im = ax.pcolormesh(0.5 * (zedges[1:] + zedges[:-1]), rc, H, cmap='viridis', shading='auto', vmin=0, vmax=np.percentile(H, 99.5))
    ax.set_xlim(0, zw); ax.set_xlabel('z (Å)'); ax.set_ylabel('r (Å)')
    fig.colorbar(im, label=r'$\rho_O(r,z)/\rho_{bulk}$'); fig.tight_layout()
    fig.savefig(f'{a.out}/A2_rz_map_H2O.png', dpi=300); plt.close(fig)
    rz, _ = np.histogram(zf, zedges); rz = rz / rz.mean()
    rz_contact, _ = np.histogram(zf[r > r_contact], zedges); rz_contact = rz_contact / max(rz_contact.mean(), 1e-12)
    freq = np.fft.rfftfreq(len(rz), a.dz)
    out_fft = {}
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    for lab, prof, c in (('whole channel', rz, '#1f5fbf'), ('contact layer', rz_contact, '#d1621b')):
        amp = np.abs(np.fft.rfft(prof - prof.mean())) / len(prof) * 2
        k = np.argmax(amp[1:]) + 1
        out_fft[lab] = {'dominant_period_A': 1 / freq[k], 'relative_amplitude': amp[k]}
        ax[0].plot(0.5 * (zedges[1:] + zedges[:-1]), prof, color=c, lw=1.2, label=lab)
        ax[1].plot(freq[1:], amp[1:], color=c, lw=1.5, label=f'{lab}: {1 / freq[k]:.3f} Å')
    ax[0].set_xlim(0, zw); ax[0].set_xlabel('z (Å)'); ax[0].set_ylabel(r'$\rho(z)/\langle\rho\rangle$'); ax[0].legend(frameon=False, fontsize=8)
    ax[1].set_xlim(0, 1.5); ax[1].set_xlabel('spatial frequency (Å$^{-1}$)'); ax[1].set_ylabel('FFT amplitude'); ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(f'{a.out}/A2_rho_z_fft.png', dpi=300); plt.close(fig)
    res['axial_density_fft'] = out_fft

    # ---------------- A3: ion residence in contact layer
    res['ion_contact'] = {}
    if len(species) > 1:
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
        for name in species:
            if name == 'H2O': continue
            P = P_cache[name]
            r = np.hypot(P[:, :, 0] - cx, P[:, :, 1] - cy)
            inside = r > r_contact
            # residence episodes
            lengths = []
            for j in range(inside.shape[1]):
                s = np.r_[0, inside[:, j].astype(int), 0]; d = np.diff(s)
                st, en = np.where(d == 1)[0], np.where(d == -1)[0]
                lengths += list((en - st) * a.dt_frame)
            lengths = np.array(lengths)
            tt = np.arange(0, t[-1] + a.dt_frame, a.dt_frame)
            surv = np.array([(lengths >= x).mean() if len(lengths) else np.nan for x in tt])
            res['ion_contact'][name] = {'fraction_time_in_contact_layer': float(inside.mean()),
                                        'n_episodes': int(len(lengths)),
                                        'mean_residence_ps': float(lengths.mean()) if len(lengths) else None,
                                        'max_residence_ps': float(lengths.max()) if len(lengths) else None}
            ax[0].semilogy(tt, surv, color=colors[name], lw=2, label=name)
            for j in range(min(4, r.shape[1])):
                ax[1].plot(t, r[:, j], color=colors[name], lw=0.6, alpha=0.8)
        ax[0].set_xlabel('t (ps)'); ax[0].set_ylabel('survival in contact layer'); ax[0].legend(frameon=False)
        ax[1].axhline(r_contact, color='0.4', ls='--', lw=0.8); ax[1].set_xlabel('t (ps)'); ax[1].set_ylabel('r(t) of individual ions (Å)')
        fig.tight_layout(); fig.savefig(f'{a.out}/A3_ion_contact_residence.png', dpi=300); plt.close(fig)

    # ---------------- A4: H3O+ - OH- pairing
    if 'H3O+' in species and 'OH-' in species:
        A, B = P_cache['H3O+'], P_cache['OH-']
        d = A[:, :, None, :] - B[:, None, :, :]
        d[..., 2] -= Lz * np.round(d[..., 2] / Lz)
        dist = np.linalg.norm(d, axis=-1)
        edges = np.arange(2.0, 15.0, 0.1)
        h, _ = np.histogram(dist.ravel(), edges)
        np.savetxt(f'{a.out}/A4_hist_O_H3O_O_OH.dat', np.c_[0.5 * (edges[1:] + edges[:-1]), h / T], header='r_A counts_per_frame')
        res['ion_pairing'] = {'fraction_H3O_with_OH_within_3.2A': float((dist.min(2) < 3.2).mean()),
                              'fraction_H3O_with_OH_within_4.0A': float((dist.min(2) < 4.0).mean()),
                              'mean_min_distance_A': float(dist.min(2).mean())}
        npaired = (dist.min(2) < 3.3).sum(1)
        np.savetxt(f'{a.out}/A4_paired_vs_time.dat', np.c_[t, npaired], header='t_ps n_H3O_paired_with_OH(<3.3A)')
        first = [int(np.argmax(dist[:, i, :].min(1) < 3.3)) if (dist[:, i, :].min(1) < 3.3).any() else -1 for i in range(A.shape[1])]
        res['ion_pairing']['pair_formation_time_ps_per_H3O'] = [float(t[k]) if k >= 0 else None for k in first]
        res['ion_pairing']['fraction_paired_last_10pct'] = float(npaired[-max(1, T // 10):].mean() / A.shape[1])
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
        ax[0].plot(0.5 * (edges[1:] + edges[:-1]), h / T, color='0.2', lw=1.5)
        ax[0].set_xlabel(r'O(H$_3$O$^+$)–O(OH$^-$) distance (Å)'); ax[0].set_ylabel('pairs per frame per bin')
        ax[1].plot(t, npaired, color='0.2', lw=1.2); ax[1].set_ylim(-0.3, A.shape[1] + 0.3)
        ax[1].set_xlabel('t (ps)'); ax[1].set_ylabel(r'H$_3$O$^+$ paired with OH$^-$ (<3.3 Å)')
        fig.tight_layout(); fig.savefig(f'{a.out}/A4_ion_pairing.png', dpi=300); plt.close(fig)

    # ---------------- A5: layer-resolved axial diffusion (conditional, short windows)
    P = P_cache['H2O']
    r = np.hypot(P[:, :, 0] - cx, P[:, :, 1] - cy)
    win = max(5, int(round(20.0 / a.dt_frame)))  # 20 ps windows
    win = min(win, T // 3)
    out = {}
    for lab, cond in (('contact layer', lambda rr: rr > r_contact), ('core', lambda rr: rr < r_contact - 6.0)):
        acc = np.zeros(win); n = 0
        for t0 in range(0, T - win, max(1, win // 2)):
            stay = np.all(cond(r[t0:t0 + win]), axis=0)
            if stay.sum() == 0: continue
            dz = P[t0:t0 + win, stay, 2] - P[t0, stay, 2]
            acc += (dz ** 2).sum(1); n += stay.sum()
        if n:
            m = acc / n; tw = np.arange(win) * a.dt_frame
            Dz, R2 = fit_D(tw, m, tw[1], tw[-1], 1)
            out[lab] = {'D_z': Dz, 'R2': R2, 'n_molecule_windows': int(n), 'window_ps': float(tw[-1])}
    res['layer_resolved_Dz_H2O'] = out

    with open(f'{a.out}/summary.json', 'w') as f:
        json.dump(res, f, indent=2, default=float)
    print(json.dumps(res, indent=2, default=float))
    print('D in units of 1e-10 m^2/s. Figures and data written to', a.out)

if __name__ == '__main__':
    main()
