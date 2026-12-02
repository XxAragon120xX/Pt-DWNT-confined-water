"""Figures S1-S4 of the Supporting Information (same style as Figure 3 of the paper)."""
import numpy as np, matplotlib, json
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['TeX Gyre Termes', 'Liberation Serif'],
                     'mathtext.fontset': 'stix', 'font.size': 12, 'axes.linewidth': 0.9,
                     'xtick.direction': 'out', 'ytick.direction': 'out', 'xtick.major.size': 4, 'ytick.major.size': 4})
# run from the repository root: python scripts/figures/si_figs.py
AN = 'data/counterions'
CUR = 'data/counterions'
COL = {'H2O': '#3b74d9', 'H3O': '#9a62d6', 'Cl': '#d98c2b', 'Na': '#c4455b', 'OH': '#3fa463'}
LAB = {'H2O': r'H$_2$O', 'H3O': r'H$_3$O$^{+}$', 'Cl': r'Cl$^{-}$', 'Na': r'Na$^{+}$', 'OH': r'OH$^{-}$'}
JS = {'H2O': 'H2O', 'H3O': 'H3O+', 'Cl': 'Cl-', 'Na': 'Na+', 'OH': 'OH-'}
SYS = {'acido': ('Acidic electrolyte (8 H$_3$O$^+$ + 8 Cl$^-$)', ['H2O', 'H3O', 'Cl']),
       'basico': ('Basic electrolyte (8 Na$^+$ + 8 OH$^-$)', ['H2O', 'Na', 'OH'])}
D = {s: [np.load(f'{CUR}/{s}_r{r}.npz') for r in (1, 2, 3, 4)] for s in SYS}
J = {s: [json.load(open(f'{AN}/res_{s}_r{r}.json')) for r in (1, 2, 3, 4)] for s in SYS}

# ---------------- Figure S1: MSD_z of every species, 4 replicas
fig, axes = plt.subplots(2, 3, figsize=(12.6, 9.2))
for row, s in enumerate(SYS):
    title, sp = SYS[s]
    nmin = min(len(d['t']) for d in D[s]); t = D[s][0]['t'][:nmin]; sl = slice(1, nmin)
    for k, key in enumerate(sp):
        ax = axes[row, k]; col = COL[key]
        M = np.array([d['msd_' + key][:nmin] for d in D[s]])
        mean, std = M.mean(0), M.std(0)
        ax.fill_between(t[sl], np.clip(mean - std, 1e-2, None)[sl], (mean + std)[sl], color=col, alpha=0.20, lw=0)
        for m in M: ax.plot(t[sl], m[sl], color=col, lw=0.7, alpha=0.5)
        ax.plot(t[sl], mean[sl], color=col, lw=1.8, zorder=3)
        if key == 'H2O': ax.plot(t[sl], 2 * 0.236 * t[sl], color='k', ls=(0, (5, 4)), lw=1.1, zorder=4)
        vals = [j[JS[key]]['Dz'] for j in J[s]]
        ax.text(0.95, 0.08, f'$D_z$ = {np.mean(vals):.1f} ± {np.std(vals, ddof=1):.1f}\n× 10$^{{-10}}$ m$^2$/s',
                transform=ax.transAxes, ha='right', va='bottom', fontsize=11.5, linespacing=1.4)
        ax.set_yscale('log'); ax.set_ylim(5, 1e4); ax.set_xlim(0, t[-1])
        ax.set_title(LAB[key], fontsize=16, fontweight='bold', pad=6)
        ax.text(-0.01, 1.02, f'({"abcdef"[3 * row + k]})', transform=ax.transAxes, fontsize=12, ha='right', va='bottom')
        ax.set_xlabel('Time (ps)', fontweight='bold'); ax.set_ylabel(r'MSD$_z$ (Å$^2$)', fontweight='bold')
    axes[row, 0].annotate(title, xy=(0, 1.16), xycoords='axes fraction', fontsize=13, fontweight='bold')
h = [Line2D([], [], color='0.3', lw=0.7, alpha=0.6), (Patch(facecolor='0.6', alpha=0.3), Line2D([], [], color='0.2', lw=1.8)),
     Line2D([], [], color='k', ls=(0, (5, 4)), lw=1.1)]
fig.legend(h, ['Individual trajectories', 'Mean (±1 SD)', 'Bulk TIP4P/2005 (H$_2$O)'], loc='lower center', ncol=3,
           frameon=False, fontsize=11)
fig.tight_layout(rect=(0, 0.04, 1, 1), h_pad=3.0)
fig.savefig('figures/si/FigS1_MSD_contraiones.png', dpi=300); plt.close(fig)

# ---------------- Figure S2: paired fraction vs time
fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.6), sharey=True)
for ax, s, lab, col in zip(axes, SYS, ['H$_3$O$^+$ paired with Cl$^-$ (O–Cl < 3.6 Å)', 'Na$^+$ paired with OH$^-$ (Na–O < 3.2 Å)'],
                           [COL['H3O'], COL['Na']]):
    for r, d in enumerate(D[s]):
        p = d['paired']; t = d['t'] / 1000
        w = 25; ps = np.convolve(p, np.ones(w) / w, mode='valid'); tt = t[w // 2: w // 2 + len(ps)]
        ax.plot(tt, ps, lw=1.4, color=col, alpha=[1, 0.75, 0.55, 0.35][r], label=f'Trajectory {r + 1}')
    ax.set_xlim(0, 5); ax.set_ylim(0, 1); ax.set_xlabel('Time (ns)', fontweight='bold')
    ax.set_title(lab, fontsize=13, pad=6)
    ax.text(-0.01, 1.02, '(a)' if s == 'acido' else '(b)', transform=ax.transAxes, fontsize=12, ha='right', va='bottom')
    ax.legend(frameon=False, fontsize=10, loc='upper left')
axes[0].set_ylabel('Fraction of cations in contact pairs', fontweight='bold')
fig.tight_layout(); fig.savefig('figures/si/FigS2_pares.png', dpi=300); plt.close(fig)

# ---------------- Figure S3: radial number-density profiles of each species
fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.8), sharey=True)
for ax, s in zip(axes, SYS):
    title, sp = SYS[s]; e = D[s][0]['redges']; rc = 0.5 * (e[1:] + e[:-1]); inside = rc < 23.5
    for key in sp:
        H = np.mean([d['rhist_' + key] for d in D[s]], 0)
        ref = (H[inside] * rc[inside]).sum() / rc[inside].sum()          # area-weighted mean inside the channel
        ax.plot(rc, H / ref, color=COL[key], lw=1.8 if key != 'H2O' else 1.4, ls='-' if key != 'H2O' else (0, (4, 2)),
                label=LAB[key])
    ax.axvspan(19, 23.5, color='0.85', zorder=0, lw=0); ax.text(21.25, 0.95, 'contact\nlayer', transform=ax.get_xaxis_transform(),
                                                          ha='center', va='top', fontsize=10, color='0.35')
    ax.set_xlim(0, 24); ax.set_xlabel('r (Å)', fontweight='bold'); ax.set_title(title, fontsize=13, pad=6)
    ax.text(-0.01, 1.02, '(a)' if s == 'acido' else '(b)', transform=ax.transAxes, fontsize=12, ha='right', va='bottom')
    ax.legend(frameon=False, fontsize=11, loc='upper left')
axes[0].set_ylabel(r'$\rho_i(r)\,/\,\langle\rho_i\rangle$', fontweight='bold')
fig.tight_layout(); fig.savefig('figures/si/FigS3_radial_iones.png', dpi=300); plt.close(fig)

# ---------------- Figure S4: SWM4-NDP confined vs bulk
c = np.loadtxt('data/swm4ndp/msd_H2O.dat')
b = np.load('data/swm4ndp/bulk_msd.npz')
fig, ax = plt.subplots(figsize=(6.6, 4.8))
ax.plot(b['t'], b['msd1d'], color='0.15', lw=1.8, label='Bulk SWM4-NDP, MSD$_{3D}$/3')
ax.plot(c[:, 0], c[:, 1], color=COL['H2O'], lw=1.8, label='Confined SWM4-NDP, MSD$_z$')
tt = np.linspace(0, 1000, 50)
ax.plot(tt, 2 * 0.114 * tt, color='0.15', ls=(0, (5, 4)), lw=1.0, label=r'2$D$t, $D$ = 11.4 × 10$^{-10}$ m$^2$/s')
ax.set_xlim(0, 500); ax.set_ylim(0, 130); ax.set_xlabel('Time (ps)', fontweight='bold')
ax.set_ylabel(r'MSD per dimension (Å$^2$)', fontweight='bold'); ax.legend(frameon=False, fontsize=10.5, loc='upper left')
fig.tight_layout(); fig.savefig('figures/si/FigS4_SWM4_bulk.png', dpi=300); plt.close(fig)
print('ok')
