"""Figure 3 copying the layout of the original manuscript figure (three panels, one per species,
replicas + mean +-1 SD, log y axis, D box, legend at the bottom), redrawn with the axial MSD_z
of the 12 trajectories (values of Table 1)."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['TeX Gyre Termes', 'Liberation Serif'],
                     'mathtext.fontset': 'stix', 'font.size': 12, 'axes.linewidth': 0.9,
                     'xtick.direction': 'out', 'ytick.direction': 'out',
                     'xtick.major.size': 4, 'ytick.major.size': 4})
d = np.load('tablas/msd_T1.npz'); t = d['t']
SP = [('H2O', r'H$_2$O', '#3b74d9', (23.5, 0.3)),
      ('H3O', r'H$_3$O$^{+}$', '#9a62d6', (16.4, 4.0)),
      ('OH', r'OH$^{-}$', '#3fa463', (14.8, 3.6))]
s = slice(1, None)  # skip t = 0 on the log axis

fig, axes = plt.subplots(1, 3, figsize=(12.6, 5.0))
for k, (ax, (key, lab, col, (D, sd))) in enumerate(zip(axes, SP)):
    M = d[key][:, 0]                      # MSD_z, COM-corrected, per trajectory (A^2)
    mean, std = M.mean(0), M.std(0)
    ax.fill_between(t[s], np.clip(mean - std, 1e-3, None)[s], (mean + std)[s], color=col, alpha=0.20, lw=0)
    for m in M:
        ax.plot(t[s], m[s], color=col, lw=0.7, alpha=0.45)
    ax.plot(t[s], mean[s], color=col, lw=1.8, zorder=3)
    if key == 'H2O':
        ax.plot(t[s], 2 * 0.236 * t[s], color='k', ls=(0, (5, 4)), lw=1.1, zorder=4)   # bulk TIP4P/2005, 2 D_bulk t
        ax.plot(t[s], d['H2O'][:, 1].mean(0)[s], color='0.4', lw=1.2, ls=':')          # radial MSD_xy
    ax.set_yscale('log'); ax.set_ylim(10, 4e3); ax.set_xlim(0, t[-1])
    ax.set_xticks([0, 500, 1000, 1500, 2000, 2500])
    ax.set_title(lab, fontsize=17, fontweight='bold', pad=8)
    ax.text(-0.01, 1.02, f'({chr(97 + k)})', transform=ax.transAxes, fontsize=12, ha='right', va='bottom')
    ax.set_xlabel('Time (ps)', fontweight='bold')
    ax.set_ylabel(r'MSD$_z$ (Å$^2$)', fontweight='bold')
    ax.text(0.93, 0.10, f'$D_z$ = {D:.1f} ± {sd:.1f}\n× 10$^{{-10}}$ m$^2$/s', transform=ax.transAxes,
            ha='right', va='bottom', fontsize=12, linespacing=1.4)

h = [(Patch(facecolor=c, alpha=0.25, edgecolor='none'), Line2D([], [], color=c, lw=1.8)) for _, _, c, _ in SP]
labels = [r'Mean ($\pm$1 SD) – ' + l for _, l, _, _ in SP]
extra = [Line2D([], [], color='k', ls=(0, (5, 4)), lw=1.1), Line2D([], [], color='0.4', ls=':', lw=1.2)]
fig.legend(h + extra, labels + ['Bulk TIP4P/2005 (H$_2$O)', r'Radial MSD$_{xy}$ (H$_2$O)'],
           loc='lower center', ncol=5, frameon=False, fontsize=10.5, handlelength=2.8, columnspacing=2.2)
fig.tight_layout(rect=(0, 0.08, 1, 1), w_pad=2.0)
fig.savefig('figs_final/Fig3_MSD.png', dpi=300)
print('ok')
