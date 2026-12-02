"""Visual abstract for the repository README. Run from the repository root:
    python scripts/figures/visual_abstract.py
"""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'DejaVu Sans'],
                     'mathtext.fontset': 'dejavusans', 'axes.linewidth': 0.8})
INK, MUTED, WATER, PT, BULK = '#1f2937', '#6b7280', '#2f6fd6', '#8a8f98', '#c9ced6'

fig = plt.figure(figsize=(12, 4.6), dpi=200)
fig.text(0.03, 0.93, 'Water confined in a platinum double-walled nanotube', fontsize=19, fontweight='bold', color=INK)
fig.text(0.03, 0.865, 'Ordered at the wall, bulk-like along the channel', fontsize=13.5, color=MUTED)

# (1) structure
ax1 = fig.add_axes([0.02, 0.10, 0.27, 0.68])
img = plt.imread('figures/main/visual_abstract_tube.png')
ax1.imshow(img); ax1.axis('off')
fig.text(0.155, 0.075, 'DFT-faceted Pt-DWNT\n~4.5 nm channel, water + ions', ha='center', va='top', fontsize=11, color=INK)

def arrow(x0, x1, y=0.45):
    fig.patches.append(FancyArrowPatch((x0, y), (x1, y), transform=fig.transFigure, arrowstyle='-|>',
                                       mutation_scale=22, lw=2.2, color=BULK))
arrow(0.295, 0.345)

# (2) structure: radial density with the contact layer
ax2 = fig.add_axes([0.385, 0.22, 0.24, 0.52])
d = np.loadtxt('data/swm4ndp/rho_r_H2O.dat')
rho = d[:, 1] / 0.0334                                   # relative to bulk water (0.0334 A^-3)
ax2.axvspan(17.6, 20.0, color=WATER, alpha=0.12, lw=0)
ax2.plot(d[:, 0], rho, color=WATER, lw=2.2)
ax2.axhline(1, color=MUTED, lw=1, ls=(0, (4, 3)))
ax2.set_xlim(0, 22); ax2.set_ylim(0, 1.9)
ax2.set_xlabel('distance from tube axis, r (Å)', fontsize=10.5, color=INK)
ax2.set_ylabel(r'$\rho(r)\,/\,\rho_{\mathrm{bulk}}$', fontsize=11, color=INK)
ax2.text(18.8, 1.72, 'contact layer\n1.6 × bulk', ha='center', va='center', fontsize=10, color=WATER, fontweight='bold')
ax2.text(6, 1.12, 'unstructured core', ha='center', fontsize=9.5, color=MUTED)
for s in ('top', 'right'): ax2.spines[s].set_visible(False)
ax2.tick_params(labelsize=9.5, colors=INK)
fig.text(0.505, 0.075, 'Contact layer in registry\nwith the Pt lattice', ha='center', va='top', fontsize=11, color=INK)

arrow(0.645, 0.695)

# (3) transport: confined vs bulk diffusion
ax3 = fig.add_axes([0.745, 0.22, 0.23, 0.52])
models = ['TIP4P/2005', 'SWM4-NDP']
conf = [23.5, 11.6]; conf_e = [0.3, 0.3]; bulk = [23.6, 11.4]; bulk_e = [0.0, 0.3]
x = np.arange(2); w = 0.36
ax3.bar(x - w / 2, conf, w, yerr=conf_e, color=WATER, capsize=3, label='confined ($D_z$)')
ax3.bar(x + w / 2, bulk, w, yerr=bulk_e, color=BULK, capsize=3, label='bulk')
for xi, c, b in zip(x, conf, bulk):
    ax3.text(xi, max(c, b) + 2.0, f'ratio {c / b:.2f}', ha='center', fontsize=10, color=INK, fontweight='bold')
ax3.set_xticks(x); ax3.set_xticklabels(models, fontsize=10.5, color=INK)
ax3.set_ylabel(r'$D$ ($10^{-10}$ m$^2$ s$^{-1}$)', fontsize=10.5, color=INK)
ax3.set_ylim(0, 31); ax3.tick_params(labelsize=9.5, colors=INK)
ax3.legend(frameon=False, fontsize=9.5, loc='upper right', ncol=2, bbox_to_anchor=(1.02, 1.12))
for s in ('top', 'right'): ax3.spines[s].set_visible(False)
fig.text(0.86, 0.075, 'Axial diffusion equal to bulk\nin two water models', ha='center', va='top', fontsize=11, color=INK)

fig.savefig('figures/visual_abstract.png', dpi=200, facecolor='white')
print('ok')
