"""
Plot the 2D energy map over the two O-H lengths with the minimum and the stretch directions, and the one-bond stretch
compared with the harmonic curve and the OH + H dissociation limit.
Input : results/scan_2d.npz, results/scan_1d.txt, results/analysis.json
Output: images/pes_2d.png, images/pes_1d.png
"""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.interpolate import RectBivariateSpline

d = np.load('results/scan_2d.npz')
a = json.load(open('results/analysis.json'))
r_eq, e_eq = float(d['r_eq']), float(d['e_eq'])
r, grid = d['r_wide'], d['E_wide'] - e_eq

spline = RectBivariateSpline(r, r, grid)
rr = np.linspace(r[0], r[-1], 300)
z = spline(rr, rr)
levels = np.arange(0, 8.01, 0.5)
fig, ax = plt.subplots(figsize=(6.4, 5.4))
cf = ax.contourf(rr, rr, z.T, levels=levels, cmap='viridis', extend='max')
ax.contour(rr, rr, z.T, levels=levels, colors='k', linewidths=0.4)
g1, g2 = np.meshgrid(r, r, indexing='ij')
ax.scatter(g1, g2, s=6, c='w', alpha=0.6, label='computed points')
ax.plot(r_eq, r_eq, '*', c='r', ms=13, label=f'minimum ({r_eq:.3f} Å, {r_eq:.3f} Å)')
for v, name, c in [((1, 1), 'symmetric stretch', 'orange'), ((1, -1), 'asymmetric stretch', 'deeppink')]:
    v = 0.2 * np.array(v) / np.sqrt(2)
    ax.annotate('', xy=(r_eq + v[0], r_eq + v[1]), xytext=(r_eq - v[0], r_eq - v[1]),
                arrowprops=dict(arrowstyle='<->', color=c, lw=2))
    ax.text(r_eq + v[0] + 0.03, r_eq + v[1], name, color=c, fontsize=9, va='center', fontweight='bold')
ax.set_xlabel('r(O–H$_1$) (Å)')
ax.set_ylabel('r(O–H$_2$) (Å)')
ax.set_aspect('equal')
ax.set_title(f'H$_2$O, B3LYP/cc-pVDZ, ∠HOH fixed at {float(d["theta"]):.1f}°')
ax.legend(fontsize=8, loc='upper right')
fig.colorbar(cf, ax=ax, label='E − E$_{min}$ (eV)')
fig.tight_layout()
fig.savefig('images/pes_2d.png', dpi=200)

s = np.loadtxt('results/scan_1d.txt')
x = np.linspace(0.7, 3.5, 300)
fig, ax = plt.subplots(figsize=(7, 4.4))
ax.plot(s[:, 0], s[:, 2], 'o-', c='C0', ms=4, label='B3LYP (closed shell), one O–H stretched')
ax.plot(x, 0.5 * a['f11'] * (x - r_eq) ** 2, '--', c='C1', label=f'harmonic: ½ f (r − r$_e$)², f = {a["f11"]:.1f} eV/Å$^2$')
ax.axhline(a['De'], c='C3', ls=':', label=f'OH + H (open shell), D$_e$ = {a["De"]:.2f} eV')
ax.axhline(0, c='k', lw=0.6)
ax.set_xlim(0.7, 3.5)
ax.set_ylim(-0.3, 9)
ax.set_xlabel('r(O–H$_1$) (Å)')
ax.set_ylabel('E − E$_{min}$ (eV)')
ax.legend(fontsize=8.5, loc='lower right')
fig.tight_layout()
fig.savefig('images/pes_1d.png', dpi=200)
