"""
Plot the reaction enthalpy against the basis set with the experimental range, and the parts of dH(298 K)
(electronic energy, ZPE, thermal) for each reaction.
Input : results/reaction_energies.json
Output: images/reaction_vs_basis.png, images/reaction_parts.png
"""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from rxn_tools import BASES

data = json.load(open('results/reaction_energies.json'))
TITLES = {'CH4 + Cl2 -> CH3Cl + HCl': 'CH$_4$ + Cl$_2$ → CH$_3$Cl + HCl',
          'C2H4 + H2 -> C2H6': 'C$_2$H$_4$ + H$_2$ → C$_2$H$_6$'}
x = np.arange(len(BASES))

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for a, (reaction, d) in zip(ax, data.items()):
    de = [d['bases'][b]['dE'] for b in BASES]
    dh = [d['bases'][b]['dH'] for b in BASES]
    a.axhspan(d['exp'] - d['exp_err'], d['exp'] + d['exp_err'], color='k', alpha=0.12)
    a.axhline(d['exp'], c='k', ls='--', lw=1, label=f'experiment (NIST): {d["exp"]:.1f} ± {d["exp_err"]:.1f}')
    a.plot(x, de, 's--', c='C7', label='ΔE$_{elec}$ only')
    a.plot(x, dh, 'o-', c='C3', label='ΔH(298 K) = ΔE$_{elec}$ + ΔZPE + Δthermal')
    for xi, v in zip(x, dh):
        a.annotate(f'{v:.1f}', (xi, v), textcoords='offset points', xytext=(0, 7), ha='center', fontsize=8, c='C3')
    a.set_xticks(x)
    a.set_xticklabels(BASES)
    a.set_title(TITLES[reaction])
    a.set_ylabel('Reaction energy (kcal/mol)')
    a.legend(fontsize=7.5)
fig.suptitle('B3LYP reaction enthalpy vs basis set (geometry, ZPE and thermal correction from cc-pVDZ)')
fig.tight_layout()
fig.savefig('images/reaction_vs_basis.png', dpi=200)

fig, ax = plt.subplots(figsize=(8, 4.2))
names = list(data)
parts = [('ΔE$_{elec}$ (cc-pVQZ)', [data[r]['bases']['cc-pVQZ']['dE'] for r in names], 'C7'),
         ('ΔZPE', [data[r]['dZPE'] for r in names], 'C0'),
         ('Δthermal (0 → 298 K)', [data[r]['dThermal'] for r in names], 'C2')]
y = np.arange(len(names))
w = 0.25
for k, (label, vals, c) in enumerate(parts):
    bars = ax.barh(y + (k - 1) * w, vals, w, color=c, label=label)
    for b, v in zip(bars, vals):
        ax.text(v + (0.5 if v >= 0 else -0.5), b.get_y() + w / 2, f'{v:+.2f}', va='center',
                ha='left' if v >= 0 else 'right', fontsize=8)
ax.axvline(0, c='k', lw=0.8)
ax.set_yticks(y)
ax.set_yticklabels([TITLES[r] for r in names])
ax.invert_yaxis()
ax.set_xlabel('Contribution to ΔH(298 K) (kcal/mol)')
ax.set_xlim(min(parts[0][1]) * 1.25, 14)
ax.legend(fontsize=8, loc='lower left')
fig.tight_layout()
fig.savefig('images/reaction_parts.png', dpi=200)
