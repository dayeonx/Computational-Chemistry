"""
Plot calculated vs experimental frequencies, the three normal modes of H2O as arrows, and H(T) - H(0) and S(T).
Input : results/frequencies.txt, results/H2O_opt.traj, results/H2O_vib.json, results/thermo_vs_T.txt, results/thermo.txt
Output: images/frequencies.png, images/h2o_modes.png, images/thermo_vs_T.png
"""
import json
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase.io import read
from vib_tools import MOLECULES, SCALE, EXP_THERMO

COLORS = {'HCl': 'C0', 'H2O': 'C3', 'CH4': 'C2'}
NAMES = {'HCl': 'HCl', 'H2O': 'H$_2$O', 'CH4': 'CH$_4$'}

rows = []
for line in open('results/frequencies.txt').read().splitlines()[1:]:
    m = re.match(r'(\S+)\s+(.+?x\d)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)$', line)
    if m:
        rows.append(dict(mol=m.group(1), mode=m.group(2), calc=float(m.group(3)), scaled=float(m.group(4)),
                         exp=float(m.group(5)), err=float(m.group(6)), serr=float(m.group(7))))

fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.8), gridspec_kw=dict(width_ratios=[1, 1.4]))
for mol in MOLECULES:
    r = [x for x in rows if x['mol'] == mol]
    a1.plot([x['exp'] for x in r], [x['calc'] for x in r], 'o', c=COLORS[mol], label=f'{NAMES[mol]} harmonic')
    a1.plot([x['exp'] for x in r], [x['scaled'] for x in r], 's', mfc='none', c=COLORS[mol],
            label=f'{NAMES[mol]} x {SCALE}')
lim = [1200, 4000]
a1.plot(lim, lim, 'k--', lw=1, label='calc = exp')
a1.set_xlim(lim)
a1.set_ylim(lim)
a1.set_xlabel('Experimental fundamental (cm$^{-1}$)')
a1.set_ylabel('B3LYP/cc-pVTZ (cm$^{-1}$)')
a1.legend(fontsize=7.5)
a1.set_aspect('equal')
labels = [f'{NAMES[x["mol"]]} {x["mode"].rsplit(" x", 1)[0]}' for x in rows]
y = np.arange(len(rows))
a2.barh(y - 0.2, [x['err'] for x in rows], 0.4, color='C1', label='harmonic')
a2.barh(y + 0.2, [x['serr'] for x in rows], 0.4, color='C0', label=f'harmonic x {SCALE}')
a2.axvline(0, c='k', lw=0.8)
a2.set_yticks(y)
a2.set_yticklabels(labels, fontsize=8)
a2.invert_yaxis()
a2.set_xlabel('Error vs experiment (%)')
a2.legend(fontsize=8)
fig.tight_layout()
fig.savefig('images/frequencies.png', dpi=200)

h2o = read('results/H2O_opt.traj', index=-1)
vib = json.load(open('results/H2O_vib.json'))
names = ['bend', 'symmetric stretch', 'asymmetric stretch']
fig, ax = plt.subplots(1, 3, figsize=(11, 3.8))
pos = h2o.positions[:, 1:]
for a, mode, cm, title in zip(ax, vib['mode_vectors'], vib['modes_cm'], names):
    d = np.array(mode)[:, 1:]
    d = d / np.abs(d).max() * 0.5
    for p, q, el in zip(pos, d, h2o.get_chemical_symbols()):
        a.plot(*p, 'o', ms=22 if el == 'O' else 14, c='#e03c31' if el == 'O' else '#dddddd', mec='k', zorder=2)
        a.annotate('', p + q, p, arrowprops=dict(arrowstyle='-|>', lw=1.6, color='#191919'), zorder=3)
    for k in (1, 2):
        a.plot(*zip(pos[0], pos[k]), c='#888888', lw=3, zorder=1)
    a.set_title(f'{title}\n{cm:.0f} cm$^{{-1}}$ (x {SCALE}: {cm * SCALE:.0f})', fontsize=9)
    a.set_xlim(-1.4, 1.4)
    a.set_ylim(-1.1, 1.0)
    a.set_aspect('equal')
    a.axis('off')
fig.suptitle('Normal modes of H$_2$O (B3LYP/cc-pVTZ); arrows show the displacement of each atom')
fig.tight_layout()
fig.savefig('images/h2o_modes.png', dpi=200)

T = np.loadtxt('results/thermo_vs_T.txt')
fig, (b1, b2) = plt.subplots(1, 2, figsize=(11, 4))
for i, mol in enumerate(MOLECULES):
    b1.plot(T[:, 0], T[:, 1 + 2 * i], c=COLORS[mol], label=NAMES[mol])
    b2.plot(T[:, 0], T[:, 2 + 2 * i], c=COLORS[mol], label=NAMES[mol])
    b1.plot(298.15, EXP_THERMO[mol]['dH'], 'x', c=COLORS[mol], ms=8, mew=2)
    b2.plot(298.15, EXP_THERMO[mol]['S'], 'x', c=COLORS[mol], ms=8, mew=2)
b1.plot([], [], 'kx', label='experiment, 298 K')
b2.plot([], [], 'kx', label='experiment, 298 K')
b1.plot(T[:, 0], 3.5 * 8.314462618e-3 * T[:, 0], 'k:', lw=1, label='translation + rotation + pV only (7/2 RT, linear)')
b1.set_xlabel('Temperature (K)')
b1.set_ylabel('H(T) - H(0) (kJ/mol)')
b2.set_xlabel('Temperature (K)')
b2.set_ylabel('S(T), 1 atm (J/mol K)')
b1.legend(fontsize=7.5)
b2.legend(fontsize=7.5)
fig.suptitle('Ideal-gas thermochemistry from the harmonic frequencies')
fig.tight_layout()
fig.savefig('images/thermo_vs_T.png', dpi=200)
