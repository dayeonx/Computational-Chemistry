"""
Analyze the hydrogen bond of the optimized dimer and plot the BFGS energy.
Input : results/BFGS.traj, results/water_monomer.traj
Output: results/hbond_summary.txt, images/bfgs_energy.png
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase import units
from ase.io import read
from ase.calculators.tip3p import TIP3P

traj = read('results/BFGS.traj', ':')
dimer = traj[-1]
E_dimer = dimer.get_potential_energy()

monomer = read('results/water_monomer.traj')
monomer.calc = TIP3P(rc=4.5)
E_mono = monomer.get_potential_energy()

cand = [(dimer.get_distance(h, 3), 0, h, 3) for h in (1, 2)] + \
       [(dimer.get_distance(h, 0), 3, h, 0) for h in (4, 5)]
d_HO, Od, Hd, Oa = min(cand)
d_OO = dimer.get_distance(Od, Oa)
angle_OHO = dimer.get_angle(Od, Hd, Oa)

def normal(atoms, o):
    p = atoms.positions
    n = np.cross(p[o + 1] - p[o], p[o + 2] - p[o])
    return n / np.linalg.norm(n)

plane = np.degrees(np.arccos(abs(np.dot(normal(dimer, 0), normal(dimer, 3)))))
dE = (E_dimer - 2 * E_mono) / (units.kcal / units.mol)

lines = [f'H-bond distance O...H : {d_HO:.3f} A',
         f'O-O distance          : {d_OO:.3f} A',
         f'O-H...O angle         : {angle_OHO:.1f} deg',
         f'angle between planes  : {plane:.1f} deg',
         f'H-bond energy         : {dE:.2f} kcal/mol (exp. 1.9)']
open('results/hbond_summary.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))

E = [a.get_potential_energy() for a in traj]
steps = range(len(E))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
ax1.plot(steps, E, 'o-', ms=4)
ax1.set_title('All steps')
ax2.plot(steps[1:], E[1:], 'o-', ms=4)
ax2.axhline(E[-1], color='gray', ls='--', lw=1)
ax2.set_title(f'Step 1 onward (final {E[-1]:.4f} eV)')
for ax in (ax1, ax2):
    ax.set_xlabel('BFGS step')
    ax.set_ylabel('Energy (eV)')
fig.suptitle('TIP3P water dimer optimization')
fig.tight_layout()
fig.savefig('images/bfgs_energy.png', dpi=200)
