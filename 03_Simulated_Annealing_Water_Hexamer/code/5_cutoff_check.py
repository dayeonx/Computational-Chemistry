"""
Check how the TIP3P cutoff changes the result: relax each cluster with rc = 12 A, then relax it again with rc = 4.5 A.
Input : results/relaxed_seed{n}.traj
Output: results/cutoff_seed{n}.traj (frame 0: rc 12, frame 1: back to rc 4.5), results/cutoff_check.txt
"""
from ase.io import read, write
from ase.optimize import BFGS
from ase.calculators.tip3p import TIP3P
from hexamer_tools import SEEDS, rigid_water, hydrogen_bonds, n_clusters


def relax(atoms, rc):
    atoms = atoms.copy()
    atoms.set_constraint(rigid_water(atoms))
    atoms.calc = TIP3P(rc=rc)
    BFGS(atoms, logfile=None).run(fmax=1e-4, steps=5000)
    return atoms


def describe(atoms):
    return f'{atoms.get_potential_energy():<10.4f} {n_clusters(atoms):<3} {len(hydrogen_bonds(atoms)):<4}'


lines = ['seed  | rc 4.5: E(eV)  cl  Hb   | rc 12: E(eV)  cl  Hb   | rc 12 -> 4.5: E(eV)  cl  Hb']
for seed in SEEDS:
    first = read(f'results/relaxed_seed{seed}.traj')
    first.calc = TIP3P(rc=4.5)
    long = relax(first, 12.0)
    back = relax(long, 4.5)
    write(f'results/cutoff_seed{seed}.traj', [long, back])
    lines.append(f'{seed:<5} | {describe(first)}     | {describe(long)}    | {describe(back)}')

open('results/cutoff_check.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
