"""
Take the last annealing snapshot, gather the molecules into one cluster, relax it with BFGS
and identify the isomer from the number of hydrogen bonds.
Input : results/sa_seed{n}.traj
Output: results/relaxed_seed{n}.traj, results/best_hexamer.traj, results/sa_summary.txt
"""
from ase.io import read
from ase.optimize import BFGS
from ase.calculators.tip3p import TIP3P
from hexamer_tools import SEEDS, ISOMERS, rigid_water, unwrap_cluster, hydrogen_bonds, n_clusters

lines = ['seed  clusters  E_SA(eV)  E_BFGS rc4.5(eV)  E_BFGS rc12(eV)  H-bonds  isomer']
best = None
for seed in SEEDS:
    last = read(f'results/sa_seed{seed}.traj', index=-1)
    e_sa = last.get_potential_energy()
    ncl = n_clusters(last)

    cluster = unwrap_cluster(last)
    cluster.set_constraint(rigid_water(cluster))
    cluster.calc = TIP3P(rc=4.5)
    BFGS(cluster, logfile=None).run(fmax=1e-4, steps=5000)
    e45 = cluster.get_potential_energy()
    cluster.write(f'results/relaxed_seed{seed}.traj')

    big = cluster.copy()
    big.set_constraint(rigid_water(big))
    big.calc = TIP3P(rc=12.0)
    BFGS(big, logfile=None).run(fmax=1e-4, steps=5000)
    e12 = big.get_potential_energy()

    nhb = len(hydrogen_bonds(cluster))
    name = ISOMERS.get(nhb, 'other') if ncl == 1 else f'{ncl} clusters'
    lines.append(f'{seed:<5} {ncl:<9} {e_sa:<9.4f} {e45:<17.4f} {e12:<16.4f} {nhb:<8} {name}')
    if best is None or e45 < best[0]:
        best = (e45, seed, cluster)

best[2].write('results/best_hexamer.traj')
lines.append(f'lowest: seed {best[1]}, E = {best[0]:.4f} eV (reference: book, -2.03 eV after BFGS)')
open('results/sa_summary.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
