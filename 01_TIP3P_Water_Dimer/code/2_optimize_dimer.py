"""
Optimize the water dimer with TIP3P + BFGS, keeping each molecule rigid.
Input : results/dimer_initial.traj
Output: results/BFGS.traj, results/BFGS.log, results/dimer_optimized.traj
"""
from ase.io import read
from ase.constraints import FixBondLengths
from ase.calculators.tip3p import TIP3P
from ase.optimize import BFGS

dimer = read('results/dimer_initial.traj')
pairs = [(3 * i + j, 3 * i + (j + 1) % 3) for i in range(2) for j in range(3)]
dimer.set_constraint(FixBondLengths(pairs))
dimer.calc = TIP3P(rc=4.5)

opt = BFGS(dimer, trajectory='results/BFGS.traj', logfile='results/BFGS.log')
opt.run(fmax=1e-4)
dimer.write('results/dimer_optimized.traj')

print(f'BFGS steps  : {opt.get_number_of_steps()}')
print(f'final energy: {dimer.get_potential_energy():.5f} eV')
