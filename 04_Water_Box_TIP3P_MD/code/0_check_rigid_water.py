"""
Compare ASE FixBondLengths with the faster RigidWater constraint: same trajectory, time per MD step.
Input : none
Output: results/rigid_water_check.txt
"""
import time
import numpy as np
from ase import units
from ase.calculators.tip3p import TIP3P
from ase.constraints import FixBondLengths
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from water_tools import RC, N_SIDE, build_box, rigid_water


def ase_constraint(atoms):
    return FixBondLengths([(3 * i + j, 3 * i + (j + 1) % 3)
                           for i in range(len(atoms) // 3) for j in range(3)])


def run(n_side, rc, make_constraint, nsteps):
    water = build_box(n_side)
    water.set_constraint(make_constraint(water))
    water.calc = TIP3P(rc=rc)
    MaxwellBoltzmannDistribution(water, temperature_K=600, rng=np.random.RandomState(1))
    md = Langevin(water, 2 * units.fs, temperature_K=300, friction=5 / (1000 * units.fs),
                  rng=np.random.RandomState(2))
    start = time.time()
    md.run(nsteps)
    return water, (time.time() - start) / nsteps


lines = []
a, t_ase = run(3, 4.5, ase_constraint, 100)
b, t_new = run(3, 4.5, rigid_water, 100)
lines.append(f'27 molecules, 100 steps: max |r_ASE - r_RigidWater| = {np.abs(a.positions - b.positions).max():.1e} A, '
             f'max |p_ASE - p_RigidWater| = {np.abs(a.get_momenta() - b.get_momenta()).max():.1e}')
lines.append(f'27 molecules (rc 4.5 A): {t_ase * 1000:.0f} ms/step (ASE) vs {t_new * 1000:.0f} ms/step (RigidWater)')
_, t_ase = run(N_SIDE, RC, ase_constraint, 3)
_, t_new = run(N_SIDE, RC, rigid_water, 20)
lines.append(f'216 molecules (rc {RC} A): {t_ase * 1000:.0f} ms/step (ASE) vs {t_new * 1000:.0f} ms/step (RigidWater), '
             f'{t_ase / t_new:.0f}x faster')
open('results/rigid_water_check.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
