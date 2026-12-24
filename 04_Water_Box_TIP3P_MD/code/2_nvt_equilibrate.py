"""
NVT pre-equilibration of the water box with a Langevin thermostat at 300 K (10 ps, dt = 2 fs).
Input : results/box_init.traj
Output: results/nvt_eq.traj, results/nvt_eq.txt
"""
import numpy as np
from ase import units
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.calculators.tip3p import TIP3P
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from water_tools import RC, T_TARGET, rigid_water, temperature

NSTEPS, DT, EVERY, TRAJ_EVERY = 5000, 2.0, 10, 50

water = read('results/box_init.traj')
water.set_constraint(rigid_water(water))
water.calc = TIP3P(rc=RC)
rng = np.random.RandomState(4)
MaxwellBoltzmannDistribution(water, temperature_K=2 * T_TARGET, rng=rng)

md = Langevin(water, DT * units.fs, temperature_K=T_TARGET, friction=5 / (1000 * units.fs), rng=rng)
traj = Trajectory('results/nvt_eq.traj', 'w', water)
rows = []


def record():
    rows.append((md.nsteps * DT / 1000, temperature(water),
                 2 * water.get_kinetic_energy() / (3 * len(water) * units.kB),
                 water.get_potential_energy() / (len(water) // 3)))
    if md.nsteps % TRAJ_EVERY == 0:
        traj.write(water)


md.attach(record, interval=EVERY)
md.run(NSTEPS)
traj.close()
np.savetxt('results/nvt_eq.txt', np.array(rows), fmt='%.6f',
           header='time_ps  T_rigid_K  T_ase_gui_K  Epot_per_molecule_eV')
last = np.array(rows)[len(rows) // 2:]
print(f'last 5 ps: T = {last[:, 1].mean():.1f} +- {last[:, 1].std():.1f} K, '
      f'Epot = {last[:, 3].mean():.4f} eV/molecule')
