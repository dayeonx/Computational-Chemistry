"""
Production NVT run (40 ps, weak Langevin friction 1 ps^-1) in a box set to the mean NPT volume.
Input : results/npt_molecular.traj, results/npt_molecular.txt
Output: results/nvt_prod.traj, results/nvt_prod.txt
"""
import numpy as np
from ase import units
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.calculators.tip3p import TIP3P
from ase.md.langevin import Langevin
from water_tools import RC, T_TARGET, rigid_water, temperature, scale_molecules, density

NSTEPS, DT, EVERY, TRAJ_EVERY = 20000, 2.0, 10, 100

npt = np.loadtxt('results/npt_molecular.txt')
v_mean = npt[len(npt) // 2:, 3].mean()
water = read('results/npt_molecular.traj', index=-1)
water.set_constraint(rigid_water(water))
water.calc = TIP3P(rc=RC)
scale_molecules(water, (v_mean / water.get_volume()) ** (1 / 3))
print(f'box set to mean NPT volume {v_mean:.1f} A3, density {density(water):.4f} g/cm3')

md = Langevin(water, DT * units.fs, temperature_K=T_TARGET, friction=1 / (1000 * units.fs),
              rng=np.random.RandomState(5))
traj = Trajectory('results/nvt_prod.traj', 'w', water)
rows = []


def record():
    rows.append((md.nsteps * DT / 1000, temperature(water), water.get_potential_energy() / (len(water) // 3)))
    if md.nsteps % TRAJ_EVERY == 0:
        traj.write(water)


md.attach(record, interval=EVERY)
md.run(NSTEPS)
traj.close()
rows = np.array(rows)
np.savetxt('results/nvt_prod.txt', rows, fmt='%.6f', header='time_ps  T_rigid_K  Epot_per_molecule_eV')
print(f'T = {rows[:, 1].mean():.1f} +- {rows[:, 1].std():.1f} K, Epot = {rows[:, 2].mean():.4f} eV/molecule')
