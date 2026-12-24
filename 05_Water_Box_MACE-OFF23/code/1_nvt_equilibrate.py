"""
Build a box of 64 water molecules (0.9982 g/cm3) and equilibrate it with MACE-OFF23 and a Langevin thermostat
at 300 K (5 ps, dt = 0.5 fs).
Input : none
Output: results/box_init.traj, results/nvt_eq.traj, results/nvt_eq.txt
"""
import numpy as np
from ase import units
from ase.io.trajectory import Trajectory
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from mace_tools import N_SIDE, T_TARGET, mace_calculator, build_box, temperature

NSTEPS, DT, EVERY, TRAJ_EVERY = 10000, 0.5, 20, 200

water = build_box(N_SIDE)
water.write('results/box_init.traj')
water.calc = mace_calculator()
rng = np.random.RandomState(4)
MaxwellBoltzmannDistribution(water, temperature_K=2 * T_TARGET, rng=rng)

md = Langevin(water, DT * units.fs, temperature_K=T_TARGET, friction=5 / (1000 * units.fs), rng=rng)
traj = Trajectory('results/nvt_eq.traj', 'w', water)
rows = []


def record():
    rows.append((md.nsteps * DT / 1000, temperature(water), water.get_potential_energy() / (len(water) // 3)))
    if md.nsteps % TRAJ_EVERY == 0:
        traj.write(water)


md.attach(record, interval=EVERY)
md.run(NSTEPS)
traj.close()
rows = np.array(rows)
np.savetxt('results/nvt_eq.txt', rows, fmt='%.6f', header='time_ps  T_K  Epot_per_molecule_eV')
last = rows[len(rows) // 2:]
print(f'last 2.5 ps: T = {last[:, 1].mean():.1f} +- {last[:, 1].std():.1f} K, Epot = {last[:, 2].mean():.4f} eV/molecule')
