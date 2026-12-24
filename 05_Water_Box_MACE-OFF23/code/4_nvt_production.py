"""
Production NVT run with MACE-OFF23 (10 ps, Langevin friction 1 ps^-1) in a box set to the mean NPT volume;
velocities are saved every 4 fs for the vibrational spectrum.
Input : results/npt.traj, results/npt.txt
Output: results/nvt_prod.traj, results/nvt_prod.txt, results/velocities.npz
"""
import numpy as np
from ase import units
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.md.langevin import Langevin
from mace_tools import T_TARGET, mace_calculator, temperature, density, scale_molecules

DT, NSTEPS, EVERY, TRAJ_EVERY, VEL_EVERY_FS = 0.5, 20000, 20, 200, 4.0

npt = np.loadtxt('results/npt.txt')
v_mean = npt[len(npt) // 2:, 3].mean()
water = read('results/npt.traj', index=-1)
water.calc = mace_calculator()
scale_molecules(water, (v_mean / water.get_volume()) ** (1 / 3))
print(f'box set to mean NPT volume {v_mean:.1f} A3, density {density(water):.4f} g/cm3')

md = Langevin(water, DT * units.fs, temperature_K=T_TARGET, friction=1 / (1000 * units.fs),
              rng=np.random.RandomState(5))
traj = Trajectory('results/nvt_prod.traj', 'w', water)
rows, vel = [], []


def record():
    rows.append((md.nsteps * DT / 1000, temperature(water), water.get_potential_energy() / (len(water) // 3)))
    if md.nsteps % TRAJ_EVERY == 0:
        traj.write(water)


md.attach(record, interval=EVERY)
md.attach(lambda: vel.append(water.get_velocities() * units.fs), interval=int(round(VEL_EVERY_FS / DT)))
md.run(NSTEPS)
traj.close()
rows = np.array(rows)
np.savetxt('results/nvt_prod.txt', rows, fmt='%.6f', header='time_ps  T_K  Epot_per_molecule_eV')
np.savez_compressed('results/velocities.npz', v=np.array(vel, dtype=np.float32), dt_fs=VEL_EVERY_FS,
                    masses=water.get_masses())
print(f'T = {rows[:, 1].mean():.1f} +- {rows[:, 1].std():.1f} K, Epot = {rows[:, 2].mean():.4f} eV/molecule')
