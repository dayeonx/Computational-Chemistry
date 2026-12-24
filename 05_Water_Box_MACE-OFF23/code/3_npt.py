"""
NPT with MACE-OFF23 using ASE NPTBerendsen and the stress from MACE (300 K, 1 atm, 10 ps).
Input : results/nvt_eq.traj
Output: results/npt.traj, results/npt.txt
"""
import numpy as np
from ase import units
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.md.nptberendsen import NPTBerendsen
from mace_tools import T_TARGET, mace_calculator, temperature, density

DT, NSTEPS, EVERY, TRAJ_EVERY = 0.5, 20000, 20, 200

water = read('results/nvt_eq.traj', index=-1)
water.calc = mace_calculator()
md = NPTBerendsen(water, timestep=DT * units.fs, temperature_K=T_TARGET, taut=100 * units.fs,
                  pressure_au=1.01325 * units.bar, taup=1000 * units.fs,
                  compressibility_au=4.57e-5 / units.bar)
traj = Trajectory('results/npt.traj', 'w', water)
rows = []


def record():
    P = -np.trace(water.get_stress(voigt=False, include_ideal_gas=True)) / 3
    rows.append((md.nsteps * DT / 1000, temperature(water), P / units.bar, water.get_volume(), density(water)))
    if md.nsteps % TRAJ_EVERY == 0:
        traj.write(water)


md.attach(record, interval=EVERY)
md.run(NSTEPS)
traj.close()
rows = np.array(rows)
np.savetxt('results/npt.txt', rows, fmt='%.6f', header='time_ps  T_K  P_bar  V_A3  density_g_cm3')
last = rows[len(rows) // 2:]
print(f'last 5 ps: density = {last[:, 4].mean():.4f} +- {last[:, 4].std():.4f} g/cm3, T = {last[:, 1].mean():.1f} K, '
      f'P = {last[:, 2].mean():.0f} +- {last[:, 2].std():.0f} bar')
