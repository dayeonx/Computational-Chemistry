"""
NPT with Berendsen thermostat and barostat using the molecular pressure (only molecular centres are scaled), 20 ps.
Input : results/nvt_eq.traj
Output: results/npt_molecular.traj, results/npt_molecular.txt
"""
import numpy as np
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.calculators.tip3p import TIP3P
from water_tools import RC, rigid_water, molecular_pressure, berendsen_npt

water = read('results/nvt_eq.traj', index=-1)
water.set_constraint(rigid_water(water))
water.calc = TIP3P(rc=RC)
traj = Trajectory('results/npt_molecular.traj', 'w', water)
rows = berendsen_npt(water, molecular_pressure, 10000, traj)
traj.close()
np.savetxt('results/npt_molecular.txt', rows, fmt='%.6f',
           header='time_ps  T_rigid_K  P_bar  V_A3  density_g_cm3')
last = rows[len(rows) // 2:]
print(f'last 10 ps: density = {last[:, 4].mean():.4f} +- {last[:, 4].std():.4f} g/cm3, '
      f'T = {last[:, 1].mean():.1f} K, P = {last[:, 2].mean():.0f} +- {last[:, 2].std():.0f} bar')
