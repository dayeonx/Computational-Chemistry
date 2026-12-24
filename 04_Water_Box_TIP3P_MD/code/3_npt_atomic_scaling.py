"""
NPT with a pressure from uniform atomic scaling (O-H bonds stretched in the trial volumes), to see why it fails.
Input : results/nvt_eq.traj
Output: results/npt_atomic.traj, results/npt_atomic.txt
"""
import numpy as np
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.calculators.tip3p import TIP3P
from water_tools import RC, rigid_water, atomic_pressure, berendsen_npt

water = read('results/nvt_eq.traj', index=-1)
water.set_constraint(rigid_water(water))
water.calc = TIP3P(rc=RC)
traj = Trajectory('results/npt_atomic.traj', 'w', water)
rows = berendsen_npt(water, atomic_pressure, 2500, traj)
traj.close()
np.savetxt('results/npt_atomic.txt', rows, fmt='%.6f',
           header='time_ps  T_rigid_K  P_bar  V_A3  density_g_cm3')
print(f'density: {rows[0, 4]:.4f} -> {rows[-1, 4]:.4f} g/cm3 after {rows[-1, 0]:.1f} ps, '
      f'mean P = {rows[:, 2].mean():.0f} bar')
