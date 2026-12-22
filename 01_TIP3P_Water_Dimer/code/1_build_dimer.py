"""
Build a TIP3P water monomer and an initial water dimer geometry.
Output: results/water_monomer.traj, results/dimer_initial.traj
"""
import numpy as np
from ase import Atoms
from ase.calculators.tip3p import rOH, angleHOH

t = np.radians(angleHOH)
water = Atoms('OH2', positions=[(0, 0, 0),
                                (rOH, 0, 0),
                                (rOH * np.cos(t), rOH * np.sin(t), 0)])
water.write('results/water_monomer.traj')

print(f'O-H length : {water.get_distance(0, 1):.4f} A')
print(f'H-O-H angle: {water.get_angle(1, 0, 2):.2f} deg')

water2 = water.copy()
water2.positions[:, 2] += 2.0
water2.rotate(-90, 'x', center=(0, 0, 0))

dimer = water + water2
dimer.write('results/dimer_initial.traj')
print(f'initial O-O: {dimer.get_distance(0, 3):.3f} A')
