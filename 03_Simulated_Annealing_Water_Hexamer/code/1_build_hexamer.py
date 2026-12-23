"""
Place six rigid TIP3P waters at random positions and orientations in a 15 A periodic box,
one starting structure per random seed.
Output: results/init_seed{1..5}.traj
"""
import numpy as np
from ase import Atoms
from ase.calculators.tip3p import rOH, angleHOH
from hexamer_tools import NMOL, BOX, SEEDS

t = np.radians(angleHOH)
water = Atoms('OH2', positions=[(0, 0, 0),
                                (rOH, 0, 0),
                                (rOH * np.cos(t), rOH * np.sin(t), 0)])

for seed in SEEDS:
    rng = np.random.RandomState(seed)
    centers = []
    while len(centers) < NMOL:
        c = rng.uniform(0, 7.0, 3)
        if all(np.linalg.norm(c - x) > 2.8 for x in centers):
            centers.append(c)

    hexamer = Atoms()
    for c in centers:
        w = water.copy()
        w.euler_rotate(*rng.uniform(0, 360, 3), center=(0, 0, 0))
        w.translate(c)
        hexamer += w

    hexamer.set_cell((BOX, BOX, BOX))
    hexamer.center()
    hexamer.set_pbc(True)
    hexamer.write(f'results/init_seed{seed}.traj')
    d = [hexamer.get_distance(3 * i, 3 * j) for i in range(NMOL) for j in range(i)]
    print(f'seed {seed}: min O-O = {min(d):.2f} A, max O-O = {max(d):.2f} A')
