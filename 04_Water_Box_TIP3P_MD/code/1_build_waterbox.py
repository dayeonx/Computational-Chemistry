"""
Build a cubic box of 216 TIP3P water molecules on a 6x6x6 lattice at the 20 C density (0.9982 g/cm3).
Input : none
Output: results/box_init.traj
"""
from water_tools import N_SIDE, build_box, density

box = build_box(N_SIDE)
box.write('results/box_init.traj')
print(f'{len(box) // 3} molecules, L = {box.cell[0, 0]:.3f} A, density = {density(box):.4f} g/cm3')
