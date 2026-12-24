"""
Methane with B3LYP/cc-pVDZ: BFGS optimisation, MO energies and AO contributions, and xz-plane slices of the orbitals
(the molecule is turned so that C and two H lie in the xz plane).
Input : none
Output: results/CH4_opt.traj, results/mo_CH4.txt, results/orbital_slices_CH4.npz
"""
import numpy as np
from ase.build import molecule
from ase.optimize import BFGS
from mo_tools import WORK, b3lyp, read_mos, frontier, describe, write_cubes, xz_slice

BASIS = 'cc-pVDZ'
atoms = molecule('CH4')
atoms.rotate(-45, 'z')
atoms.calc = b3lyp(f'{WORK}/CH4_opt/CH4', BASIS)
BFGS(atoms, logfile=f'{WORK}/CH4_opt.log').run(fmax=0.01)
atoms.write('results/CH4_opt.traj')

label = f'{WORK}/CH4_sp/CH4'
atoms.calc = b3lyp(label, BASIS)
atoms.get_potential_energy()
mos = read_mos(label + '.nwo')
homo, lumo = frontier(mos)
d_ch = np.mean([atoms.get_distance(0, k) for k in range(1, 5)])
lines = [f'CH4 B3LYP/{BASIS}, C-H {d_ch:.4f} A, H-C-H {atoms.get_angle(1, 0, 2):.2f} deg, '
         f'HOMO = MO {homo + 1}, LUMO = MO {lumo + 1}',
         'MO   occ  energy_eV   main AO contributions (share of squared printed coefficients)']
for mo in mos[:lumo + 4]:
    tag = ' HOMO' if mo['index'] == homo + 1 else (' LUMO' if mo['index'] == lumo + 1 else '')
    lines.append(f'{mo["index"]:<4} {mo["occ"]:<4.1f} {mo["energy"]:<11.3f} {describe(mo)}{tag}')
open('results/mo_CH4.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))

slices = {}
for k, cube in write_cubes(label, list(range(1, lumo + 2))).items():
    x, z, s = xz_slice(cube)
    slices[f'CH4_{k}'] = s
    slices['x'], slices['z'] = x, z
slices['CH4_atoms_xz'] = atoms.positions[:, [0, 2]]
slices['CH4_atoms_y'] = atoms.positions[:, 1]
np.savez_compressed('results/orbital_slices_CH4.npz', **slices)
