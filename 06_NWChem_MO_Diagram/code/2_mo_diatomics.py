"""
Single-point B3LYP/cc-pVTZ calculations at the cc-pVTZ geometries of H2, HF, HCl and HBr: MO energies, occupations and
AO contributions, and xz-plane slices of selected orbitals from NWChem dplot cube files.
Input : results/{molecule}_opt.traj
Output: results/mo_{molecule}.txt, results/orbital_slices_diatomics.npz
"""
import numpy as np
from ase.io import read
from mo_tools import WORK, b3lyp, read_mos, frontier, describe, write_cubes, xz_slice

MOLECULES = ['H2', 'HF', 'HCl', 'HBr']
BASIS = 'cc-pVTZ'
slices = {}
for name in MOLECULES:
    atoms = read(f'results/{name}_opt.traj', index=1)
    label = f'{WORK}/{name}_sp/{name}'
    atoms.calc = b3lyp(label, BASIS)
    atoms.get_potential_energy()
    mos = read_mos(label + '.nwo')
    homo, lumo = frontier(mos)
    lines = [f'{name} B3LYP/{BASIS}, bond {atoms.get_distance(0, 1):.4f} A, HOMO = MO {homo + 1}, LUMO = MO {lumo + 1}',
             'MO   occ  energy_eV   main AO contributions (share of squared printed coefficients)']
    for mo in mos[:lumo + 4]:
        tag = ' HOMO' if mo['index'] == homo + 1 else (' LUMO' if mo['index'] == lumo + 1 else '')
        lines.append(f'{mo["index"]:<4} {mo["occ"]:<4.1f} {mo["energy"]:<11.3f} {describe(mo)}{tag}')
    open(f'results/mo_{name}.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines) + '\n')
    picks = list(range(max(1, homo - 3), lumo + 2)) if name != 'H2' else [1, 2]
    cubes = write_cubes(label, picks)
    for k, cube in cubes.items():
        x, z, s = xz_slice(cube)
        slices[f'{name}_{k}'] = s
        slices['x'], slices['z'] = x, z
    slices[f'{name}_atoms_z'] = atoms.positions[:, 2]
np.savez_compressed('results/orbital_slices_diatomics.npz', **slices)
