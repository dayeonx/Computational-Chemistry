"""
B3LYP single-point energies with cc-pVTZ and cc-pVQZ at the cc-pVDZ geometries of the seven molecules, two at a time.
Input : results/{molecule}_opt.traj, results/thermal_corrections.json
Output: results/electronic_energies.json, results/electronic_energies.txt
"""
import json
from multiprocessing import Pool
from ase.io import read
from rxn_tools import WORK, BASES, MOLECULES, b3lyp


def single_point(job):
    name, basis = job
    atoms = read(f'results/{name}_opt.traj', index=-1)
    atoms.calc = b3lyp(f'{WORK}/{name}_{basis}/{name}', basis)
    return name, basis, atoms.get_potential_energy()


if __name__ == '__main__':
    jobs = [(m, b) for b in BASES[:0:-1] for m in MOLECULES]
    with Pool(2) as pool:
        results = pool.map(single_point, jobs, chunksize=1)
    dz = json.load(open('results/thermal_corrections.json'))
    energies = {m: {'cc-pVDZ': dz[m]['E_dz']} for m in MOLECULES}
    for name, basis, e in results:
        energies[name][basis] = e
    json.dump(energies, open('results/electronic_energies.json', 'w'), indent=1)
    lines = ['molecule  ' + '  '.join(f'{b + "_eV":<16}' for b in BASES)]
    for name in MOLECULES:
        lines.append(f'{name:<9} ' + '  '.join(f'{energies[name][b]:<16.6f}' for b in BASES))
    open('results/electronic_energies.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
