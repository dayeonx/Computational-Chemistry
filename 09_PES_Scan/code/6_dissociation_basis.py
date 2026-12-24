"""
Check how much of the H-OH dissociation energy error comes from the basis set: single points of H2O, OH and H with
cc-pVTZ and cc-pVQZ at the cc-pVDZ geometries, with the cc-pVDZ zero-point energies.
Input : results/H2O_opt.traj, results/OH_opt.traj, results/reference.json
Output: results/dissociation_basis.txt, results/dissociation_basis.json
"""
import json
from ase import Atoms, units
from ase.io import read
from pes_tools import WORK, BASIS, EXP_D0_CM, b3lyp

ref = json.load(open('results/reference.json'))
species = {'H2O': (read('results/H2O_opt.traj', index=-1), 1), 'OH': (read('results/OH_opt.traj', index=-1), 2),
           'H': (Atoms('H'), 2)}
d0_exp = EXP_D0_CM * units.invcm
dzpe = ref['H2O']['zpe'] - ref['OH']['zpe']
out, lines = {}, ['basis     De_eV   D0_eV   D0_exp_eV  error_eV']
for basis in [BASIS, 'cc-pVTZ', 'cc-pVQZ']:
    e = {}
    for name, (atoms, mult) in species.items():
        if basis == BASIS:
            e[name] = ref[name]['E']
            continue
        atoms = atoms.copy()
        atoms.calc = b3lyp(f'{WORK}/{name}_{basis}/{name}', mult, basis)
        e[name] = atoms.get_potential_energy()
    de = e['OH'] + e['H'] - e['H2O']
    out[basis] = dict(energies=e, De=de, D0=de - dzpe)
    lines.append(f'{basis:<9} {de:<7.3f} {de - dzpe:<7.3f} {d0_exp:<10.3f} {de - dzpe - d0_exp:+.3f}')
json.dump(out, open('results/dissociation_basis.json', 'w'), indent=1)
open('results/dissociation_basis.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
