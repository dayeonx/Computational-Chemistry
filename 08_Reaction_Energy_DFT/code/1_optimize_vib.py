"""
Optimise the seven molecules with B3LYP/cc-pVDZ (BFGS, fmax = 0.002 eV/A), compute harmonic frequencies (ASE Vibrations,
+-0.01 A, translations and rotations projected out) and the ideal-gas ZPE and H(298 K) - E correction; two molecules
at a time.
Input : none
Output: results/{molecule}_opt.traj, results/thermal_corrections.json, results/thermal_corrections.txt
"""
import json
from multiprocessing import Pool
from ase import units
from ase.build import molecule
from ase.optimize import BFGS
from ase.thermochemistry import IdealGasThermo
from ase.vibrations import Vibrations
from rxn_tools import WORK, EV_KCAL, MOLECULES, b3lyp, projected_frequencies

T0 = 298.15


def run(name):
    geometry, sigma = MOLECULES[name]
    atoms = molecule(name)
    atoms.calc = b3lyp(f'{WORK}/{name}_dz/{name}', 'cc-pVDZ')
    BFGS(atoms, logfile=f'{WORK}/{name}_opt.log', trajectory=f'results/{name}_opt.traj').run(fmax=0.002)
    energy = atoms.get_potential_energy()
    vib = Vibrations(atoms, name=f'{WORK}/{name}_vib_cache', delta=0.01, nfree=2)
    vib.run()
    vib.read()
    nmodes = 3 * len(atoms) - (5 if geometry == 'linear' else 6)
    cm = projected_frequencies(atoms, vib.H)[-nmodes:]
    thermo = IdealGasThermo(vib_energies=cm * units.invcm, geometry=geometry, potentialenergy=0.0, atoms=atoms,
                            symmetrynumber=sigma, spin=0)
    zpe = thermo.get_ZPE_correction()
    h_corr = thermo.get_enthalpy(T0, verbose=False)
    return name, dict(E_dz=energy, freqs_cm=cm.tolist(), zpe=zpe, h_corr=h_corr, thermal=h_corr - zpe)


if __name__ == '__main__':
    with Pool(2) as pool:
        data = dict(pool.map(run, list(MOLECULES), chunksize=1))
    json.dump(data, open('results/thermal_corrections.json', 'w'), indent=1)
    lines = ['molecule  E(cc-pVDZ)_eV     ZPE_kcal/mol  H(298)-H(0)_kcal/mol  H(298)-E_kcal/mol  frequencies_cm-1']
    for name, d in data.items():
        lines.append(f'{name:<9} {d["E_dz"]:<17.6f} {d["zpe"] * EV_KCAL:<13.3f} {d["thermal"] * EV_KCAL:<21.3f} '
                     f'{d["h_corr"] * EV_KCAL:<18.3f} ' + ' '.join(f'{f:.0f}' for f in d['freqs_cm']))
    open('results/thermal_corrections.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
