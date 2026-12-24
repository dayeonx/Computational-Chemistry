"""
Reference points for the scan with B3LYP/cc-pVDZ: optimise H2O and OH (doublet), compute their harmonic frequencies and
zero-point energies, and the energy of an H atom (doublet).
Input : none
Output: results/H2O_opt.traj, results/reference.json, results/reference.txt
"""
import json
from multiprocessing import Pool
import numpy as np
from ase import Atoms, units
from ase.build import molecule
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from pes_tools import WORK, b3lyp, projected_frequencies


def optimise_and_vibrate(job):
    name, mult, nmodes = job
    atoms = molecule(name)
    atoms.calc = b3lyp(f'{WORK}/{name}_opt/{name}', mult)
    BFGS(atoms, logfile=f'{WORK}/{name}_opt.log', trajectory=f'results/{name}_opt.traj').run(fmax=0.002)
    e = atoms.get_potential_energy()
    vib = Vibrations(atoms, name=f'{WORK}/{name}_vib_cache', delta=0.01, nfree=2)
    vib.run()
    vib.read()
    cm = projected_frequencies(atoms, vib.H)[-nmodes:]
    return name, dict(E=e, freqs_cm=cm.tolist(), zpe=0.5 * cm.sum() * units.invcm,
                      r=atoms.get_distance(0, 1), angle=atoms.get_angle(1, 0, 2) if len(atoms) == 3 else None)


def hydrogen_atom(_):
    atoms = Atoms('H')
    atoms.calc = b3lyp(f'{WORK}/H_atom/H', 2)
    return 'H', dict(E=atoms.get_potential_energy())


if __name__ == '__main__':
    with Pool(1) as pool:
        mol = pool.map(optimise_and_vibrate, [('H2O', 1, 3), ('OH', 2, 1)], chunksize=1)
    ref = dict(mol)
    ref.update(dict([hydrogen_atom(None)]))
    json.dump(ref, open('results/reference.json', 'w'), indent=1)
    h2o, oh = ref['H2O'], ref['OH']
    lines = [f'H2O  E = {h2o["E"]:.6f} eV  r(O-H) = {h2o["r"]:.4f} A  angle = {h2o["angle"]:.2f} deg  '
             f'freqs = {" ".join(f"{f:.1f}" for f in h2o["freqs_cm"])} cm-1  ZPE = {h2o["zpe"]:.4f} eV',
             f'OH   E = {oh["E"]:.6f} eV  r(O-H) = {oh["r"]:.4f} A  freq = {oh["freqs_cm"][0]:.1f} cm-1  '
             f'ZPE = {oh["zpe"]:.4f} eV',
             f'H    E = {ref["H"]["E"]:.6f} eV']
    open('results/reference.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
