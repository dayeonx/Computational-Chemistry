"""
Harmonic vibrations of the optimised HCl, H2O and CH4 with ASE Vibrations (central differences, +-0.01 A), two molecules
at a time. Translations and rotations are projected out of the mass-weighted Hessian before it is diagonalised;
frequencies are compared with experiment, and every mode is written as a short trajectory for ase gui.
Input : results/{molecule}_opt.traj
Output: results/{molecule}_vib.json, results/frequencies.txt, results/{molecule}_mode{n}.traj
"""
import json
from multiprocessing import Pool
import numpy as np
from ase import units
from ase.io import read, write
from ase.vibrations import Vibrations
from vib_tools import WORK, MOLECULES, SCALE, EXP_MODES, b3lyp


def vibrate(name):
    atoms = read(f'results/{name}_opt.traj', index=-1)
    atoms.calc = b3lyp(f'{WORK}/{name}_vib/{name}')
    vib = Vibrations(atoms, name=f'{WORK}/{name}_vib_cache', delta=0.01, nfree=2)
    vib.run()
    raw = vib.get_frequencies()
    vib.read()
    freqs, modes = projected_modes(atoms, vib.H)
    return name, raw, freqs, modes


def projected_modes(atoms, hessian):
    m = np.repeat(atoms.get_masses(), 3)
    hm = hessian / np.sqrt(np.outer(m, m))
    r = atoms.get_positions() - atoms.get_center_of_mass()
    rigid = []
    for axis in np.eye(3):
        rigid.append(np.tile(axis, len(atoms)))
        rigid.append(np.cross(axis, r).ravel())
    rigid = np.array(rigid) * np.sqrt(m)
    u, sv, _ = np.linalg.svd(rigid.T, full_matrices=False)
    u = u[:, sv > 1e-6 * sv.max()]
    proj = np.eye(len(m)) - u @ u.T
    w, v = np.linalg.eigh(proj @ hm @ proj)
    s = units._hbar * 1e10 / np.sqrt(units._e * units._amu)
    cm = np.sign(w) * s * np.sqrt(np.abs(w)) / units.invcm
    modes = (v / np.sqrt(m)[:, None]).T.reshape(len(m), -1, 3)
    return cm, modes


def mode_frames(atoms, mode, amplitude=0.35, n=20):
    mode = mode / np.abs(mode).max()
    frames = []
    for k in range(n):
        a = atoms.copy()
        a.positions += amplitude * np.sin(2 * np.pi * k / n) * mode
        frames.append(a)
    return frames


if __name__ == '__main__':
    with Pool(2) as pool:
        results = pool.map(vibrate, MOLECULES[::-1], chunksize=1)
    lines = ['molecule  mode                      calc_cm-1  scaled_cm-1  exp_cm-1  error_%  scaled_error_%']
    for name, raw, freqs, modes in sorted(results, key=lambda r: MOLECULES.index(r[0])):
        atoms = read(f'results/{name}_opt.traj', index=-1)
        nmodes = 3 * len(atoms) - (5 if len(atoms) == 2 else 6)
        real = np.real(freqs[-nmodes:])
        json.dump(dict(raw_ase_cm=[[float(np.real(f)), float(np.imag(f))] for f in raw], modes_cm=real.tolist(),
                       mode_vectors=[m.tolist() for m in modes[-nmodes:]]), open(f'results/{name}_vib.json', 'w'))
        k = 0
        for label, exp, deg in EXP_MODES[name]:
            calc = real[k:k + deg].mean()
            lines.append(f'{name:<9} {label + f" x{deg}":<25} {calc:<10.1f} {calc * SCALE:<12.1f} {exp:<9} '
                         f'{(calc / exp - 1) * 100:<8.2f} {(calc * SCALE / exp - 1) * 100:.2f}')
            k += deg
        for j, m in enumerate(modes[-nmodes:]):
            write(f'results/{name}_mode{j + 1}.traj', mode_frames(atoms, m))
        lines.append(f'{name:<9} without projection (ASE): translation/rotation up to {np.abs(raw[:-nmodes]).max():.1f} cm-1, '
                     f'vibrations shift by at most {np.abs(np.real(raw[-nmodes:]) - real).max():.1f} cm-1')
    open('results/frequencies.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
