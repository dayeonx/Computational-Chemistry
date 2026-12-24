"""
Shared helpers for the H2O potential energy surface: the NWChem B3LYP/cc-pVDZ calculator, an H2O geometry with chosen
O-H lengths and angle, harmonic frequencies with translations and rotations projected out, and the experimental values.
Open-shell (OH, H) runs use density 1e-6, because the beta density stalls near 5e-7 while the energy is already stable.
NWChem runs in ~/nwchem_work_09 because it cannot open folders whose path has spaces or non-ASCII letters.
"""
import os
import numpy as np
from ase import Atoms, units
from ase.calculators.nwchem import NWChem

WORK = os.path.expanduser('~/nwchem_work_09')
os.makedirs(WORK, exist_ok=True)
BASIS = 'cc-pVDZ'
EXP_STRETCH = {'symmetric': 3657, 'asymmetric': 3756}
EXP_D0_CM = 41145.9


def b3lyp(label, mult=1, basis=BASIS):
    return NWChem(label=label, basis=basis,
                  dft=dict(xc='b3lyp', mult=mult, maxiter=300, grid='fine',
                           convergence=f'energy 1e-9 density {1e-7 if mult == 1 else 1e-6} gradient 1e-6'))


def water(r1, r2, theta):
    half = np.radians(theta) / 2
    return Atoms('OHH', positions=[[0, 0, 0], [r1 * np.sin(half), 0, r1 * np.cos(half)],
                                   [-r2 * np.sin(half), 0, r2 * np.cos(half)]])


def energy(job):
    label, r1, r2, theta = job
    atoms = water(r1, r2, theta)
    atoms.calc = b3lyp(f'{WORK}/{label}/{label}')
    try:
        return atoms.get_potential_energy()
    except Exception:
        return np.nan


def projected_frequencies(atoms, hessian):
    m = np.repeat(atoms.get_masses(), 3)
    hm = hessian / np.sqrt(np.outer(m, m))
    r = atoms.get_positions() - atoms.get_center_of_mass()
    rigid = []
    for axis in np.eye(3):
        rigid.append(np.tile(axis, len(atoms)))
        rigid.append(np.cross(axis, r).ravel())
    u, sv, _ = np.linalg.svd((np.array(rigid) * np.sqrt(m)).T, full_matrices=False)
    u = u[:, sv > 1e-6 * sv.max()]
    proj = np.eye(len(m)) - u @ u.T
    w = np.linalg.eigvalsh(proj @ hm @ proj)
    return np.sign(w) * eigen_to_cm(np.abs(w))


def eigen_to_cm(w):
    return units._hbar * 1e10 / np.sqrt(units._e * units._amu) * np.sqrt(w) / units.invcm
