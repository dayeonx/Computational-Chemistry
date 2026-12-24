"""
Shared helpers for the reaction energies: the molecules and their symmetry, the two reactions, NIST formation enthalpies,
the NWChem B3LYP calculator, and harmonic frequencies with translations and rotations projected out.
NWChem runs in ~/nwchem_work_08 because it cannot open folders whose path has spaces or non-ASCII letters.
"""
import os
import numpy as np
from ase import units
from ase.calculators.nwchem import NWChem

WORK = os.path.expanduser('~/nwchem_work_08')
os.makedirs(WORK, exist_ok=True)
EV_KCAL = units.mol / units.kcal
KJ_KCAL = 1 / 4.184
BASES = ['cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ']
MOLECULES = {'C2H6': ('nonlinear', 6), 'C2H4': ('nonlinear', 4), 'CH3Cl': ('nonlinear', 3), 'CH4': ('nonlinear', 12),
             'Cl2': ('linear', 2), 'HCl': ('linear', 1), 'H2': ('linear', 2)}
REACTIONS = {'CH4 + Cl2 -> CH3Cl + HCl': {'CH4': -1, 'Cl2': -1, 'CH3Cl': 1, 'HCl': 1},
             'C2H4 + H2 -> C2H6': {'C2H4': -1, 'H2': -1, 'C2H6': 1}}
NIST_DHF = {'CH4': (-74.6, 0.3), 'Cl2': (0.0, 0.0), 'CH3Cl': (-81.9, 1.5), 'HCl': (-92.31, 0.10),
            'C2H4': (52.4, 0.5), 'H2': (0.0, 0.0), 'C2H6': (-84.0, 0.4)}


def b3lyp(label, basis):
    return NWChem(label=label, basis=basis,
                  dft=dict(xc='b3lyp', mult=1, maxiter=300, grid='fine',
                           convergence='energy 1e-9 density 1e-7 gradient 1e-6'))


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
    s = units._hbar * 1e10 / np.sqrt(units._e * units._amu)
    return np.sign(w) * s * np.sqrt(np.abs(w)) / units.invcm


def experiment(reaction):
    dh = sum(n * NIST_DHF[m][0] for m, n in REACTIONS[reaction].items())
    err = np.sqrt(sum(NIST_DHF[m][1] ** 2 for m in REACTIONS[reaction]))
    return dh * KJ_KCAL, err * KJ_KCAL
