"""
Shared helpers for the vibrational analysis: the molecules, the NWChem B3LYP/cc-pVTZ calculator with tight SCF settings,
and the experimental frequencies and thermal data used for comparison.
NWChem runs in ~/nwchem_work_07 because it cannot open folders whose path has spaces or non-ASCII letters.
"""
import os
from ase.build import molecule
from ase.calculators.nwchem import NWChem

WORK = os.path.expanduser('~/nwchem_work_07')
os.makedirs(WORK, exist_ok=True)
BASIS = 'cc-pVTZ'
MOLECULES = ['HCl', 'H2O', 'CH4']
SCALE = 0.965
SETUP = {'HCl': dict(geometry='linear', symmetry=1),
         'H2O': dict(geometry='nonlinear', symmetry=2),
         'CH4': dict(geometry='nonlinear', symmetry=12)}
EXP_MODES = {
    'HCl': [('H-Cl stretch', 2886, 1)],
    'H2O': [('bend', 1595, 1), ('symmetric stretch', 3657, 1), ('asymmetric stretch', 3756, 1)],
    'CH4': [('bend (t2)', 1306, 3), ('bend (e)', 1534, 2), ('symmetric stretch (a1)', 2917, 1),
            ('asymmetric stretch (t2)', 3019, 3)],
}
EXP_THERMO = {'HCl': dict(dH=8.640, S=186.90), 'H2O': dict(dH=9.904, S=188.84), 'CH4': dict(dH=10.024, S=186.25)}


def b3lyp(label):
    return NWChem(label=label, basis=BASIS,
                  dft=dict(xc='b3lyp', mult=1, maxiter=300, grid='fine',
                           convergence='energy 1e-9 density 1e-7 gradient 1e-6'))


def start(name):
    return molecule(name)
