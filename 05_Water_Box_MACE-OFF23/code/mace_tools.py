"""
Shared helpers for the MACE-OFF23 water box: CPU threads, the MACE calculator, building the box,
scaling molecular centres, temperature and density.
"""
import os

N_THREADS = int(os.environ.get('MACE_THREADS', '4'))
os.environ['OMP_NUM_THREADS'] = str(N_THREADS)

import numpy as np
import torch
from ase import Atoms, units
from ase.calculators.tip3p import rOH, angleHOH

torch.set_num_threads(N_THREADS)

T_TARGET = 300
N_SIDE = 4


def mace_calculator(dtype='float32'):
    from mace.calculators import mace_off
    return mace_off(model='small', device='cpu', default_dtype=dtype)


def build_box(n_side, density=0.9982):
    x = np.deg2rad(angleHOH) / 2
    water = Atoms('OH2', positions=[[0, 0, 0],
                                    [0, rOH * np.cos(x), rOH * np.sin(x)],
                                    [0, rOH * np.cos(x), -rOH * np.sin(x)]])
    a = (18.01528 / 6.02214076e23 / (density / 1e24)) ** (1 / 3)
    water.set_cell((a, a, a))
    water.center()
    box = water.repeat((n_side, n_side, n_side))
    box.set_pbc(True)
    return box


def temperature(atoms):
    return 2 * atoms.get_kinetic_energy() / ((3 * len(atoms) - 3) * units.kB)


def density(atoms):
    return atoms.get_masses().sum() / 6.02214076e23 / (atoms.get_volume() * 1e-24)


def scale_molecules(atoms, factor):
    r = atoms.get_positions().reshape(-1, 3, 3)
    m = atoms.get_masses().reshape(-1, 3, 1)
    com = (r * m).sum(1) / m.sum(1)
    atoms.set_cell(atoms.cell * factor, scale_atoms=False)
    atoms.set_positions((r + (factor - 1) * com[:, None, :]).reshape(-1, 3))
