"""
Shared helpers for the MO diagrams: the starting molecules, the NWChem B3LYP calculator, reading the final MO analysis from an NWChem output,
summarising AO contributions, and writing orbital cube files with NWChem dplot.
NWChem runs in ~/nwchem_work_06 because it cannot open folders whose path has spaces or non-ASCII letters.
"""
import os
import re
import subprocess
import numpy as np
from ase import Atoms
from ase.build import molecule
from ase.calculators.nwchem import NWChem
from ase.io.cube import read_cube

HARTREE = 27.211386245988
WORK = os.path.expanduser('~/nwchem_work_06')
os.makedirs(WORK, exist_ok=True)
EXPERIMENT = {
    'H2': dict(bond=0.7414, ie=15.43),
    'HF': dict(bond=0.9168, ie=16.03),
    'HCl': dict(bond=1.2746, ie=12.75),
    'HBr': dict(bond=1.4145, ie=11.67),
    'CH4': dict(bond=1.087, ie=12.61),
}

_VECTOR = re.compile(r'Vector\s+(\d+)\s+Occ=\s*([-+0-9.D]+)\s+E=\s*([-+0-9.D]+)')
_COEFF = re.compile(r'(\d+)\s+(-?\d+\.\d+)\s+(\d+)\s+([A-Z][a-z]?)\s+([spdf][xyz]*)')


def build(name):
    if name == 'HBr':
        return Atoms('BrH', positions=[[0, 0, 0.1], [0, 0, -1.31]])
    return molecule(name)


def b3lyp(label, basis):
    return NWChem(label=label, basis=basis, dft=dict(xc='b3lyp', mult=1, maxiter=300))


def read_mos(nwo):
    text = open(nwo).read().split('DFT Final Molecular Orbital Analysis')[-1]
    text = text.split('center of mass')[0]
    mos = []
    for block in re.split(r'(?= Vector\s+\d+)', text)[1:]:
        m = _VECTOR.search(block)
        coeffs = [(float(c), int(a), el, fn) for _, c, a, el, fn in _COEFF.findall(block)]
        mos.append(dict(index=int(m.group(1)), occ=float(m.group(2).replace('D', 'E')),
                        energy=float(m.group(3).replace('D', 'E')) * HARTREE, coeffs=coeffs))
    return mos


def frontier(mos):
    homo = max(i for i, mo in enumerate(mos) if mo['occ'] > 1)
    return homo, homo + 1


def contributions(mo, cutoff=0.1):
    weight = {}
    for c, _, el, fn in mo['coeffs']:
        key = f'{el} {fn}'
        weight[key] = weight.get(key, 0) + c ** 2
    total = sum(weight.values())
    items = sorted(((w / total, k) for k, w in weight.items()), reverse=True)
    return [(k, w) for w, k in items if w >= cutoff]


def describe(mo, cutoff=0.1):
    return ', '.join(f'{k} {w * 100:.0f}%' for k, w in contributions(mo, cutoff))


def write_cubes(label, orbitals, half=4.0, n=80):
    folder, name = os.path.abspath(label), os.path.basename(label)
    lines = [f'permanent_dir {folder}', f'scratch_dir {folder}', f'restart {name}']
    for k in orbitals:
        lines += ['dplot', f'  vectors {name}.movecs', '  LimitXYZ',
                  *[f'  {-half} {half} {n}'] * 3, '  spin total', '  gaussian',
                  f'  orbitals view; 1; {k}', f'  output {name}_mo{k}.cube', 'end', 'task dplot']
    open(os.path.join(folder, 'dplot.nwi'), 'w').write('\n'.join(lines) + '\n')
    cmd = os.environ['ASE_NWCHEM_COMMAND'].replace('PREFIX', 'dplot')
    subprocess.run(cmd, shell=True, cwd=folder, check=True)
    cubes = {}
    for k in orbitals:
        path = os.path.join(folder, f'{name}_mo{k}.cube')
        with open(path) as f:
            cubes[k] = read_cube(f)
    return cubes


def xz_slice(cube):
    data, origin = cube['data'], cube['origin']
    nx, ny, nz = data.shape
    spacing = cube['atoms'].cell.diagonal() / np.array([nx, ny, nz])
    x = origin[0] + spacing[0] * np.arange(nx)
    y = origin[1] + spacing[1] * np.arange(ny)
    z = origin[2] + spacing[2] * np.arange(nz)
    return x, z, data[:, np.argmin(np.abs(y)), :]
