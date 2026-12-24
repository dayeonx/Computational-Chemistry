"""
Ideal-gas thermochemistry of HCl, H2O and CH4 from the harmonic frequencies: zero-point energy, H(T) - H(0) and the
entropy at 298.15 K and 1 atm, compared with experiment, and their temperature dependence from 50 to 1000 K.
Input : results/{molecule}_opt.traj, results/{molecule}_vib.json
Output: results/thermo.txt, results/thermo_vs_T.txt
"""
import json
import numpy as np
from ase import units
from ase.io import read
from ase.thermochemistry import IdealGasThermo
from vib_tools import MOLECULES, SETUP, EXP_THERMO, SCALE

KJ = units.mol / units.kJ
T0, P0 = 298.15, 101325.0


def thermo(name, scale=1.0):
    atoms = read(f'results/{name}_opt.traj', index=-1)
    cm = np.array(json.load(open(f'results/{name}_vib.json'))['modes_cm']) * scale
    energies = cm * units.invcm
    t = IdealGasThermo(vib_energies=energies, geometry=SETUP[name]['geometry'], potentialenergy=0.0, atoms=atoms,
                       symmetrynumber=SETUP[name]['symmetry'], spin=0)
    return t, t.get_ZPE_correction()


lines = ['molecule  ZPE_kJ/mol  H(298)-H(0)_kJ/mol  exp     S(298)_J/molK  exp      S_scaled  dH_scaled']
table = [np.arange(50, 1001, 25.0)]
header = 'T_K'
for name in MOLECULES:
    t, zpe = thermo(name)
    ts, zpes = thermo(name, SCALE)
    dH = (t.get_enthalpy(T0, verbose=False) - zpe) * KJ
    S = t.get_entropy(T0, P0, verbose=False) * KJ * 1000
    dHs = (ts.get_enthalpy(T0, verbose=False) - zpes) * KJ
    Ss = ts.get_entropy(T0, P0, verbose=False) * KJ * 1000
    e = EXP_THERMO[name]
    lines.append(f'{name:<9} {zpe * KJ:<11.2f} {dH:<19.3f} {e["dH"]:<7} {S:<14.2f} {e["S"]:<8} {Ss:<9.2f} {dHs:.3f}')
    table.append([(t.get_enthalpy(T, verbose=False) - zpe) * KJ for T in table[0]])
    table.append([t.get_entropy(T, P0, verbose=False) * KJ * 1000 for T in table[0]])
    header += f'  {name}_dH_kJ/mol  {name}_S_J/molK'
open('results/thermo.txt', 'w').write('\n'.join(lines) + '\n')
np.savetxt('results/thermo_vs_T.txt', np.array(table).T, fmt='%.4f', header=header)
print('\n'.join(lines))
