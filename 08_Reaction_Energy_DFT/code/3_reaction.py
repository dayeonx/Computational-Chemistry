"""
Reaction enthalpies at 298.15 K for each basis set: dE(electronic) + dZPE + d(thermal), compared with experiment (NIST).
The ZPE and thermal corrections come from cc-pVDZ for every basis set.
Input : results/electronic_energies.json, results/thermal_corrections.json
Output: results/reaction_energies.txt, results/reaction_energies.json
"""
import json
from rxn_tools import EV_KCAL, BASES, REACTIONS, experiment

E = json.load(open('results/electronic_energies.json'))
corr = json.load(open('results/thermal_corrections.json'))
out = {}
lines = ['reaction                    basis    dE_elec  dZPE    dThermal  dH(298)  exp_dH        error   (kcal/mol)']
for reaction, nu in REACTIONS.items():
    exp, err = experiment(reaction)
    d_zpe = sum(n * corr[m]['zpe'] for m, n in nu.items()) * EV_KCAL
    d_th = sum(n * corr[m]['thermal'] for m, n in nu.items()) * EV_KCAL
    out[reaction] = dict(exp=exp, exp_err=err, dZPE=d_zpe, dThermal=d_th, bases={})
    for b in BASES:
        d_e = sum(n * E[m][b] for m, n in nu.items()) * EV_KCAL
        d_h = d_e + d_zpe + d_th
        out[reaction]['bases'][b] = dict(dE=d_e, dH=d_h)
        lines.append(f'{reaction:<27} {b:<8} {d_e:<8.2f} {d_zpe:<7.2f} {d_th:<9.2f} {d_h:<8.2f} '
                     f'{exp:.1f} +- {err:.1f}   {d_h - exp:+.2f}')
json.dump(out, open('results/reaction_energies.json', 'w'), indent=1)
open('results/reaction_energies.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
