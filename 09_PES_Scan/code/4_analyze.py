"""
Fit a symmetric quartic polynomial to the fine grid around the minimum to get the O-H stretch force constants, turn them
into symmetric and asymmetric stretch frequencies with the Wilson GF method, and compute the H-OH dissociation energy.
Input : results/scan_2d.npz, results/scan_1d.txt, results/reference.json
Output: results/analysis.txt, results/analysis.json
"""
import json
import numpy as np
from ase import units
from ase.data import atomic_masses, atomic_numbers
from pes_tools import EXP_STRETCH, EXP_D0_CM, eigen_to_cm

d = np.load('results/scan_2d.npz')
ref = json.load(open('results/reference.json'))
r_eq, theta = float(d['r_eq']), float(d['theta'])
x1, x2 = np.meshgrid(d['r_fine'] - r_eq, d['r_fine'] - r_eq, indexing='ij')
x1, x2, e = x1.ravel(), x2.ravel(), d['E_fine'].ravel() - float(d['e_eq'])
A = np.column_stack([np.ones_like(x1), x1 + x2, x1 ** 2 + x2 ** 2, x1 * x2, x1 ** 3 + x2 ** 3, x1 ** 2 * x2 + x1 * x2 ** 2,
                     x1 ** 4 + x2 ** 4, x1 ** 3 * x2 + x1 * x2 ** 3, x1 ** 2 * x2 ** 2])
c, *_ = np.linalg.lstsq(A, e, rcond=None)
rms = np.sqrt(np.mean((A @ c - e) ** 2))
f11, f12 = 2 * c[2], c[3]
c3, *_ = np.linalg.lstsq(A[:, :6], e, rcond=None)

m_h, m_o = atomic_masses[atomic_numbers['H']], atomic_masses[atomic_numbers['O']]
g11, g12 = 1 / m_h + 1 / m_o, np.cos(np.radians(theta)) / m_o
nu_sym = eigen_to_cm((g11 + g12) * (f11 + f12))
nu_asym = eigen_to_cm((g11 - g12) * (f11 - f12))
cubic = [eigen_to_cm((g11 + s * g12) * (2 * c3[2] + s * c3[3])) for s in (1, -1)]
hess = sorted(ref['H2O']['freqs_cm'])

de = ref['OH']['E'] + ref['H']['E'] - ref['H2O']['E']
d0 = de - ref['H2O']['zpe'] + ref['OH']['zpe']
d0_exp = EXP_D0_CM * units.invcm
scan = np.loadtxt('results/scan_1d.txt')

out = dict(f11=f11, f12=f12, fit_rms_meV=rms * 1000, nu_sym=nu_sym, nu_asym=nu_asym, cubic_fit_cm=cubic, hessian_cm=hess,
           De=de, D0=d0, D0_exp=d0_exp, closed_shell_at_3p5=scan[-1, 2])
json.dump(out, open('results/analysis.json', 'w'), indent=1)
lines = [f'fit around the minimum (49 points, quartic, rms {rms * 1000:.4f} meV): '
         f'f11 = {f11:.3f} eV/A^2 ({f11 * units._e * 1e18:.3f} mdyn/A), f12 = {f12:.3f} eV/A^2',
         'stretch       GF_from_scan_cm-1  full_Hessian_cm-1  experiment_cm-1',
         f'symmetric     {nu_sym:<18.1f} {hess[1]:<18.1f} {EXP_STRETCH["symmetric"]}',
         f'asymmetric    {nu_asym:<18.1f} {hess[2]:<18.1f} {EXP_STRETCH["asymmetric"]}',
         f'bend (not in the scan)           {hess[0]:<18.1f} 1595',
         f'same fit without the quartic terms: symmetric {cubic[0]:.1f}, asymmetric {cubic[1]:.1f} cm-1',
         f'H-OH dissociation: De = {de:.3f} eV, D0 = De - ZPE(H2O) + ZPE(OH) = {d0:.3f} eV, '
         f'experiment D0 = {d0_exp:.3f} eV ({d0 - d0_exp:+.3f} eV)',
         f'closed-shell scan at r1 = 3.5 A: E - E_eq = {scan[-1, 2]:.3f} eV ({scan[-1, 2] - de:+.3f} eV above OH + H)']
open('results/analysis.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
