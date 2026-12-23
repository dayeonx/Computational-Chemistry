"""
Read the Ar2 vibrational frequency from MD and compare it with the harmonic estimate.
Output: results/vibration.txt, images/vibration.png
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase import Atoms, units
from velocity_verlet import make_ar2, run_vv, EPS, SIGMA

C_CM_FS = 2.99792458e-5

r0 = 2 ** (1 / 6) * SIGMA
k = 72 * EPS / (2 ** (1 / 3) * SIGMA ** 2)
mu = Atoms('Ar').get_masses()[0] / 2
nu_harm = np.sqrt(k / mu) / (2 * np.pi) * units.fs / C_CM_FS

dt, nsteps = 1.0, 20000
d0s = [3.80, 3.85, 4.00, 4.20, 4.50]

lines = [f'r0 = {r0:.3f} A, k = {k:.4f} eV/A^2, harmonic nu = {nu_harm:.2f} cm^-1',
         'd0 (A)  period (fs)  nu (cm^-1)']
nus = []
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for d0 in d0s:
    rows = run_vv(make_ar2(d0), dt, nsteps)
    t, dist = rows[:, 0], rows[:, 4]
    peaks = [i for i in range(1, len(dist) - 1) if dist[i - 1] < dist[i] >= dist[i + 1]]
    period = np.diff(t[peaks]).mean()
    nu = 1 / (period * C_CM_FS)
    nus.append(nu)
    lines.append(f'{d0:<7} {period:<12.1f} {nu:.2f}')
    if d0 == 3.85:
        axes[0].plot(t / 1000, dist)
        axes[0].plot(t[peaks] / 1000, dist[peaks], 'v', c='C3')
        axes[0].set_title(f'd0 = {d0} A : T = {period:.0f} fs, nu = {nu:.1f} cm$^{{-1}}$')

axes[0].set_xlabel('Time (ps)')
axes[0].set_ylabel('Ar-Ar distance (A)')
axes[1].plot(np.array(d0s) - r0, nus, 'o-', label='MD')
axes[1].axhline(nu_harm, ls='--', c='gray', label='harmonic')
axes[1].set_xlabel('Initial stretch d0 - r0 (A)')
axes[1].set_ylabel('Frequency (cm$^{-1}$)')
axes[1].legend()
fig.suptitle('Ar2 vibrational frequency from MD')
fig.tight_layout()
fig.savefig('images/vibration.png', dpi=200)

open('results/vibration.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
