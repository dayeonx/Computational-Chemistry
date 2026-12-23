"""
Find the largest initial kinetic energy for which Ar2 stays bound after a collision.
Output: results/bound_or_escape.txt, images/bound_or_escape.png
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase import units
from velocity_verlet import make_ar2, run_vv, v0_from_ekin, RC

dt, nsteps = 5.0, 6000
scans = {4.0: np.arange(0.002, 0.0201, 0.001),
         6.0: np.arange(0.0002, 0.00301, 0.0002)}

lines = []
colors = {4.0: 'C0', 6.0: 'C1'}
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for d0, ekins in scans.items():
    epot0 = make_ar2(d0).get_potential_energy()
    rmax, escaped = [], []
    for ek in ekins:
        rows = run_vv(make_ar2(d0, v0_from_ekin(ek)), dt, nsteps, stop_r=RC)
        rmax.append(rows[:, 4].max())
        escaped.append(rows[-1, 4] > RC)
    escaped = np.array(escaped)
    last_bound = ekins[~escaped].max()
    first_escape = ekins[escaped].min()
    lines += [f'd0 = {d0} A : Epot(d0) = {epot0 * 1000:.3f} meV',
              f'  MD threshold : {last_bound * 1000:.2f} - {first_escape * 1000:.2f} meV',
              f'  theory -Epot(d0) : {-epot0 * 1000:.3f} meV',
              f'  as temperature (Ekin = kB T) : {-epot0 / units.kB:.1f} K']
    axes[0].plot(ekins * 1000, rmax, 'o-', c=colors[d0], label=f'd0 = {d0} A')
    axes[0].axvline(-epot0 * 1000, ls='--', c=colors[d0])

    for ek, style in [(last_bound, '-'), (first_escape, ':')]:
        rows = run_vv(make_ar2(d0, v0_from_ekin(ek)), dt, nsteps, stop_r=RC + 2)
        state = 'bound' if ek == last_bound else 'escape'
        axes[1].plot(rows[:, 0] / 1000, rows[:, 4], style, c=colors[d0],
                     label=f'd0 = {d0} A, Ekin = {ek * 1000:.1f} meV ({state})')

axes[0].axhline(RC, c='gray', lw=0.8)
axes[0].set_xlabel('Initial Ekin (meV)')
axes[0].set_ylabel('Max Ar-Ar distance (A)')
axes[0].legend()
axes[1].axhline(RC, c='gray', lw=0.8)
axes[1].set_xlabel('Time (ps)')
axes[1].set_ylabel('Ar-Ar distance (A)')
axes[1].legend(fontsize=8, ncol=2, loc='upper center', bbox_to_anchor=(0.5, -0.18))
fig.suptitle('Bound or escape after the collision')
fig.tight_layout()
fig.savefig('images/bound_or_escape.png', dpi=200, bbox_inches='tight')

open('results/bound_or_escape.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
