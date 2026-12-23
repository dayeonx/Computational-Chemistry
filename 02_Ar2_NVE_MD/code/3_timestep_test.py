"""
Check total-energy conservation of my Velocity Verlet for several time steps.
Output: results/timestep_test.txt, images/timestep_test.png
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from velocity_verlet import make_ar2, run_vv

d0, t_total = 8.0, 6000
dts = [1, 5, 10, 20, 50]
v0s = [0.001, 0.005]

fig = plt.figure(figsize=(11, 6))
gs = fig.add_gridspec(2, 2, width_ratios=[1.3, 1])
ax_right = fig.add_subplot(gs[:, 1])

lines = ['v0 (A/fs)  dt (fs)  max|dEtot| (meV)  max|dEtot|/Ekin0 (%)']
for row, v0 in enumerate(v0s):
    ax = fig.add_subplot(gs[row, 0])
    errs = []
    for dt in dts:
        rows = run_vv(make_ar2(d0, v0), dt, int(t_total / dt))
        t, etot = rows[:, 0], rows[:, 3]
        de = (etot - etot[0]) * 1000
        err = np.abs(de).max()
        errs.append(err)
        if dt == 1:
            t_coll = t[rows[:, 4].argmin()] / 1000
        lines.append(f'{v0:<10} {dt:<8} {err:<17.3e} {err / (rows[0, 2] * 1000) * 100:.3f}')
        if dt <= 20:
            ax.plot(t / 1000, de, label=f'dt = {dt} fs')
    w = 0.6 * np.sqrt(0.001 / v0)
    ax.set_xlim(t_coll - w, t_coll + w)
    ax.set_title(f'v0 = {v0} A/fs per atom', fontsize=10)
    ax.set_ylabel('Etot - Etot(0) (meV)')
    ax.legend(fontsize=7, loc='upper right')
    if row == 1:
        ax.set_xlabel('Time (ps)')
    ax_right.loglog(dts, errs, 'o-', label=f'v0 = {v0} A/fs')

ref = np.array(dts, dtype=float)
ax_right.loglog(ref, errs[0] * (ref / ref[0]) ** 2, 'k--', lw=0.8, label='~ dt$^2$')
ax_right.set_xlabel('Time step dt (fs)')
ax_right.set_ylabel('max |Etot - Etot(0)| (meV)')
ax_right.set_title('Energy error vs time step', fontsize=10)
ax_right.legend()
fig.suptitle('Total energy conservation of my Velocity Verlet')
fig.tight_layout()
fig.savefig('images/timestep_test.png', dpi=200)

open('results/timestep_test.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
