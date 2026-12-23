"""
Simulate an Ar2 collision with my own Velocity Verlet and check it against ASE.
Output: results/my_vv_collision.traj, results/my_vv_vs_ase.txt, images/my_vv_collision.png
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase import units
from ase.md.verlet import VelocityVerlet
from ase.io.trajectory import Trajectory
from velocity_verlet import make_ar2, run_vv

d0, v0, dt, nsteps = 8.0, 0.001, 1.0, 6000

argon = make_ar2(d0, v0)
with Trajectory('results/my_vv_collision.traj', 'w', argon) as traj:
    mine = run_vv(argon, dt, nsteps, traj=traj)

ref = make_ar2(d0, v0)
ase_dist = [ref.get_distance(0, 1)]
dyn = VelocityVerlet(ref, timestep=dt * units.fs)
dyn.attach(lambda: ase_dist.append(ref.get_distance(0, 1)), interval=1)
dyn.run(nsteps)
ase_dist = np.array(ase_dist[1:])

t, epot, ekin, etot, dist = mine.T
diff = np.abs(dist - ase_dist).max()
lines = [f'start: d0 = {d0} A, v0 = {v0} A/fs per atom, dt = {dt} fs, {nsteps} steps',
         f'closest approach : {dist.min():.3f} A at {t[dist.argmin()] / 1000:.2f} ps',
         f'final distance   : {dist[-1]:.3f} A',
         f'Etot drift       : {(etot.max() - etot.min()) * 1000:.2e} meV',
         f'max |r_mine - r_ASE| : {diff:.2e} A']
open('results/my_vv_vs_ase.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
ax1.plot(t / 1000, ekin * 1000, label='Ekin')
ax1.plot(t / 1000, epot * 1000, label='Epot')
ax1.plot(t / 1000, etot * 1000, 'k--', label='Etot')
ax1.set_ylabel('Energy (meV)')
ax1.legend(loc='upper left')
ax2.plot(t / 1000, dist, label='my VV')
ax2.plot(t[::200] / 1000, ase_dist[::200], 'o', mfc='none', label='ASE VV')
ax2.set_xlabel('Time (ps)')
ax2.set_ylabel('Ar-Ar distance (A)')
ax2.legend()
fig.suptitle('Ar2 collision with my Velocity Verlet')
fig.tight_layout()
fig.savefig('images/my_vv_collision.png', dpi=200)
