"""
Run a 10 ps NVE-MD of the Ar dimer with the ASE Velocity Verlet integrator.
Output: results/ase_nve.traj, results/ase_nve.log, images/ase_nve_energy.png
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase import Atoms, units
from ase.calculators.lj import LennardJones
from ase.md.verlet import VelocityVerlet
from ase.io import read

argon = Atoms('Ar2', positions=[(0, 0, 0), (0, 0, 4.0)])
argon.calc = LennardJones(epsilon=0.01155, sigma=3.372)

dyn = VelocityVerlet(argon, timestep=1.0 * units.fs,
                     trajectory='results/ase_nve.traj',
                     logfile='results/ase_nve.log', loginterval=10)
dyn.run(10000)

traj = read('results/ase_nve.traj', index=':')
t = np.arange(len(traj)) * 10 / 1000
epot = np.array([a.get_potential_energy() for a in traj])
ekin = np.array([a.get_kinetic_energy() for a in traj])
etot = epot + ekin
dist = np.array([a.get_distance(0, 1) for a in traj])

print(f'r range      : {dist.min():.3f} - {dist.max():.3f} A')
print(f'Etot drift   : {(etot.max() - etot.min()) * 1000:.2e} meV')

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
ax1.plot(t, ekin * 1000, label='Ekin')
ax1.plot(t, epot * 1000, label='Epot')
ax1.plot(t, etot * 1000, 'k--', label='Etot')
ax1.set_ylabel('Energy (meV)')
ax1.legend(loc='right')
ax2.plot(t, dist)
ax2.set_xlabel('Time (ps)')
ax2.set_ylabel('Ar-Ar distance (A)')
fig.suptitle('Ar2 NVE-MD (ASE VelocityVerlet, dt = 1 fs)')
fig.tight_layout()
fig.savefig('images/ase_nve_energy.png', dpi=200)
