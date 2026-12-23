"""
My own Velocity Verlet integrator and Ar2 helpers shared by scripts 2-5.
"""
import numpy as np
from ase import Atoms, units
from ase.calculators.lj import LennardJones

EPS = 0.01155
SIGMA = 3.372
RC = 3 * SIGMA


def make_ar2(d0, v0=0.0):
    atoms = Atoms('Ar2', positions=[(0, 0, 0), (0, 0, d0)])
    atoms.calc = LennardJones(epsilon=EPS, sigma=SIGMA)
    v = v0 / units.fs
    atoms.set_velocities([(0, 0, v), (0, 0, -v)])
    return atoms


def v0_from_ekin(ekin):
    m = Atoms('Ar').get_masses()[0]
    return np.sqrt(ekin / m) * units.fs


def run_vv(atoms, dt, nsteps, traj=None, write_every=10, stop_r=None):
    dt = dt * units.fs
    m = atoms.get_masses()[:, None]
    r = atoms.get_positions()
    v = atoms.get_velocities()
    a = atoms.get_forces() / m
    rows = []
    for step in range(nsteps + 1):
        epot = atoms.get_potential_energy()
        ekin = 0.5 * np.sum(m * v ** 2)
        dist = np.linalg.norm(r[1] - r[0])
        rows.append((step * dt / units.fs, epot, ekin, epot + ekin, dist))
        if traj is not None and step % write_every == 0:
            atoms.set_velocities(v)
            traj.write(atoms)
        if step == nsteps or (stop_r is not None and dist > stop_r):
            break
        r = r + v * dt + 0.5 * a * dt ** 2
        atoms.set_positions(r)
        a_new = atoms.get_forces() / m
        v = v + 0.5 * (a + a_new) * dt
        a = a_new
    atoms.set_velocities(v)
    return np.array(rows)
