"""
Shared helpers for the TIP3P water box: building the box, a fast rigid-water constraint, the rigid-water
temperature, the molecular and atomic pressure, a Berendsen NPT loop and the density.
"""
import numpy as np
from ase import Atoms, units
from ase.calculators.tip3p import TIP3P, rOH, angleHOH
from ase.constraints import FixBondLengths
from ase.md.verlet import VelocityVerlet

T_TARGET = 300
P_TARGET = 1.01325 * units.bar
COMPRESSIBILITY = 4.57e-5 / units.bar
EPS_V = 3e-4
RC = 7.0
N_SIDE = 6


class RigidWater(FixBondLengths):
    def _solve(self, atoms, target, momenta):
        old = atoms.positions
        m = atoms.get_masses()
        if self.bondlengths is None:
            self.bondlengths = self.initialize_bond_lengths(atoms)
        groups = [(self.pairs[j::3, 0], self.pairs[j::3, 1], self.bondlengths[j::3]) for j in range(3)]
        for _ in range(self.maxiter):
            converged = True
            for a, b, cd in groups:
                d0 = old[a] - old[b]
                mu = 1 / (1 / m[a] + 1 / m[b])
                if momenta:
                    dv = target[a] / m[a, None] - target[b] / m[b, None]
                    x = -(dv * d0).sum(1) / cd ** 2
                    x[np.abs(x) <= self.tolerance] = 0
                    target[a] += (x * mu)[:, None] * d0
                    target[b] -= (x * mu)[:, None] * d0
                else:
                    d1 = target[a] - target[b]
                    x = 0.5 * (cd ** 2 - (d1 * d1).sum(1)) / (d0 * d1).sum(1)
                    x[np.abs(x) <= self.tolerance] = 0
                    target[a] += (x * mu / m[a])[:, None] * d0
                    target[b] -= (x * mu / m[b])[:, None] * d0
                if x.any():
                    converged = False
            if converged:
                return
        raise RuntimeError('Did not converge')

    def adjust_positions(self, atoms, new):
        self._solve(atoms, new, momenta=False)

    def adjust_momenta(self, atoms, p):
        self._solve(atoms, p, momenta=True)


def rigid_water(atoms):
    return RigidWater([(3 * i + j, 3 * i + (j + 1) % 3)
                       for i in range(len(atoms) // 3) for j in range(3)])


def build_box(n_side, density=0.9982):
    x = np.deg2rad(angleHOH) / 2
    water = Atoms('OH2', positions=[[0, 0, 0],
                                    [0, rOH * np.cos(x), rOH * np.sin(x)],
                                    [0, rOH * np.cos(x), -rOH * np.sin(x)]])
    a = (18.01528 / 6.02214076e23 / (density / 1e24)) ** (1 / 3)
    water.set_cell((a, a, a))
    water.center()
    box = water.repeat((n_side, n_side, n_side))
    box.set_pbc(True)
    return box


def n_dof(atoms):
    return 6 * (len(atoms) // 3) - 3


def temperature(atoms):
    return 2 * atoms.get_kinetic_energy() / (n_dof(atoms) * units.kB)


def density(atoms):
    return atoms.get_masses().sum() / 6.02214076e23 / (atoms.get_volume() * 1e-24)


def molecule_centers(atoms):
    r = atoms.get_positions().reshape(-1, 3, 3)
    m = atoms.get_masses().reshape(-1, 3, 1)
    return (r * m).sum(1) / m.sum(1)


def scale_molecules(atoms, factor):
    r = atoms.get_positions().reshape(-1, 3, 3)
    shift = (factor - 1) * molecule_centers(atoms)
    atoms.set_cell(atoms.cell * factor, scale_atoms=False)
    atoms.set_positions((r + shift[:, None, :]).reshape(-1, 3), apply_constraint=False)


def atomic_pressure(atoms, eps=EPS_V):
    V = atoms.get_volume()
    p_kin = 2 * atoms.get_kinetic_energy() / (3 * V)
    E, vol = [], []
    for v in (1 + eps, 1 - eps):
        trial = atoms.copy()
        trial.set_constraint()
        trial.calc = TIP3P(rc=atoms.calc.rc, width=atoms.calc.width)
        trial.set_cell(atoms.cell * v ** (1 / 3), scale_atoms=True)
        E.append(trial.get_potential_energy())
        vol.append(trial.get_volume())
    return p_kin - (E[0] - E[1]) / (vol[0] - vol[1])


def berendsen_npt(atoms, pressure, nsteps, traj, dt=2.0, taut=100.0, taup=1000.0, every=5, traj_every=50):
    md = VelocityVerlet(atoms, dt * units.fs)
    p = atoms.get_momenta()
    m = atoms.get_masses()[:, None]
    atoms.set_momenta(p - m * p.sum(0) / m.sum())
    rows = []
    for step in range(nsteps + 1):
        P = pressure(atoms)
        T = temperature(atoms)
        if step % every == 0:
            rows.append((step * dt / 1000, T, P / units.bar, atoms.get_volume(), density(atoms)))
        if step % traj_every == 0:
            traj.write(atoms)
        if step == nsteps:
            break
        lam = np.clip(np.sqrt(1 + dt / taut * (T_TARGET / T - 1)), 0.9, 1.1)
        atoms.set_momenta(atoms.get_momenta() * lam)
        factor = 1 + dt / taup * COMPRESSIBILITY / 3 * (P - P_TARGET)
        if not np.isfinite(factor) or min(atoms.cell.lengths()) * factor < 2 * atoms.calc.rc:
            print(f'stopped at {step * dt / 1000:.2f} ps: box smaller than twice the cutoff')
            break
        scale_molecules(atoms, factor)
        md.run(1)
    return np.array(rows)


def molecular_pressure(atoms, eps=EPS_V):
    V = atoms.get_volume()
    p = atoms.get_momenta().reshape(-1, 3, 3).sum(1)
    M = atoms.get_masses().reshape(-1, 3).sum(1)
    p_kin = ((p ** 2).sum(1) / M).sum() / (3 * V)
    E, vol = [], []
    for v in (1 + eps, 1 - eps):
        trial = atoms.copy()
        trial.set_constraint()
        trial.calc = TIP3P(rc=atoms.calc.rc, width=atoms.calc.width)
        scale_molecules(trial, v ** (1 / 3))
        E.append(trial.get_potential_energy())
        vol.append(trial.get_volume())
    return p_kin - (E[0] - E[1]) / (vol[0] - vol[1])
