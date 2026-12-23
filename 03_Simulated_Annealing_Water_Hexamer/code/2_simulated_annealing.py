"""
Simulated annealing of the water hexamer: Langevin NVT from 800 K to 10 K in 10 stages
(10 ps each), run for five random starts in parallel.
Input : results/init_seed{1..5}.traj
Output: results/sa_seed{n}.traj, results/sa_seed{n}.txt
"""
import numpy as np
from multiprocessing import Pool
from ase import units
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.calculators.tip3p import TIP3P
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from hexamer_tools import NMOL, SEEDS, rigid_water

T_START, T_END, N_STAGES = 800, 10, 10
STEPS_PER_STAGE, DT, EVERY = 5000, 2.0, 50
FRICTION = 5 / (1000 * units.fs)


def anneal(seed):
    rng = np.random.RandomState(100 + seed)
    water = read(f'results/init_seed{seed}.traj')
    water.set_constraint(rigid_water(water))
    water.calc = TIP3P(rc=4.5)
    MaxwellBoltzmannDistribution(water, temperature_K=T_START, rng=rng)

    ndof = 6 * NMOL - 3
    rows = []
    traj = Trajectory(f'results/sa_seed{seed}.traj', 'w', water)
    for stage, T in enumerate(np.linspace(T_START, T_END, N_STAGES)):
        md = Langevin(water, DT * units.fs, temperature_K=T,
                      friction=FRICTION, rng=rng)

        def record():
            if stage > 0 and md.nsteps == 0:
                return
            ekin = water.get_kinetic_energy()
            step = stage * STEPS_PER_STAGE + md.nsteps
            rows.append((step * DT / 1000, T, water.get_potential_energy(), ekin,
                         2 * ekin / (ndof * units.kB),
                         2 * ekin / (3 * len(water) * units.kB)))
            traj.write(water)

        md.attach(record, interval=EVERY)
        md.run(STEPS_PER_STAGE)
    traj.close()

    np.savetxt(f'results/sa_seed{seed}.txt', np.array(rows), fmt='%.6f',
               header='time_ps  T_set_K  Epot_eV  Ekin_eV  T_rigid_K  T_3N_K')
    return seed, rows[-1][2]


if __name__ == '__main__':
    with Pool(len(SEEDS)) as pool:
        for seed, epot in pool.map(anneal, SEEDS):
            print(f'seed {seed}: Epot at 10 K = {epot:.4f} eV')
