"""
NVE runs (0.5 ps) from the end of the NVT run with dt = 0.25, 0.5 and 1.0 fs, run in parallel, to check energy conservation.
Input : results/nvt_eq.traj
Output: results/dt_test.npz, results/dt_test.txt
"""
import numpy as np
from multiprocessing import Pool
from ase import units
from ase.io import read
from ase.md.verlet import VelocityVerlet

DTS = [0.25, 0.5, 1.0]
T_RUN, EVERY_FS = 500.0, 2.5


def nve(dt):
    import torch
    from mace_tools import N_THREADS, mace_calculator, temperature
    torch.set_num_threads(N_THREADS)
    water = read('results/nvt_eq.traj', index=-1)
    water.calc = mace_calculator()
    md = VelocityVerlet(water, dt * units.fs)
    rows = []
    md.attach(lambda: rows.append((md.nsteps * dt, water.get_potential_energy() + water.get_kinetic_energy(),
                                   temperature(water))), interval=int(round(EVERY_FS / dt)))
    md.run(int(round(T_RUN / dt)))
    return dt, np.array(rows)


if __name__ == '__main__':
    with Pool(len(DTS)) as pool:
        results = dict(pool.map(nve, DTS))
    nmol = len(read('results/nvt_eq.traj', index=-1)) // 3
    lines = ['dt_fs  drift_meV_per_ps_per_molecule  std_meV_per_molecule  mean_T_K']
    for dt in DTS:
        t, e, T = results[dt][:, 0] / 1000, results[dt][:, 1], results[dt][:, 2]
        e = (e - e[0]) / nmol * 1000
        slope = np.polyfit(t, e, 1)[0]
        lines.append(f'{dt:<6} {slope:<30.4f} {np.std(e - slope * t):<21.4f} {T.mean():.1f}')
    np.savez('results/dt_test.npz', **{f'dt_{dt}': results[dt] for dt in DTS})
    open('results/dt_test.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
