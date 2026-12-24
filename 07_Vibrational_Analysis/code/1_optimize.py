"""
Optimise HCl, H2O and CH4 with B3LYP/cc-pVTZ (BFGS, fmax = 0.002 eV/A), two molecules at a time.
Input : none
Output: results/{molecule}_opt.traj, results/geometry.txt
"""
from multiprocessing import Pool
from ase.io import read
from ase.optimize import BFGS
from vib_tools import WORK, MOLECULES, b3lyp, start


def optimise(name):
    atoms = start(name)
    atoms.calc = b3lyp(f'{WORK}/{name}_opt/{name}')
    BFGS(atoms, logfile=f'{WORK}/{name}_opt.log', trajectory=f'results/{name}_opt.traj').run(fmax=0.002)
    return name


if __name__ == '__main__':
    with Pool(2) as pool:
        pool.map(optimise, MOLECULES[::-1], chunksize=1)
    lines = []
    for name in MOLECULES:
        a = read(f'results/{name}_opt.traj', index=-1)
        if name == 'HCl':
            lines.append(f'HCl  r(H-Cl) = {a.get_distance(0, 1):.4f} A')
        elif name == 'H2O':
            lines.append(f'H2O  r(O-H) = {a.get_distance(0, 1):.4f} A, H-O-H = {a.get_angle(1, 0, 2):.2f} deg')
        else:
            lines.append(f'CH4  r(C-H) = {a.get_distance(0, 1):.4f} A, H-C-H = {a.get_angle(1, 0, 2):.2f} deg')
        lines[-1] += f', E = {a.get_potential_energy():.6f} eV, max force = {abs(a.get_forces()).max():.4f} eV/A'
    open('results/geometry.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
