"""
Optimise H2, HF, HCl and HBr with B3LYP and cc-pVDZ, cc-pVTZ and cc-pVQZ (BFGS, fmax = 0.01 eV/A) and record the energy,
bond length and HOMO/LUMO energies to check basis-set convergence. The 12 runs are done 8 at a time.
Input : none
Output: results/basis_convergence.txt, results/{molecule}_opt.traj (one frame per basis)
"""
from multiprocessing import Pool
from ase.io import write
from ase.optimize import BFGS
from mo_tools import WORK, build, b3lyp, read_mos, frontier

MOLECULES = ['H2', 'HF', 'HCl', 'HBr']
BASES = ['cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ']


def optimise(job):
    name, basis = job
    label = f'{WORK}/{name}_{basis}/{name}'
    atoms = build(name)
    atoms.calc = b3lyp(label, basis)
    BFGS(atoms, logfile=f'{WORK}/{name}_{basis}.log').run(fmax=0.01)
    energy = atoms.get_potential_energy()
    mos = read_mos(label + '.nwo')
    homo, lumo = frontier(mos)
    atoms.calc = None
    return name, basis, atoms, energy, atoms.get_distance(0, 1), mos[homo]['energy'], mos[lumo]['energy']


if __name__ == '__main__':
    jobs = [(m, b) for b in BASES[::-1] for m in MOLECULES[::-1]]
    with Pool(8) as pool:
        results = pool.map(optimise, jobs, chunksize=1)
    lines = ['molecule  basis    E_eV            dE_to_QZ_meV  bond_A   HOMO_eV   LUMO_eV']
    for name in MOLECULES:
        rows = sorted((r for r in results if r[0] == name), key=lambda r: BASES.index(r[1]))
        write(f'results/{name}_opt.traj', [r[2] for r in rows])
        e_qz = rows[-1][3]
        for _, basis, _, e, d, h, l in rows:
            lines.append(f'{name:<9} {basis:<8} {e:<15.5f} {(e - e_qz) * 1000:<13.1f} {d:<8.4f} {h:<9.3f} {l:.3f}')
    open('results/basis_convergence.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
