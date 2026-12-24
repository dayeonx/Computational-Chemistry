"""
Scan the H2O energy over the two O-H lengths at the optimised angle with B3LYP/cc-pVDZ: a wide 15 x 15 grid
(0.75-2.5 A) for the map and a fine 7 x 7 grid (r_eq +- 0.06 A) for the curvature. Only r1 <= r2 is computed;
the other half follows from symmetry.
Input : results/reference.json
Output: results/scan_2d.npz, results/scan_2d.txt
"""
import json
from multiprocessing import Pool
import numpy as np
from pes_tools import energy

ref = json.load(open('results/reference.json'))['H2O']
R_EQ, THETA = ref['r'], ref['angle']
GRIDS = {'wide': np.linspace(0.75, 2.5, 15), 'fine': R_EQ + np.linspace(-0.06, 0.06, 7)}


def scan(tag, r):
    pairs = [(i, j) for i in range(len(r)) for j in range(i, len(r))]
    with Pool(1) as pool:
        values = pool.map(energy, [(f'{tag}_{i}_{j}', r[i], r[j], THETA) for i, j in pairs], chunksize=1)
    grid = np.full((len(r), len(r)), np.nan)
    for (i, j), e in zip(pairs, values):
        grid[i, j] = grid[j, i] = e
    return grid


if __name__ == '__main__':
    out = dict(theta=THETA, r_eq=R_EQ, e_eq=ref['E'])
    lines = [f'angle fixed at {THETA:.2f} deg, r_eq = {R_EQ:.4f} A, E_eq = {ref["E"]:.6f} eV']
    for tag, r in GRIDS.items():
        grid = scan(tag, r)
        out[f'r_{tag}'], out[f'E_{tag}'] = r, grid
        lines.append(f'{tag}: {len(r)} x {len(r)} grid, {np.isnan(grid).sum()} failed points, '
                     f'lowest E - E_eq = {np.nanmin(grid) - ref["E"]:.5f} eV at '
                     f'r = {r[np.unravel_index(np.nanargmin(grid), grid.shape)[0]]:.4f} A')
    np.savez('results/scan_2d.npz', **out)
    open('results/scan_2d.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
