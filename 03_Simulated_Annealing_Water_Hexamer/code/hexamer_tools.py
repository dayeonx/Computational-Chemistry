"""
Shared helpers for the water hexamer scripts: rigid-water constraints,
unwrapping a periodic cluster and counting hydrogen bonds.
"""
import numpy as np
from ase.constraints import FixBondLengths

NMOL = 6
BOX = 15.0
SEEDS = [1, 2, 3, 4, 5]
ISOMERS = {6: 'ring', 7: 'book', 8: 'cage', 9: 'prism'}


def rigid_water(atoms):
    pairs = [(3 * i + j, 3 * i + (j + 1) % 3)
             for i in range(len(atoms) // 3) for j in range(3)]
    return FixBondLengths(pairs)


def unwrap_cluster(atoms):
    L = atoms.cell.lengths()
    pos = atoms.get_positions()
    placed = [0]
    todo = list(range(1, len(atoms) // 3))
    while todo:
        best = None
        for j in todo:
            for i in placed:
                d = pos[3 * j] - pos[3 * i]
                shift = np.round(d / L) * L
                r = np.linalg.norm(d - shift)
                if best is None or r < best[0]:
                    best = (r, j, shift)
        _, j, shift = best
        pos[3 * j:3 * j + 3] -= shift
        placed.append(j)
        todo.remove(j)
    out = atoms.copy()
    out.set_positions(pos)
    out.set_cell(None)
    out.set_pbc(False)
    out.center()
    return out


def hydrogen_bonds(atoms, r_max=2.5, angle_min=130):
    bonds = []
    n = len(atoms) // 3
    for i in range(n):
        for h in (3 * i + 1, 3 * i + 2):
            for j in range(n):
                if j == i:
                    continue
                if (atoms.get_distance(h, 3 * j) < r_max
                        and atoms.get_angle(3 * i, h, 3 * j) > angle_min):
                    bonds.append((3 * i, h, 3 * j))
    return bonds


def n_clusters(atoms, r_oo=3.3):
    n = len(atoms) // 3
    seen, groups = set(), 0
    for start in range(n):
        if start in seen:
            continue
        groups += 1
        stack = [start]
        while stack:
            i = stack.pop()
            if i in seen:
                continue
            seen.add(i)
            stack += [j for j in range(n) if j not in seen
                      and atoms.get_distance(3 * i, 3 * j, mic=atoms.pbc.any()) < r_oo]
    return groups
