"""
Build the starting boxes of one DFE (gauche or anti) and 60 water molecules, remove clashes and relax them with MACE-OFF23 BFGS.
Input : ../vacuum_md/start_gauche.traj, ../vacuum_md/start_anti.traj
Output: build/box_gauche.traj, build/box_anti.traj, build/build_log.txt
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "4")

import numpy as np
from ase import Atoms
from ase.calculators.tip3p import angleHOH, rOH
from ase.io import read, write
from ase.optimize import BFGS

N_WATER_TARGET = 64
DENSITY = 0.997
N_WATER_FINAL = 60
CLASH = 2.0
MIN_INSERT = 2.0
MIN_INSERT_O = 2.6
AVOGADRO = 6.02214076e23


def one_water(rng):
    x = np.radians(angleHOH) / 2
    pos = np.array([[0, 0, 0],
                    [0, rOH * np.cos(x), rOH * np.sin(x)],
                    [0, rOH * np.cos(x), -rOH * np.sin(x)]])
    w = Atoms("OH2", positions=pos)
    w.rotate(rng.uniform(0, 360), "x")
    w.rotate(rng.uniform(0, 360), "y")
    w.rotate(rng.uniform(0, 360), "z")
    return w


def build(start, rng, log):
    dfe = read(f"../vacuum_md/start_{start}.traj")
    mass = N_WATER_TARGET * 18.01528 + dfe.get_masses().sum()
    L = (mass / DENSITY / AVOGADRO * 1e24) ** (1 / 3)
    n = round(N_WATER_TARGET ** (1 / 3))
    s = L / n

    dfe.positions += L / 2 - dfe.get_center_of_mass()
    box = dfe.copy()
    box.set_cell([L, L, L])
    box.pbc = True

    kept = 0
    for i in range(n):
        for j in range(n):
            for k in range(n):
                w = one_water(rng)
                w.positions += (np.array([i, j, k]) + 0.5) * s
                test = box + w
                d = test.get_all_distances(mic=True)[len(box):, :len(dfe)]
                if d.min() < CLASH:
                    continue
                box = test
                kept += 1

    heavy = lambda at: [i for i, z in enumerate(at.numbers) if z != 1]
    grid_kept = kept
    for trial in range(200000):
        if kept >= N_WATER_FINAL:
            break
        w = one_water(rng)
        w.positions += rng.uniform(0, L, 3)
        test = box + w
        new = [len(box), len(box) + 1, len(box) + 2]
        d_all = np.array([test.get_distances(i, range(len(box)), mic=True) for i in new])
        if d_all.min() < MIN_INSERT:
            continue
        if d_all[0, heavy(box)].min() < MIN_INSERT_O:
            continue
        box = test
        kept += 1
    if kept < N_WATER_FINAL:
        raise RuntimeError(f"[{start}] 물을 {N_WATER_FINAL}개까지 못 넣음 ({kept}개)")

    vol = box.get_volume()
    rho = box.get_masses().sum() / AVOGADRO / (vol * 1e-24)
    log.append(f"[{start}] L = {L:.3f} A, 격자 물 {grid_kept}개 (DFE와 겹쳐 {n**3 - grid_kept}개 제거) + 끼워 넣기 {kept - grid_kept}개 "
               f"= 물 {kept}개, 원자 {len(box)}개, "
               f"밀도 {rho:.3f} g/cm3 (NPT에서 보정)")
    return box


def main():
    from mace.calculators import mace_off
    os.makedirs("build", exist_ok=True)
    calc = mace_off(model="small", device="cpu", default_dtype="float64")
    log = []
    for start, seed in (("gauche", 11), ("anti", 12)):
        rng = np.random.default_rng(seed)
        box = build(start, rng, log)
        box.calc = calc
        e0 = box.get_potential_energy()
        opt = BFGS(box, logfile=f"build/bfgs_{start}.log")
        opt.run(fmax=0.05, steps=2000)
        phi = box.get_dihedral(2, 0, 1, 3, mic=True)
        phi = (phi + 180) % 360 - 180
        log.append(f"[{start}] BFGS {opt.get_number_of_steps()} 스텝, E {e0:.3f} -> "
                   f"{box.get_potential_energy():.3f} eV, 최적화 후 F-C-C-F = {phi:.1f} deg")
        box.calc = None
        write(f"build/box_{start}.traj", box)
        print(log[-2]); print(log[-1])
    with open("build/build_log.txt", "w") as f:
        f.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
