"""
Make the gauche and anti starting structures by re-optimizing the B3LYP gauche structure and its anti rotamer with MACE-OFF23.
Input : --dft-traj (default dfe_gauche_final_cc-pVDZ.traj)
Output: start_gauche.traj, start_anti.traj
"""
import argparse
import os

import numpy as np
from ase import Atoms
from ase.io import read, write
from ase.optimize import BFGS

F0, C0, C1, F1 = 2, 0, 1, 3
C1_SIDE = [3, 6, 7]

EV_TO_KCAL = 23.0605


def wrap180(phi):
    return (phi + 180.0) % 360.0 - 180.0


def fallback_geometry():
    return Atoms(
        symbols="C2F2H4",
        positions=[
            [0.000, 0.000, 0.000],
            [1.530, 0.000, 0.000],
            [-0.460, 1.300, 0.000],
            [1.990, 0.650, 1.126],
            [-0.363, -0.514, 0.890],
            [-0.363, -0.514, -0.890],
            [1.893, -1.028, 0.000],
            [1.893, 0.514, -0.890],
        ],
        pbc=False,
    )


def describe(atoms, tag):
    phi = wrap180(atoms.get_dihedral(F0, C0, C1, F1))
    print(
        f"{tag:<14s} phi(FCCF) = {phi:8.2f} deg | "
        f"C-C = {atoms.get_distance(C0, C1):.4f} A | "
        f"C-F = {atoms.get_distance(C0, F0):.4f}, {atoms.get_distance(C1, F1):.4f} A | "
        f"angle FCC = {atoms.get_angle(F0, C0, C1):.2f} deg"
    )
    return phi


def main():
    p = argparse.ArgumentParser(description="gauche/anti 시작 구조 준비 (MACE-OFF23 재최적화)")
    p.add_argument("--dft-traj", default="dfe_gauche_final_cc-pVDZ.traj",
                   help="B3LYP/cc-pVDZ 최적 gauche 구조 (.traj, 마지막 프레임 사용)")
    p.add_argument("--model", default="small", help="MACE-OFF23 모델 크기: small / medium / large")
    p.add_argument("--device", default="cpu")
    p.add_argument("--fmax", type=float, default=0.01, help="BFGS 수렴 기준 (eV/A)")
    p.add_argument("--outdir", default=".")
    args = p.parse_args()

    from mace.calculators import mace_off

    if os.path.exists(args.dft_traj):
        dft = read(args.dft_traj, index=-1)
        print(f"DFT 구조 읽음: {args.dft_traj}")
    else:
        dft = fallback_geometry()
        print(f"[경고] {args.dft_traj} 없음 -> 테스트용 대체 좌표 사용. 실제 계산에는 쓰지 말 것!")
    dft.pbc = False
    dft.set_cell([0, 0, 0])
    describe(dft, "DFT gauche")

    calc = mace_off(model=args.model, device=args.device, default_dtype="float64")
    starts = {}

    gauche = dft.copy()
    gauche.calc = calc
    BFGS(gauche, logfile=None).run(fmax=args.fmax, steps=500)
    starts["gauche"] = gauche

    anti = dft.copy()
    anti.set_dihedral(F0, C0, C1, F1, 180.0, indices=C1_SIDE)
    anti.calc = calc
    BFGS(anti, logfile=None).run(fmax=args.fmax, steps=500)
    starts["anti"] = anti

    print("\n--- MACE-OFF23 최적화 결과 ---")
    energies = {}
    for name, atoms in starts.items():
        describe(atoms, f"MACE {name}")
        energies[name] = atoms.get_potential_energy()
        out = os.path.join(args.outdir, f"start_{name}.traj")
        write(out, atoms)
        print(f"  -> {out} 저장, E = {energies[name]:.6f} eV")

    dE = (energies["anti"] - energies["gauche"]) * EV_TO_KCAL
    print(f"\nMACE dE(anti - gauche) = {dE:+.3f} kcal/mol  (양수면 gauche가 더 안정)")
    print("이 값을 B3LYP/cc-pVDZ의 dE와 비교해서 MACE 검증 판정(차이 < 0.3 kcal/mol)에 쓴다.")

    phi_anti = wrap180(anti.get_dihedral(F0, C0, C1, F1))
    if abs(phi_anti) < 150:
        print("[경고] anti 시작 구조가 anti 영역(|phi| >= 150)을 벗어났다. 구조를 확인할 것.")


if __name__ == "__main__":
    main()
