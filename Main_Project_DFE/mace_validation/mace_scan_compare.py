"""
Compare the MACE-OFF23 torsion curve (single points and MACE relaxed scan) and free minima with the B3LYP/cc-pVDZ relaxed scan.
Input : ../dft_input/relaxed_scan_b3lyp/scan.traj, ../dft_input/relaxed_scan_b3lyp/energies.csv
Output: results/scan_compare.csv, results/mace_relaxed_scan.traj, results/fig_scan_compare.png, results/summary.txt
"""
import csv
import os

os.environ.setdefault("OMP_NUM_THREADS", "4")

import numpy as np
from ase.constraints import FixInternals
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.optimize import BFGS

EV_TO_KJ = 96.485
KJ_TO_KCAL = 1 / 4.184
TORSION = [2, 0, 1, 3]
FMAX = 0.001

SCAN_DIR = "../dft_input/relaxed_scan_b3lyp"
OUT = "results"
os.makedirs(OUT, exist_ok=True)


def mace_calc():
    import torch
    torch.set_num_threads(4)
    from mace.calculators import mace_off
    return mace_off(model="small", device="cpu", default_dtype="float64")


def relax(atoms, calc, angle=None, steps=1000):
    atoms = atoms.copy()
    atoms.set_constraint()
    if angle is not None:
        atoms.set_constraint(FixInternals(dihedrals_deg=[[angle, TORSION]]))
    atoms.calc = calc
    ok = BFGS(atoms, logfile=None).run(fmax=FMAX, steps=steps)
    e = atoms.get_potential_energy()
    atoms.set_constraint()
    return atoms, e, ok


def geom(atoms):
    phi = atoms.get_dihedral(*TORSION)
    if phi > 180:
        phi -= 360
    rcc = atoms.get_distance(0, 1)
    rcf = (atoms.get_distance(0, 2) + atoms.get_distance(1, 3)) / 2
    fcc = (atoms.get_angle(2, 0, 1) + atoms.get_angle(3, 1, 0)) / 2
    return phi, rcc, rcf, fcc


def main():
    calc = mace_calc()

    frames = read(f"{SCAN_DIR}/scan.traj", index=":")
    rows = list(csv.DictReader(open(f"{SCAN_DIR}/energies.csv")))
    ang = np.array([float(r["angle_deg"]) for r in rows])
    e_dft = np.array([float(r["energy_eV"]) for r in rows]) * EV_TO_KJ
    assert len(frames) == len(rows) == 121, "scan 점 개수가 121개가 아님"

    e_sp = []
    for at in frames:
        at = at.copy()
        at.set_constraint()
        at.calc = calc
        e_sp.append(at.get_potential_energy() * EV_TO_KJ)
    e_sp = np.array(e_sp)

    e_rx, not_conv = [], []
    with Trajectory(f"{OUT}/mace_relaxed_scan.traj", "w") as tr:
        for a, at in zip(ang, frames):
            r_at, e, ok = relax(at, calc, angle=a % 360)
            e_rx.append(e * EV_TO_KJ)
            tr.write(r_at)
            if not ok:
                not_conv.append(a)
            print(f"  {a:5.0f} deg  MACE relaxed  {'' if ok else '(수렴 안 됨)'}", flush=True)
    e_rx = np.array(e_rx)

    rel = lambda e: e - e.min()
    d_dft, d_sp, d_rx = rel(e_dft), rel(e_sp), rel(e_rx)

    def at_angle(d, t):
        return d[np.argmin(np.abs(ang - t))]

    def metrics(d):
        g = min(at_angle(d, 72), at_angle(d, 288))
        return dict(dE_anti=at_angle(d, 180) - g,
                    barrier_cis=at_angle(d, 0) - g,
                    barrier_ga=at_angle(d, 120) - g)

    low = d_dft < 20.0
    rmse = lambda d: np.sqrt(np.mean((d - d_dft) ** 2))
    rmse_low = lambda d: np.sqrt(np.mean((d[low] - d_dft[low]) ** 2))

    g_dft = frames[int(np.argmin(np.abs(ang - 72)))]
    a_dft = frames[int(np.argmin(np.abs(ang - 180)))]
    g_mace, eg, _ = relax(g_dft, calc)
    a_mace, ea, _ = relax(a_dft, calc)
    dE_free = (ea - eg) * EV_TO_KJ

    with open(f"{OUT}/scan_compare.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["angle_deg", "B3LYP_kJmol", "MACE_singlepoint_kJmol", "MACE_relaxed_kJmol"])
        for row in zip(ang, d_dft, d_sp, d_rx):
            w.writerow([f"{row[0]:.0f}"] + [f"{x:.4f}" for x in row[1:]])

    m_dft, m_sp, m_rx = metrics(d_dft), metrics(d_sp), metrics(d_rx)
    K = KJ_TO_KCAL
    lines = []
    lines.append("MACE-OFF23 small vs B3LYP/cc-pVDZ 회전 곡선 비교 (단위 kcal/mol, 괄호 안 kJ/mol)")
    lines.append("")
    lines.append(f"{'':28s}{'B3LYP':>16s}{'MACE (a) SP':>16s}{'MACE (b) relaxed':>18s}")
    for key, name in [("dE_anti", "ΔE(anti−gauche)"), ("barrier_ga", "장벽 gauche→120°"),
                      ("barrier_cis", "장벽 gauche→cis(0°)")]:
        lines.append(f"{name:28s}" + "".join(f"{m[key]*K:10.3f} ({m[key]:6.2f})" for m in (m_dft, m_sp, m_rx)))
    lines.append("")
    lines.append(f"RMSE 전체 121점        (a) {rmse(d_sp)*K:.3f}   (b) {rmse(d_rx)*K:.3f} kcal/mol")
    lines.append(f"RMSE 20 kJ/mol 이하 {low.sum():3d}점 (a) {rmse_low(d_sp)*K:.3f}   (b) {rmse_low(d_rx)*K:.3f} kcal/mol")
    lines.append(f"최대 오차              (a) {np.max(np.abs(d_sp-d_dft))*K:.3f}   (b) {np.max(np.abs(d_rx-d_dft))*K:.3f} kcal/mol")
    lines.append(f"relaxed scan 수렴 안 된 각도: {not_conv if not_conv else '없음'}")
    lines.append("")
    lines.append("자유 최적화 최소점 구조 (B3LYP는 scan의 72°/180° 점, MACE는 거기서 자유 최적화)")
    lines.append(f"{'':12s}{'φ(°)':>9s}{'r(C–C)':>9s}{'r(C–F)':>9s}{'∠FCC':>9s}")
    for name, at in [("B3LYP gauche", g_dft), ("MACE gauche", g_mace), ("B3LYP anti", a_dft), ("MACE anti", a_mace)]:
        lines.append(f"{name:12s}" + "".join(f"{x:9.3f}" for x in geom(at)))
    lines.append(f"MACE 자유 최적화 ΔE(anti−gauche) = {dE_free*K:.3f} kcal/mol ({dE_free:.2f} kJ/mol)")
    lines.append("")
    ok_rmse = rmse_low(d_rx) * K < 0.5
    ok_dE = abs(m_rx["dE_anti"] - m_dft["dE_anti"]) * K < 0.3
    lines.append(f"판정: RMSE(20 kJ/mol 이하, relaxed) < 0.5 kcal/mol → {'통과' if ok_rmse else '미통과'}, "
                 f"ΔE(anti−gauche) 차이 < 0.3 kcal/mol → {'통과' if ok_dE else '미통과'}")
    text = "\n".join(lines)
    print("\n" + text)
    open(f"{OUT}/summary.txt", "w").write(text + "\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(7, 6.5), sharex=True, gridspec_kw={"height_ratios": [3, 1.3]})
    ax.plot(ang, d_dft * K, "k-", lw=2, label="B3LYP/cc-pVDZ")
    ax.plot(ang, d_sp * K, "o", ms=3, color="tab:orange", label="MACE-OFF23, single point")
    ax.plot(ang, d_rx * K, "-", color="tab:blue", lw=1.3, label="MACE-OFF23, relaxed")
    ax.set_ylabel("E − E$_{min}$ (kcal/mol)")
    ax.legend(frameon=False)
    ax.set_title("F–C–C–F torsion profile: MACE-OFF23 vs DFT")
    bx.axhline(0, color="k", lw=0.8)
    bx.plot(ang, (d_sp - d_dft) * K, "o", ms=3, color="tab:orange")
    bx.plot(ang, (d_rx - d_dft) * K, "-", color="tab:blue")
    bx.set_ylabel("MACE − DFT\n(kcal/mol)")
    bx.set_xlabel("F–C–C–F dihedral (deg)")
    bx.set_xticks(range(0, 361, 60))
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_scan_compare.png", dpi=200)
    print(f"\n저장: {OUT}/scan_compare.csv, summary.txt, fig_scan_compare.png, mace_relaxed_scan.traj")


if __name__ == "__main__":
    main()
