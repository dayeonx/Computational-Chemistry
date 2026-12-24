"""
Rotational correlation C2(t) = <P2(u(0)·u(t))> of the C-C bond vector and its correlation times τ_int and τ_1/e.
Input : ../vacuum_md/runs/*/prod.traj, ../water_md/nvt_prod/*/prod.traj
Output: results_rot_tau/summary.txt, tau_replicas.csv, c2_mean.csv, fig_rot_acf_tau.png
"""
import csv
import glob
import os

import numpy as np
from ase.geometry import find_mic
from ase.io.trajectory import Trajectory

from dfe_tools import detect_dfe, uses_pbc

SETS = {"vacuum": "../vacuum_md/runs/*/prod.traj",
        "water": "../water_md/nvt_prod/*/prod.traj"}
DT_PS = 0.010
MAX_LAG_PS = 20.0
OUT = "results_rot_tau"


def cc_vectors(path):
    u, bad = [], 0
    with Trajectory(path) as traj:
        idx = detect_dfe(traj[0])
        pbc = uses_pbc(traj[0])
        for i in range(len(traj)):
            try:
                a = traj[i]
            except Exception:
                bad += 1
                if u:
                    u.append(u[-1])
                continue
            d = a.positions[idx.C1] - a.positions[idx.C0]
            if pbc:
                d = find_mic(d, a.cell, a.pbc)[0]
            u.append(d / np.linalg.norm(d))
    return np.array(u), bad


def c2_acf(u, max_lag):
    c = np.empty(max_lag + 1)
    for lag in range(max_lag + 1):
        dot = np.einsum("ij,ij->i", u[: len(u) - lag], u[lag:])
        c[lag] = np.mean(1.5 * dot**2 - 0.5)
    return c


def tau_integral(c, dt):
    neg = np.where(c <= 0)[0]
    end = neg[0] if len(neg) else len(c)
    return np.trapz(c[:end], dx=dt)


def tau_1e(c, dt):
    target = 1 / np.e
    i = np.where(c < target)[0][0]
    return dt * ((i - 1) + (c[i - 1] - target) / (c[i - 1] - c[i]))


def main():
    os.makedirs(OUT, exist_ok=True)
    max_lag = int(round(MAX_LAG_PS / DT_PS))
    rows, curves, lines = [], {}, []
    for name, pattern in SETS.items():
        curves[name] = []
        for path in sorted(glob.glob(pattern)):
            u, bad = cc_vectors(path)
            c = c2_acf(u, max_lag)
            ti, te = tau_integral(c, DT_PS), tau_1e(c, DT_PS)
            curves[name].append(c)
            rep = os.path.basename(os.path.dirname(path))
            rows.append({"set": name, "replica": rep, "n_frames": len(u), "bad_frames": bad,
                         "tau_int_ps": ti, "tau_1e_ps": te})
            print(f"{name:7s} {rep:13s} {len(u)} 프레임 (깨진 {bad}개)  τ_int = {ti:.3f} ps, τ_1/e = {te:.3f} ps",
                  flush=True)

    lines.append("C–C 벡터 회전 상관시간 (C2 = <P2(u(0)·u(t))>, 300 K, 평균 ± replica 간 표준오차)")
    stats = {}
    for name in SETS:
        r = [x for x in rows if x["set"] == name]
        ti = np.array([x["tau_int_ps"] for x in r])
        te = np.array([x["tau_1e_ps"] for x in r])
        sem = lambda v: v.std(ddof=1) / np.sqrt(len(v))
        stats[name] = (ti.mean(), sem(ti), te.mean(), sem(te))
        lines.append(f"  {name:7s} (n={len(r)})  τ_int = {ti.mean():.2f} ± {sem(ti):.2f} ps   "
                     f"τ_1/e = {te.mean():.2f} ± {sem(te):.2f} ps")
    v, w = stats["vacuum"], stats["water"]
    lines.append(f"  물/진공 비:  τ_int {w[0] / v[0]:.1f}배,  τ_1/e {w[2] / v[2]:.1f}배")
    lines.append("  (참고: τ_int는 C2가 처음 0 아래로 내려가는 시점까지 적분, τ_1/e는 C2 = 1/e 도달 시간)")
    print("\n".join(lines))

    with open(f"{OUT}/summary.txt", "w") as f:
        f.write("\n".join(lines) + "\n")
    with open(f"{OUT}/tau_replicas.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    t = np.arange(max_lag + 1) * DT_PS
    with open(f"{OUT}/c2_mean.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["lag_ps"] + [f"C2_{n}" for n in SETS])
        for i in range(len(t)):
            wr.writerow([f"{t[i]:.3f}"] + [f"{np.mean(curves[n], axis=0)[i]:.5f}" for n in SETS])

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors = {"vacuum": "#1f77b4", "water": "#ff7f0e"}
    fig, ax = plt.subplots(figsize=(6, 4))
    for name in SETS:
        c = np.array(curves[name])
        m, s = c.mean(0), c.std(0, ddof=1) / np.sqrt(len(c))
        ti, sti, te, ste = stats[name]
        ax.plot(t, m, color=colors[name], label=f"{name}: τ = {ti:.2f} ± {sti:.2f} ps")
        ax.fill_between(t, m - s, m + s, color=colors[name], alpha=0.25, lw=0)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.set_xlim(0, 10)
    ax.set_xlabel("lag time (ps)")
    ax.set_ylabel(r"$C_2(t)$ of C–C vector")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_rot_acf_tau.png", dpi=200)
    print(f"저장: {OUT}/summary.txt, tau_replicas.csv, c2_mean.csv, fig_rot_acf_tau.png")


if __name__ == "__main__":
    main()
