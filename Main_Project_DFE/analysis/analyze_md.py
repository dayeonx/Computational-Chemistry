"""
Analyse vacuum and water MD trajectories with the same definitions: P(gauche), ΔG, transition rates, geometry, rotation and MSD.
Input : --set NAME GLOB pairs of prod.traj files (e.g. ../vacuum_md/runs/*/prod.traj), settings.json next to each trajectory
Output: <--out>/summary_replicas.csv, summary_sets.csv, fig_dihedral_timeseries.png, fig_dihedral_hist.png, fig_rot_acf.png, fig_msd.png
"""
import argparse
import csv
import glob
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from ase.io.trajectory import Trajectory

from dfe_tools import (block_average, boltzmann_from_scan, com_msd, delta_G, detect_dfe,
                       diffusion_coefficient, dihedral_series, geometry_series, populations,
                       rotational_acf, transitions, uses_pbc, vacf_spectrum)


def frame_interval_fs(traj_path, default_fs):
    s = os.path.join(os.path.dirname(traj_path), "settings.json")
    if os.path.exists(s):
        with open(s) as f:
            return float(json.load(f).get("save_fs", default_fs))
    return default_fs


def dt_of_run(traj_path, default_dt=0.5):
    s = os.path.join(os.path.dirname(traj_path), "settings.json")
    if os.path.exists(s):
        with open(s) as f:
            return float(json.load(f).get("dt", default_dt))
    return default_dt


def load_frames(path, start=0, stride=1):
    frames, bad = [], []
    with Trajectory(path) as traj:
        for i in range(start, len(traj), stride):
            try:
                a = traj[i]
            except Exception:
                bad.append(i)
                if frames:
                    frames.append(frames[-1].copy())
                continue
            a.calc = None
            a.constraints = []
            frames.append(a)
    if bad:
        print(f"  [주의] {path}: 읽을 수 없는 프레임 {len(bad)}개 -> 앞 프레임으로 채움 {bad[:10]}")
    return frames


def analyze_replica(path, args):
    frames = load_frames(path, args.skip, args.stride)
    save_fs = frame_interval_fs(path, args.save_fs) * args.stride
    dt_ps = save_fs / 1000.0
    idx = detect_dfe(frames[0])
    phi = dihedral_series(frames, idx)
    geo = geometry_series(frames, idx)
    pg, pa = populations(phi)
    pg_mean, pg_sem = block_average(np.abs(phi) < 120.0)
    tr = transitions(phi, dt_ps)
    gauche_abs = np.abs(phi[np.abs(phi) < 120.0])
    max_lag = int(args.acf_ps / dt_ps)
    row = {
        "set": None, "traj": path, "n_frames": len(frames), "length_ps": len(frames) * dt_ps,
        "start": os.path.basename(os.path.dirname(path)).split("_")[0],
        "P_gauche": pg, "P_gauche_blockSEM": pg_sem, "P_anti": pa,
        "dG_anti_minus_gauche_kcal": delta_G(pa, pg, args.T),
        **tr,
        "phi_gauche_mean": gauche_abs.mean() if len(gauche_abs) else np.nan,
        "phi_gauche_std": gauche_abs.std() if len(gauche_abs) else np.nan,
        "r_CC_mean": geo["r_CC"].mean(), "r_CF_mean": geo["r_CF"].mean(),
        "ang_FCC_mean": geo["ang_FCC"].mean(),
    }
    extra = {"phi": phi, "dt_ps": dt_ps, "c2": rotational_acf(frames, idx, max_lag)}
    if uses_pbc(frames[0]):
        msd = com_msd(frames, idx, max_lag)
        extra["msd"] = msd
        row["D_m2_per_s"] = diffusion_coefficient(msd, dt_ps)
    vpath = os.path.join(os.path.dirname(path), "vacf_nve.traj")
    if os.path.exists(vpath):
        vframes = load_frames(vpath)
        extra["spectrum"] = vacf_spectrum(vframes, idx, dt_of_run(path))[:2]
    return row, extra


def mean_sem(values):
    v = np.array([x for x in values if np.isfinite(x)], float)
    if len(v) == 0:
        return np.nan, np.nan
    return v.mean(), (v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--set", nargs=2, action="append", metavar=("NAME", "GLOB"), required=True,
                   help="세트 이름과 궤적 경로 패턴. 여러 번 줄 수 있음")
    p.add_argument("--scan", help="DFT relaxed scan CSV (phi_deg, energy_eV)")
    p.add_argument("--T", type=float, default=300.0)
    p.add_argument("--save-fs", type=float, default=10.0, help="settings.json이 없을 때 프레임 간격 (fs)")
    p.add_argument("--skip", type=int, default=0, help="앞에서 버릴 프레임 수 (추가 평형화)")
    p.add_argument("--stride", type=int, default=1, help="프레임 건너뛰기 간격")
    p.add_argument("--acf-ps", type=float, default=20.0, help="상관함수/MSD 최대 지연 시간 (ps)")
    p.add_argument("--out", default="results")
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)

    rows, extras = [], {}
    for name, pattern in args.set:
        paths = sorted(glob.glob(pattern))
        if not paths:
            print(f"[경고] {name}: '{pattern}'에 맞는 파일 없음")
        for path in paths:
            row, extra = analyze_replica(path, args)
            row["set"] = name
            rows.append(row)
            extras.setdefault(name, []).append((path, row, extra))
            print(f"{name:8s} {path}: {row['length_ps']:.0f} ps, P(gauche) = {row['P_gauche']:.3f} "
                  f"+- {row['P_gauche_blockSEM']:.3f}, 전환 {row['n_transitions']}회 "
                  f"({row['rate_per_ns']:.1f}/ns)")

    if not rows:
        raise SystemExit("분석할 궤적이 없다.")

    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(args.out, "summary_replicas.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)

    metrics = ["P_gauche", "dG_anti_minus_gauche_kcal", "rate_per_ns", "mean_residence_ps",
               "phi_gauche_mean", "phi_gauche_std", "r_CC_mean", "r_CF_mean", "ang_FCC_mean",
               "D_m2_per_s"]
    with open(os.path.join(args.out, "summary_sets.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["set", "n_replicas", "metric", "mean", "sem_between_replicas"])
        for name, items in extras.items():
            for m in metrics:
                vals = [r.get(m, np.nan) for _, r, _ in items]
                mu, se = mean_sem(vals)
                if np.isfinite(mu):
                    w.writerow([name, len(items), m, f"{mu:.6g}", f"{se:.3g}"])

    print("\n[수렴 검증] 시작 구조별 P(gauche)")
    for name, items in extras.items():
        for start in ("gauche", "anti"):
            vals = [r["P_gauche"] for _, r, _ in items if r["start"] == start]
            if vals:
                mu, se = mean_sem(vals)
                print(f"  {name:8s} {start:6s} 시작 (n={len(vals)}): {mu:.3f} +- {se:.3f}")

    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    n_rep = sum(len(v) for v in extras.values())
    fig, axes = plt.subplots(n_rep, 1, figsize=(8, 1.6 * n_rep), sharex=True, squeeze=False)
    k = 0
    for name, items in extras.items():
        for path, row, ex in items:
            ax = axes[k, 0]
            t = np.arange(len(ex["phi"])) * ex["dt_ps"]
            phi_plot = np.asarray(ex["phi"], dtype=float).copy()
            jump = np.where(np.abs(np.diff(phi_plot)) > 180)[0] + 1
            t_plot = np.insert(t, jump, np.nan)
            phi_plot = np.insert(phi_plot, jump, np.nan)
            ax.plot(t_plot, phi_plot, lw=0.4, color=colors[list(extras).index(name) % len(colors)])
            ax.set_ylim(-180, 180)
            ax.set_yticks([-180, -60, 60, 180])
            ax.set_ylabel("FCCF (deg)", fontsize=8)
            ax.set_title(f"{name}: {os.path.basename(os.path.dirname(path))}", fontsize=8, loc="left")
            k += 1
    axes[-1, 0].set_xlabel("time (ps)")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig_dihedral_timeseries.png"), dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4))
    bins = np.linspace(-180, 180, 73)
    for i, (name, items) in enumerate(extras.items()):
        phi_all = np.concatenate([ex["phi"] for _, _, ex in items])
        ax.hist(phi_all, bins=bins, density=True, histtype="step", lw=1.5,
                color=colors[i % len(colors)], label=f"MD {name}")
    if args.scan:
        data = np.genfromtxt(args.scan, delimiter=",", names=True)
        grid, P = boltzmann_from_scan(data["phi_deg"], data["energy_eV"], args.T)
        ax.plot(grid, P, "k--", lw=1, label="DFT scan Boltzmann")
    ax.set_xlabel("F-C-C-F dihedral (deg)")
    ax.set_ylabel("probability density (1/deg)")
    ax.set_xlim(-180, 180)
    ax.set_xticks(range(-180, 181, 60))
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig_dihedral_hist.png"), dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 4))
    for i, (name, items) in enumerate(extras.items()):
        L = min(len(ex["c2"]) for _, _, ex in items)
        c2 = np.mean([ex["c2"][:L] for _, _, ex in items], axis=0)
        ax.plot(np.arange(L) * items[0][2]["dt_ps"], c2, color=colors[i % len(colors)], label=name)
    ax.set_xlabel("lag time (ps)")
    ax.set_ylabel(r"$C_2(t)$ of C-C vector")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig_rot_acf.png"), dpi=200)
    plt.close(fig)

    msd_sets = {n: it for n, it in extras.items() if "msd" in it[0][2]}
    if msd_sets:
        fig, ax = plt.subplots(figsize=(6, 4))
        for i, (name, items) in enumerate(msd_sets.items()):
            L = min(len(ex["msd"]) for _, _, ex in items)
            msd = np.mean([ex["msd"][:L] for _, _, ex in items], axis=0)
            ax.plot(np.arange(L) * items[0][2]["dt_ps"], msd, label=name)
        ax.set_xlabel("lag time (ps)")
        ax.set_ylabel(r"COM MSD ($\AA^2$)")
        ax.legend()
        fig.tight_layout()
        fig.savefig(os.path.join(args.out, "fig_msd.png"), dpi=200)
        plt.close(fig)

    spec_sets = {n: [ex["spectrum"] for _, _, ex in it if "spectrum" in ex] for n, it in extras.items()}
    spec_sets = {n: s for n, s in spec_sets.items() if s}
    if spec_sets:
        fig, ax = plt.subplots(figsize=(7, 4))
        for i, (name, specs) in enumerate(spec_sets.items()):
            nu = specs[0][0]
            I = np.mean([np.interp(nu, s[0], s[1]) for s in specs], axis=0)
            ax.plot(nu, I / I.max(), color=colors[i % len(colors)], label=name)
        ax.set_xlim(0, 3500)
        ax.set_xlabel(r"wavenumber (cm$^{-1}$)")
        ax.set_ylabel("VDOS (normalized)")
        ax.legend()
        fig.tight_layout()
        fig.savefig(os.path.join(args.out, "fig_vacf_spectrum.png"), dpi=200)
        plt.close(fig)

    print(f"\n결과 저장: {os.path.abspath(args.out)}")


if __name__ == "__main__":
    main()
