"""
Dihedral free-energy profile W(φ) = −kT ln P(|φ|) in vacuum and water, Boltzmann check against the torsion curves and a kinetic check of P(gauche).
Input : ../vacuum_md/runs/*/prod.traj, ../water_md/nvt_prod/*/prod.traj (cached in results_pmf/dihedrals.npz), ../mace_validation/results/scan_compare.csv
Output: results_pmf/summary.txt, pmf.csv, dihedrals.npz, fig_pmf_vacuum_vs_water.png, fig_boltzmann_vacuum.png, fig_convergence.png
"""
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from ase.io.trajectory import Trajectory

from dfe_tools import (ANTI_CORE, GAUCHE_CORE, KB_KCAL, committed_states, detect_dfe,
                       uses_pbc, wrap180)

T = 300.0
KT = KB_KCAL * T
OUT = "results_pmf"
SETS = {"vacuum": "../vacuum_md/runs/*/prod.traj", "water": "../water_md/nvt_prod/*/prod.traj"}
DT_PS = 0.010
BINS = np.arange(0, 181, 5.0)
CEN = 0.5 * (BINS[1:] + BINS[:-1])
COL = {"vacuum": "#257de0", "water": "#f47230"}
LAB = {"vacuum": "Vacuum MD", "water": "Water MD"}
os.makedirs(OUT, exist_ok=True)


def read_phi(path):
    phi = []
    with Trajectory(path) as tr:
        idx = detect_dfe(tr[0])
        mic = uses_pbc(tr[0])
        for i in range(len(tr)):
            try:
                phi.append(tr[i].get_dihedral(*idx.dihedral, mic=mic))
            except Exception:
                phi.append(phi[-1])
    return wrap180(np.array(phi))


def load_all():
    cache = f"{OUT}/dihedrals.npz"
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        return z["data"].item()
    data = {}
    for name, pat in SETS.items():
        data[name] = {}
        for p in sorted(glob.glob(pat)):
            rep = os.path.basename(os.path.dirname(p))
            data[name][rep] = read_phi(p)
            print(f"  {name:6s} {rep:13s} {len(data[name][rep])} frames", flush=True)
    np.savez(cache, data=np.array(data, dtype=object))
    return data


def hist(phi):
    h, _ = np.histogram(np.abs(phi), bins=BINS, density=True)
    return h


def pmf_from_P(P, sP):
    with np.errstate(divide="ignore", invalid="ignore"):
        W = -KT * np.log(P)
        sW = KT * sP / P
    return W - np.nanmin(W), sW


def scan_boltzmann(csv_path):
    d = np.genfromtxt(csv_path, delimiter=",", names=True)
    phi = wrap180(d["angle_deg"])
    out = {}
    for key, name in [("B3LYP_kJmol", "B3LYP"), ("MACE_relaxed_kJmol", "MACE")]:
        E = d[key] / 4.184
        fine = np.linspace(0, 180, 1801)
        Ef = 0.5 * (np.interp(fine, phi[np.argsort(phi)], E[np.argsort(phi)], period=360)
                    + np.interp(-fine, phi[np.argsort(phi)], E[np.argsort(phi)], period=360))
        w = np.exp(-(Ef - Ef.min()) / KT)
        w /= np.trapezoid(w, fine) if hasattr(np, "trapezoid") else np.trapz(w, fine)
        Pb = np.array([w[(fine >= a) & (fine < b)].mean() for a, b in zip(BINS[:-1], BINS[1:])])
        out[name] = (fine, w, Pb, Ef - Ef.min())
    return out


def kinetics(phi):
    s = committed_states(phi)
    s = s[~np.isnan(s)]
    g = s != 0
    t_g, t_a = g.sum() * DT_PS / 1000, (~g).sum() * DT_PS / 1000
    ch = np.nonzero(np.diff(s))[0]
    prev, nxt = s[ch], s[ch + 1]
    n_ga = int(np.sum((prev != 0) & (nxt == 0)))
    n_ag = int(np.sum((prev == 0) & (nxt != 0)))
    return n_ga, n_ag, t_g, t_a


def mean_sem(x):
    x = np.asarray(x, float)
    return x.mean(), x.std(ddof=1) / np.sqrt(len(x))


def main():
    data = load_all()
    scan = scan_boltzmann("../mace_validation/results/scan_compare.csv")
    lines = ["이면각 PMF / Boltzmann 일관성 / 동역학 교차 검증 (T = 300 K, kT = 0.596 kcal/mol)", ""]
    res = {}

    for name, reps in data.items():
        H = np.array([hist(p) for p in reps.values()])
        P, sP = H.mean(0), H.std(0, ddof=1) / np.sqrt(len(H))
        W, sW = pmf_from_P(P, sP)
        pg = [np.mean(np.abs(p) < 120) for p in reps.values()]
        kin = np.array([kinetics(p) for p in reps.values()])
        n_ga, n_ag, t_g, t_a = kin.sum(0)
        k_ga, k_ag = n_ga / t_g, n_ag / t_a
        K = k_ga / k_ag
        sK = K * np.sqrt(1 / n_ga + 1 / n_ag)
        res[name] = dict(P=P, sP=sP, W=W, sW=sW, pg=pg, K=K, sK=sK)

        i_bar = np.argmax(np.where((CEN > 100) & (CEN < 150), W, -np.inf))
        i_anti = len(CEN) - 1
        m, s = mean_sem(pg)
        lines += [f"[{name}] replica {len(H)}개, 총 {sum(len(p) for p in reps.values()) * DT_PS:.0f} ps",
                  f"  P(gauche) = {m:.3f} ± {s:.3f}",
                  f"  PMF 장벽 (|φ|≈{CEN[i_bar]:.0f}°) = {W[i_bar]:.2f} ± {sW[i_bar]:.2f} kcal/mol,"
                  f"  anti 우물 (175–180°) = {W[i_anti]:.2f} ± {sW[i_anti]:.2f}",
                  f"  전환: g→a {int(n_ga)}회, a→g {int(n_ag)}회 / gauche에 {t_g:.2f} ns, anti에 {t_a:.2f} ns",
                  f"  k(g→a) = {k_ga:.1f} /ns, k(a→g) = {k_ag:.1f} /ns",
                  f"  동역학으로 구한 P(gauche) = 1/(1+K) = {1 / (1 + K):.3f}  (K = {K:.3f} ± {sK:.3f})",
                  ""]
        res[name].update(i_bar=i_bar, k_ga=k_ga, k_ag=k_ag, n=(n_ga, n_ag))

    Pv = res["vacuum"]["P"]
    lines.append("[Boltzmann 일관성] 진공 MD vs 회전 곡선 exp(−E/kT)")
    for nm in ("MACE", "B3LYP"):
        fine, w, Pb, Ef = scan[nm]
        pg_scan = np.trapezoid(w[fine < 120], fine[fine < 120]) if hasattr(np, "trapezoid") \
            else np.trapz(w[fine < 120], fine[fine < 120])
        ok = Pv > 0.002
        rmse_W = np.sqrt(np.mean((res["vacuum"]["W"][ok] - (-KT * np.log(Pb[ok] / Pb.max()))) ** 2))
        lines.append(f"  {nm:5s} 회전 곡선 Boltzmann: P(gauche) = {pg_scan:.3f}  "
                     f"(MD {np.mean(res['vacuum']['pg']):.3f}),  PMF와 곡선 차 RMSE = {rmse_W:.2f} kcal/mol")
    lines.append("  (회전 곡선은 위치에너지만, MD PMF는 진동 엔트로피까지 포함한 자유에너지라 완전히 같을 필요는 없다)")
    lines.append("")

    dW = res["water"]["W"] - res["vacuum"]["W"]
    sdW = np.hypot(res["water"]["sW"], res["vacuum"]["sW"])
    ib_v, ib_w = res["vacuum"]["i_bar"], res["water"]["i_bar"]
    d_bar = res["water"]["W"][ib_w] - res["vacuum"]["W"][ib_v]
    s_bar = np.hypot(res["water"]["sW"][ib_w], res["vacuum"]["sW"][ib_v])
    v, w_ = res["vacuum"], res["water"]
    bar_a_v = v["W"][ib_v] - v["W"][-1]
    bar_a_w = w_["W"][ib_w] - w_["W"][-1]
    s_bar_a = np.hypot(np.hypot(v["sW"][ib_v], v["sW"][-1]), np.hypot(w_["sW"][ib_w], w_["sW"][-1]))
    lines += ["[물 − 진공] ΔW(φ) = W물 − W진공 (gauche 최소 = 0 기준)",
              f"  anti 우물 ΔW = {dW[-1]:+.2f} ± {sdW[-1]:.2f} kcal/mol  (+ 이면 물이 anti를 상대적으로 불안정하게 = gauche 선호 강화)",
              f"  |φ| 37.5° (cis 쪽) ΔW = {dW[7]:+.2f} ± {sdW[7]:.2f} kcal/mol  (− 이면 물이 작은 이면각을 안정화)",
              "  장벽 높이 변화와 전환 속도 감소 (방향별)",
              f"    g→a: 장벽 {v['W'][ib_v]:.2f} → {w_['W'][ib_w]:.2f} (Δ {d_bar:+.2f} ± {s_bar:.2f}) kcal/mol,"
              f" 예상 감소 {np.exp(d_bar / KT):.1f}배 / 실제 {v['k_ga'] / w_['k_ga']:.1f}배",
              f"    a→g: 장벽 {bar_a_v:.2f} → {bar_a_w:.2f} (Δ {bar_a_w - bar_a_v:+.2f} ± {s_bar_a:.2f}) kcal/mol,"
              f" 예상 감소 {np.exp((bar_a_w - bar_a_v) / KT):.1f}배 / 실제 {v['k_ag'] / w_['k_ag']:.1f}배",
              ""]
    lines.append("[동역학 교차 검증] 개체수에서 구한 P(gauche) vs 전환 속도(세부 균형)에서 구한 P(gauche)")
    for name in ("vacuum", "water"):
        r = res[name]
        lines.append(f"  {name:6s} 개체수 {np.mean(r['pg']):.3f}  /  동역학 {1 / (1 + r['K']):.3f}")
    text = "\n".join(lines)
    print(text)
    open(f"{OUT}/summary.txt", "w", encoding="utf-8").write(text + "\n")

    with open(f"{OUT}/pmf.csv", "w") as f:
        f.write("abs_phi_deg,P_vac,P_vac_sem,W_vac,W_vac_sem,P_wat,P_wat_sem,W_wat,W_wat_sem,dW,dW_sem,"
                "P_boltz_MACE,P_boltz_B3LYP\n")
        for i, c in enumerate(CEN):
            v, w_ = res["vacuum"], res["water"]
            f.write(f"{c:.1f},{v['P'][i]:.5g},{v['sP'][i]:.3g},{v['W'][i]:.4f},{v['sW'][i]:.4f},"
                    f"{w_['P'][i]:.5g},{w_['sP'][i]:.3g},{w_['W'][i]:.4f},{w_['sW'][i]:.4f},"
                    f"{dW[i]:.4f},{sdW[i]:.4f},{scan['MACE'][2][i]:.5g},{scan['B3LYP'][2][i]:.5g}\n")

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})

    fig, ax = plt.subplots(figsize=(6.5, 4))
    ax.bar(CEN, Pv, width=4.4, color=COL["vacuum"], alpha=0.55, label="Vacuum MD (4 × 500 ps)")
    ax.plot(scan["MACE"][0], scan["MACE"][1], color="#222222", lw=2, label="exp(−E/kT), MACE relaxed scan")
    ax.plot(scan["B3LYP"][0], scan["B3LYP"][1], color="#222222", lw=1.5, ls="--",
            label="exp(−E/kT), B3LYP/cc-pVDZ scan")
    ax.set_xlabel("|F–C–C–F dihedral| (deg)")
    ax.set_ylabel("Probability density (1/deg)")
    ax.set_xlim(0, 180)
    ax.set_xticks(range(0, 181, 30))
    ax.set_title("Boltzmann consistency: vacuum MD vs torsion profile")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_boltzmann_vacuum.png", dpi=200)
    plt.close(fig)

    fig, (ax, bx) = plt.subplots(2, 1, figsize=(6.5, 6), sharex=True, gridspec_kw={"height_ratios": [2.2, 1]})
    for name in ("vacuum", "water"):
        r = res[name]
        ok = r["P"] > 0
        ax.plot(CEN[ok], r["W"][ok], "-o", ms=3.5, lw=2, color=COL[name], label=LAB[name])
        ax.fill_between(CEN[ok], (r["W"] - r["sW"])[ok], (r["W"] + r["sW"])[ok], color=COL[name], alpha=0.2, lw=0)
    ax.plot(scan["MACE"][0], scan["MACE"][3], color="#222222", lw=1, ls=":", label="MACE torsion energy (no entropy)")
    ax.set_ylabel("W(φ) = −kT ln P (kcal/mol)")
    ax.set_ylim(-0.2, 4.5)
    ax.set_title("Free-energy profile of the F–C–C–F dihedral at 300 K")
    ax.legend(frameon=False, loc="upper right")
    ok = (res["water"]["P"] > 0) & (res["vacuum"]["P"] > 0)
    bx.axhline(0, color="#888888", lw=0.8)
    bx.plot(CEN[ok], dW[ok], "-o", ms=3.5, lw=2, color="#444444")
    bx.fill_between(CEN[ok], (dW - sdW)[ok], (dW + sdW)[ok], color="#444444", alpha=0.15, lw=0)
    bx.set_ylabel("W$_{water}$ − W$_{vac}$\n(kcal/mol)")
    bx.set_xlabel("|F–C–C–F dihedral| (deg)")
    bx.set_xlim(0, 180)
    bx.set_xticks(range(0, 181, 30))
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_pmf_vacuum_vs_water.png", dpi=200)
    plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for ax, name in zip(axs, ("vacuum", "water")):
        for rep, p in data[name].items():
            t = np.arange(1, len(p) + 1) * DT_PS
            cum = np.cumsum(np.abs(p) < 120) / np.arange(1, len(p) + 1)
            ls = {"gauche_seed1": "-", "gauche_seed2": "-.", "anti_seed3": "--", "anti_seed4": ":"}[rep]
            ax.plot(t, cum, ls=ls, lw=1.6, color=COL[name], label=rep.replace("_", " "))
        m = np.mean(res[name]["pg"])
        ax.axhline(m, color="#888888", lw=1)
        ax.text(t[-1], m + 0.01, f"pooled {m:.3f}", ha="right", va="bottom", fontsize=9)
        ax.set_title(f"{LAB[name]}: running P(gauche)")
        ax.set_xlabel("Production time (ps)")
        ax.set_ylim(0.5, 1.02)
        ax.legend(frameon=False, fontsize=8, loc="lower right")
    axs[0].set_ylabel("Cumulative P(gauche)")
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_convergence.png", dpi=200)
    plt.close(fig)
    print(f"\n저장: {OUT}/summary.txt, pmf.csv, fig_boltzmann_vacuum.png, fig_pmf_vacuum_vs_water.png, fig_convergence.png")


if __name__ == "__main__":
    main()
