"""
Plot the gauche F-C-C-F angle by method (vacuum vs water) and the gauche↔anti transition rate against Langevin friction.
Input : results_pmf/dihedrals.npz, results_pmf/friction_dihedrals.npz, results_compare_200ps/summary_sets.csv
Output: results_slides/fig_gauche_angle_methods.png, results_slides/fig_friction_vs_rate.png
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from dfe_tools import transitions

OUT = "results_slides"
os.makedirs(OUT, exist_ok=True)
DT_PS = 0.01

C_VAC = "#257de0"
C_WAT = "#f47230"
INK = "#191919"
INK2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"

plt.rcParams.update({
    "font.size": 13,
    "axes.edgecolor": AXIS,
    "axes.labelcolor": INK2,
    "xtick.color": INK2,
    "ytick.color": INK2,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def rate_per_ns(series):
    rates = []
    for s in series:
        p = np.asarray(s, dtype=float)
        p = p[np.isfinite(p)]
        rates.append(transitions(p, DT_PS)["rate_per_ns"])
    rates = np.array(rates)
    return rates.mean(), rates.std(ddof=1) / np.sqrt(len(rates)), rates


d = np.load("results_pmf/dihedrals.npz", allow_pickle=True)["data"].item()
fr = dict(np.load("results_pmf/friction_dihedrals.npz"))
runs = {
    ("vacuum", 0.002): [v for k, v in fr.items() if k.startswith("f0.002")],
    ("vacuum", 0.01): list(d["vacuum"].values()),
    ("vacuum", 0.05): [v for k, v in fr.items() if k.startswith("f0.05")],
    ("water", 0.01): list(d["water"].values()),
}
res = {}
for key, ser in runs.items():
    m, e, r = rate_per_ns(ser)
    res[key] = (m, e)
    print(f"{key[0]:6s} friction {key[1]:<5}: {m:6.1f} ± {e:4.1f} /ns  (replica: {' '.join(f'{x:.0f}' for x in r)})")

fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=200)
fx = [0.002, 0.01, 0.05]
vm = [res[("vacuum", f)][0] for f in fx]
ve = [res[("vacuum", f)][1] for f in fx]
wm, we = res[("water", 0.01)]

ax.axvline(0.01, color=AXIS, lw=1, ls="--", zorder=0)
ax.text(0.0105, 3, "friction used\nin all runs", color=INK2, fontsize=10, va="bottom")
ax.plot(fx, vm, "-", color=C_VAC, lw=2, zorder=2)
ax.errorbar(fx, vm, yerr=ve, fmt="o", ms=9, color=C_VAC, mec="white", mew=1.5,
            ecolor=C_VAC, elinewidth=1.5, capsize=0, zorder=3, label="Vacuum")
ax.errorbar([0.01], [wm], yerr=[we], fmt="o", ms=9, color=C_WAT, mec="white", mew=1.5,
            ecolor=C_WAT, elinewidth=1.5, capsize=0, zorder=3, label="Water")
for f, m in zip(fx, vm):
    ax.annotate(f"{m:.0f}", (f, m), xytext=(0, 11), textcoords="offset points",
                ha="center", color=INK, fontsize=11)
ax.annotate(f"{wm:.0f}", (0.01, wm), xytext=(-12, 0), textcoords="offset points",
            ha="right", va="center", color=INK, fontsize=11)
ax.annotate("", xy=(0.0128, wm + we + 2), xytext=(0.0128, vm[1] - ve[1] - 2),
            arrowprops=dict(arrowstyle="->", color=INK2, lw=1.2))
ax.text(0.0136, (wm + vm[1]) / 2, f"water: {vm[1] / wm:.1f}× slower\nat the same friction",
        color=INK, fontsize=10.5, va="center")
ax.set_xscale("log")
ax.set_xlim(0.0013, 0.08)
ax.set_xticks(fx)
ax.set_xticklabels(["0.002", "0.01", "0.05"])
ax.minorticks_off()
ax.set_ylim(0, 145)
ax.yaxis.grid(True, color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.set_xlabel("Langevin friction (fs$^{-1}$)")
ax.set_ylabel("gauche ↔ anti transitions (per ns)")
ax.legend(loc="upper right", frameon=False, fontsize=11)
fig.tight_layout()
fig.savefig(f"{OUT}/fig_friction_vs_rate.png")
plt.close(fig)

sets = {}
for line in open("results_compare_200ps/summary_sets.csv").read().splitlines()[1:]:
    s, n, met, mean, sem = line.split(",")
    sets[(s, met)] = (float(mean), float(sem))
vmd = sets[("vacuum", "phi_gauche_mean")]
wmd = sets[("water", "phi_gauche_mean")]

rows = [
    ("B3LYP/cc-pVDZ, optimized", "vac", 71.43, 0.0, False),
    ("MACE-OFF23, optimized", "vac", 70.975, 0.0, False),
    ("MACE MD, 300 K", "vac", vmd[0], vmd[1], True),
    ("MACE MD + 60 H$_2$O, 300 K", "wat", wmd[0], wmd[1], True),
]
ypos = [6.2, 5.2, 4.2, 0.4]

fig, ax = plt.subplots(figsize=(8.4, 4.6), dpi=200)
for (name, env, val, err, md), y in zip(rows, ypos):
    c = C_VAC if env == "vac" else C_WAT
    if err > 0:
        ax.errorbar(val, y, xerr=err, fmt="none", ecolor=c, elinewidth=1.5, zorder=2)
    ax.plot(val, y, "o", ms=11, mfc=c if md else "white", mec=c, mew=2, zorder=3)
    ax.annotate(f"{val:.1f}°", (val, y), xytext=(10, 0), textcoords="offset points",
                va="center", color=INK, fontsize=11.5)
ax.set_yticks(ypos)
ax.set_yticklabels([r[0] for r in rows], color=INK)
ax.text(-0.01, 6.85, "Vacuum", transform=ax.get_yaxis_transform(), ha="right",
        color=C_VAC, fontsize=13, fontweight="bold")
ax.text(-0.01, 3.05, "Water", transform=ax.get_yaxis_transform(), ha="right",
        color=C_WAT, fontsize=13, fontweight="bold")
ax.axhline(3.3, color=GRID, lw=1)
dphi = wmd[0] - vmd[0]
ax.annotate("", xy=(wmd[0], 0.95), xytext=(vmd[0], 3.75),
            arrowprops=dict(arrowstyle="->", color=INK2, lw=1.2, ls=(0, (3, 2))))
ax.text(71.4, 1.95, f"MD: {dphi:+.1f}°".replace("-", "−"), color=INK, fontsize=11.5)
ax.set_xlim(64.5, 77)
ax.set_ylim(-0.2, 7.1)
ax.xaxis.grid(True, color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.set_xlabel("gauche F–C–C–F dihedral (°)")
h1, = ax.plot([], [], "o", ms=9, mfc="white", mec=INK2, mew=2, label="energy minimum (0 K)")
h2, = ax.plot([], [], "o", ms=9, mfc=INK2, mec=INK2, mew=2, label="MD average (300 K)")
ax.legend(handles=[h1, h2], loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2,
          frameon=False, fontsize=10.5)
fig.tight_layout()
fig.savefig(f"{OUT}/fig_gauche_angle_methods.png")
plt.close(fig)
print(f"저장: {OUT}/fig_friction_vs_rate.png, {OUT}/fig_gauche_angle_methods.png")
