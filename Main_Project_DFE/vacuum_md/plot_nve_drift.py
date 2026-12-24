"""
Plot total-energy conservation in the 20 ps NVE runs after the vacuum production MD and fit the drift.
Input : runs/*/vacf_nve.log, runs/*/settings.json
Output: results_nve/fig_nve_drift.png, results_nve/summary.txt
"""
import glob
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = "results_nve"
os.makedirs(OUT, exist_ok=True)

runs = sorted(glob.glob("runs/*/vacf_nve.log"))
fig, ax = plt.subplots(figsize=(6.5, 4.0))
lines = ["NVE 에너지 보존 (진공 생산 MD 뒤 20 ps, 단위 meV)", ""]
drifts = []
for path in runs:
    name = os.path.basename(os.path.dirname(path))
    st = json.load(open(os.path.join(os.path.dirname(path), "settings.json")))
    t, et, ep, ek, T = np.loadtxt(path, skiprows=1, unpack=True)
    de = (et - et.mean()) * 1000.0
    slope = np.polyfit(t, de, 1)[0]
    drifts.append(slope)
    nb = 500
    k = len(de) // nb
    tb = t[: k * nb].reshape(k, nb).mean(1)
    eb = de[: k * nb].reshape(k, nb).mean(1)
    ax.plot(tb, eb, "-o", ms=3, lw=1.2, label=f"{name}: {slope:+.2f} meV/ps")
    lines.append(f"{name:14s} dt {st['dt']} fs {st['dtype']}  drift {slope:+.3f} meV/ps, "
                 f"Etot 흔들림 std {de.std():.2f}, Ekin std {ek.std() * 1000:.1f}, <T> {T.mean():.0f} K")

lines.append("")
lines.append(f"drift 절댓값 최대 {np.max(np.abs(drifts)):.3f} meV/ps")
ax.axhline(0, color="#888888", lw=0.8)
ax.set_ylim(-5, 5)
ax.text(0.01, 0.03, "kT(300 K) = 25.9 meV;  instantaneous std 2–6 meV (not shown)",
        transform=ax.transAxes, fontsize=8, color="#555555")
ax.set_xlabel("time in NVE (ps)")
ax.set_ylabel("E$_{tot}$ − ⟨E$_{tot}$⟩ (meV), 0.5 ps mean")
ax.set_title("Energy conservation in NVE (dt = 1 fs, vacuum)")
ax.legend(frameon=False, fontsize=8.5, loc="upper right", ncol=2)
ax.grid(alpha=0.3)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(f"{OUT}/fig_nve_drift.png", dpi=200)

open(f"{OUT}/summary.txt", "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
print(f"저장: {OUT}/fig_nve_drift.png, {OUT}/summary.txt")
