"""
Compute ΔΔG(water − vacuum) from P(gauche) and the gauche↔anti transition rate for each Langevin friction.
Input : results_compare_200ps/summary_sets.csv, results_pmf/dihedrals.npz, results_pmf/friction_dihedrals.npz
Output: results_slides/slide_values.txt
"""
import math
import os

import numpy as np

from dfe_tools import KB_KCAL, transitions

T = 300.0
KT = KB_KCAL * T
DT_PS = 0.01
OUT = "results_slides"
os.makedirs(OUT, exist_ok=True)
lines = []

sets = {}
for line in open("results_compare_200ps/summary_sets.csv").read().splitlines()[1:]:
    s, n, met, mean, sem = line.split(",")
    sets[(s, met)] = (float(mean), float(sem))


def dG(p, sp):
    g = -KT * math.log((1.0 - p) / p)
    return g, KT * sp / (p * (1.0 - p))


pv, spv = sets[("vacuum", "P_gauche")]
pw, spw = sets[("water", "P_gauche")]
gv, sgv = dG(pv, spv)
gw, sgw = dG(pw, spw)
ddg, sddg = gw - gv, math.hypot(sgv, sgw)
lines += [
    "H1  (slide 4)  ΔG = G_anti − G_gauche = −kT ln(P_anti / P_gauche), kT at 300 K",
    f"  vacuum  P(gauche) = {pv:.3f} ± {spv:.3f}   ΔG = {gv:.3f} ± {sgv:.3f} kcal/mol",
    f"  water   P(gauche) = {pw:.3f} ± {spw:.3f}   ΔG = {gw:.3f} ± {sgw:.3f} kcal/mol",
    f"  ΔΔG (water − vacuum) = {ddg:+.2f} ± {sddg:.2f} kcal/mol  ({ddg / sddg:.1f} σ)",
    "  (summary_sets.csv also lists the mean of per-replica ΔG (water 1.36); it is larger because one water replica,",
    "   anti_seed4 with P(gauche) = 0.983, gives ΔG = 2.41. The value above uses the mean P(gauche) instead.)",
    "",
]

d = np.load("results_pmf/dihedrals.npz", allow_pickle=True)["data"].item()
fr = dict(np.load("results_pmf/friction_dihedrals.npz"))
runs = {
    ("vacuum", 0.002): [v for k, v in fr.items() if k.startswith("f0.002")],
    ("vacuum", 0.01): list(d["vacuum"].values()),
    ("vacuum", 0.05): [v for k, v in fr.items() if k.startswith("f0.05")],
    ("water", 0.01): list(d["water"].values()),
}
lines.append("H3  (slide 7)  gauche <-> anti transitions per ns, mean ± SEM over 4 replicas")
rate = {}
for key, ser in runs.items():
    r = []
    for s in ser:
        p = np.asarray(s, dtype=float)
        p = p[np.isfinite(p)]
        r.append(transitions(p, DT_PS)["rate_per_ns"])
    r = np.array(r)
    rate[key] = r.mean()
    lines.append(f"  {key[0]:6s} friction {key[1]:<5} fs^-1: {r.mean():6.1f} ± {r.std(ddof=1) / np.sqrt(len(r)):4.1f}"
                 f"   (replicas: {' '.join(f'{x:.0f}' for x in r)})")
lines.append(f"  same friction 0.01: vacuum / water = {rate[('vacuum', 0.01)] / rate[('water', 0.01)]:.1f}x")

text = "\n".join(lines)
print(text)
open(os.path.join(OUT, "slide_values.txt"), "w", encoding="utf-8").write(text + "\n")
print(f"\nsaved: {OUT}/slide_values.txt")
