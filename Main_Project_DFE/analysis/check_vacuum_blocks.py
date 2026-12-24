"""
Read F-C-C-F dihedrals from the friction-test trajectories and report P(gauche), anti-well depth and transition counts with 50 ps block errors.
Input : results_pmf/dihedrals.npz, ../vacuum_md/friction_test/f*/runs/*/prod.traj
Output: results_pmf/friction_dihedrals.npz (dihedral cache), printed statistics
"""
import glob
import os
import numpy as np
from ase.io.trajectory import Trajectory

KT = 0.0019872041 * 300.0
IDX = [2, 0, 1, 3]
BLOCK_PS = 50.0
DT_PS = 0.01
CACHE = "results_pmf/friction_dihedrals.npz"


def wanti(a):
    h, _ = np.histogram(a, bins=np.arange(0, 181, 5.0))
    return -KT * np.log(h[-1] / h[14]) if h[-1] > 0 and h[14] > 0 else np.nan


def stats(name, series):
    series = [np.asarray(s)[np.isfinite(s)] for s in series]
    pg_rep = [np.mean(np.abs(s) < 120) for s in series]
    blocks = []
    ntr = 0
    for s in series:
        a = np.abs(s)
        n = int(BLOCK_PS / DT_PS)
        for i in range(len(a) // n):
            blocks.append(a[i * n:(i + 1) * n])
        st = np.where((a > 40) & (a < 100), 0, np.where(a > 150, 1, -1))
        st = st[st >= 0]
        ntr += int(np.sum(st[1:] != st[:-1]))
    allp = np.abs(np.concatenate(series))
    pgb = np.array([np.mean(b < 120) for b in blocks])
    wab = np.array([wanti(b) for b in blocks])
    ps = len(allp) * DT_PS
    print(f"[{name}] {len(series)}개, 합계 {ps:.0f} ps, 전이 {ntr}회")
    print("   replica P(gauche):", " ".join(f"{p:.3f}" for p in pg_rep))
    print(f"   P(gauche) = {np.mean(allp < 120):.3f}  ± {pgb.std(ddof=1)/np.sqrt(len(pgb)):.3f} (블록 {len(pgb)}개)"
          f"  / replica SEM {np.std(pg_rep, ddof=1)/np.sqrt(len(pg_rep)):.3f}")
    wb = wab[np.isfinite(wab)]
    print(f"   anti 우물 W = {wanti(allp):.2f}  ± {wb.std(ddof=1)/np.sqrt(len(wb)):.2f} (블록)")
    return allp


d = np.load("results_pmf/dihedrals.npz", allow_pickle=True)["data"].item()
vac = d[[k for k in d if k.lower().startswith("vac")][0]]
orig = [np.asarray(v) for v in vac.values()]
a1 = stats("원래 진공 MD (friction 0.01)", orig)

if os.path.exists(CACHE):
    fr = dict(np.load(CACHE))
else:
    fr = {}
for f in sorted(glob.glob("../vacuum_md/friction_test/f*/runs/*/prod.traj")):
    key = f.split("/")[3] + "_" + f.split("/")[5]
    out = list(fr.get(key, []))
    nbad = 0
    try:
        t = Trajectory(f)
        for i in range(len(out), len(t)):
            try:
                p = t[i].get_dihedral(*IDX)
                out.append(p - 360 if p > 180 else p)
            except Exception:
                out.append(np.nan)
                nbad += 1
    except Exception as e:
        print(f"  {key}: 궤적 열기 실패 ({e})")
    if nbad:
        print(f"  {key}: 읽지 못한 프레임 {nbad}개 건너뜀")
    fr[key] = np.array(out)
np.savez(CACHE, **fr)
for g in ["f0.002", "f0.05"]:
    stats(f"마찰 테스트 {g}", [v for k, v in fr.items() if k.startswith(g)])
a3 = stats("전부 합침 (원래 + 마찰 테스트)", orig + list(fr.values()))
