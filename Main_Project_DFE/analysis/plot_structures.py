"""
Draw ball-and-stick figures with matplotlib: gauche/anti structures, the water box, C-F bond dipoles and a vacuum/water gauche overlay.
Input : ../dft_input/dfe_gauche_final_cc-pVDZ.traj, ../dft_input/relaxed_scan_b3lyp/scan.traj, gauche_seed1 prod.traj of vacuum and water MD
Output: results_slides/fig_struct_gauche_anti.png, fig_struct_water_box.png, fig_struct_dipole.png, fig_struct_overlay.png
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from ase.io import read
from ase.io.trajectory import Trajectory

OUT = "results_slides"
os.makedirs(OUT, exist_ok=True)
BASE = ".."
IDX = [2, 0, 1, 3]

ECOL = {"C": "#5a5a5a", "H": "#f4f4f4", "F": "#8fd14f", "O": "#e8393a"}
ERAD = {"C": 0.36, "H": 0.24, "F": 0.34, "O": 0.34}
BONDMAX = {("C", "C"): 1.75, ("C", "F"): 1.6, ("C", "H"): 1.25, ("H", "O"): 1.25}
C_VAC = "#257de0"
C_WAT = "#f47230"
INK = "#191919"
INK2 = "#666666"
plt.rcParams.update({"font.size": 13})


def unit(v):
    return v / np.linalg.norm(v)


def mol_frame(pos):
    ex = unit(pos[1] - pos[0])
    v = pos[2] - pos[0]
    ey = unit(v - np.dot(v, ex) * ex)
    ez = np.cross(ex, ey)
    return (pos - 0.5 * (pos[0] + pos[1])) @ np.array([ex, ey, ez]).T


def view(p, w, up=(0, 1, 0)):
    w = unit(np.asarray(w, float))
    u = np.asarray(up, float)
    u = unit(u - np.dot(u, w) * w)
    r = np.cross(u, w)
    return np.c_[p @ r, p @ u, p @ w]


def find_bonds(sym, pos):
    b = []
    for i in range(len(sym)):
        for j in range(i + 1, len(sym)):
            key = tuple(sorted((sym[i], sym[j])))
            if key in BONDMAX and np.linalg.norm(pos[i] - pos[j]) < BONDMAX[key]:
                b.append((i, j))
    return b


def blend(c, tint, f):
    a = np.array(matplotlib.colors.to_rgb(c))
    t = np.array(matplotlib.colors.to_rgb(tint))
    return tuple((1 - f) * a + f * t)


def draw(ax, sym, scr, bonds, alpha=1.0, scale=1.0, tint=None, tf=0.0, zshift=0.0, bw=7.0):
    col = [blend(ECOL[s], tint, tf) if tint else ECOL[s] for s in sym]
    for i, j in bonds:
        m = 0.5 * (scr[i] + scr[j])
        for a, c in ((i, col[i]), (j, col[j])):
            z = 0.5 * (scr[a, 2] + m[2]) + zshift
            ax.plot([scr[a, 0], m[0]], [scr[a, 1], m[1]], color="#333333", lw=bw * scale + 2.2,
                    solid_capstyle="butt", alpha=alpha, zorder=z)
            ax.plot([scr[a, 0], m[0]], [scr[a, 1], m[1]], color=c, lw=bw * scale,
                    solid_capstyle="butt", alpha=alpha, zorder=z + 1e-4)
    for k, s in enumerate(sym):
        x, y, z = scr[k]
        r = ERAD[s] * scale
        ax.add_patch(Circle((x, y), r, fc=col[k], ec="#333333", lw=1.2, alpha=alpha, zorder=z + 0.3 + zshift))
        ax.add_patch(Circle((x - 0.3 * r, y + 0.3 * r), 0.35 * r, fc="white", ec="none",
                            alpha=0.45 * alpha, zorder=z + 0.31 + zshift))


def finish(ax):
    ax.set_aspect("equal")
    ax.axis("off")


gau = read(f"{BASE}/dft_input/dfe_gauche_final_cc-pVDZ.traj")
scan = read(f"{BASE}/dft_input/relaxed_scan_b3lyp/scan.traj", ":")
anti = min(scan, key=lambda a: abs(abs(a.get_dihedral(*IDX) - 180)))
sym = gau.get_chemical_symbols()
print(f"gauche φ = {gau.get_dihedral(*IDX):.2f}°, anti φ = {anti.get_dihedral(*IDX):.2f}°")

W_SAW = (-0.55, 0.35, 1.0)

fig, axs = plt.subplots(1, 2, figsize=(8.0, 4.0), dpi=220)
for ax, at, name in [(axs[0], gau, "gauche"), (axs[1], anti, "anti")]:
    p = mol_frame(at.get_positions())
    scr = view(p, W_SAW)
    draw(ax, sym, scr, find_bonds(sym, p))
    phi = abs(at.get_dihedral(*IDX))
    phi = 360 - phi if phi > 180 else phi
    ax.text(0.5, -0.02, f"{name}  (φ = {phi:.0f}°)", transform=ax.transAxes, ha="center",
            va="top", fontsize=15, color=INK)
    ax.set_xlim(-2.4, 2.4)
    ax.set_ylim(-2.0, 2.3)
    finish(ax)
fig.text(0.5, 0.97, "F–C–C–F dihedral φ  ·  B3LYP/cc-pVDZ optimized", ha="center", va="top",
         color=INK2, fontsize=11)
hs = [plt.Line2D([], [], ls="none", marker="o", ms=10, mfc=ECOL[s], mec="#333333", label=s)
      for s in ["C", "F", "H"]]
fig.legend(handles=hs, loc="upper right", ncol=3, frameon=False, fontsize=11,
           handletextpad=0.2, columnspacing=0.9)
fig.subplots_adjust(left=0.02, right=0.98, top=0.9, bottom=0.12, wspace=0.05)
fig.savefig(f"{OUT}/fig_struct_gauche_anti.png")
plt.close(fig)

MU_GAUCHE = np.linalg.norm([0.000026, -0.840582, -0.485349]) * 2.541746
fig, axs = plt.subplots(1, 2, figsize=(8.0, 4.2), dpi=220)
for ax, at, name in [(axs[0], gau, "gauche"), (axs[1], anti, "anti")]:
    p = mol_frame(at.get_positions())
    scr = view(p, W_SAW)
    draw(ax, sym, scr, find_bonds(sym, p), alpha=0.55)
    tot = np.zeros(2)
    for c, f in [(0, 2), (1, 3)]:
        d = scr[f, :2] - scr[c, :2]
        tot += unit(p[f] - p[c]) @ np.array([view(np.eye(3), W_SAW)[k, :2] for k in range(3)])
        ax.annotate("", xy=scr[c, :2] + 1.05 * d, xytext=scr[c, :2] + 0.1 * d,
                    arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.6, mutation_scale=14), zorder=50)
    if np.linalg.norm(tot) > 0.2:
        ax.annotate("", xy=1.2 * tot, xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color="#c0392b", lw=4, mutation_scale=26), zorder=60)
        label = f"net dipole {MU_GAUCHE:.1f} D"
    else:
        label = "net dipole 0 D (cancel)"
    ax.text(0.5, -0.02, f"{name}\n{label}", transform=ax.transAxes, ha="center", va="top",
            fontsize=14, color=INK, linespacing=1.4)
    ax.set_xlim(-2.4, 2.4)
    ax.set_ylim(-2.0, 2.4)
    finish(ax)
fig.text(0.5, 0.97, "black: C–F bond dipoles (toward F, δ−)  ·  red: their sum  ·  μ from B3LYP/cc-pVDZ",
         ha="center", va="top", color=INK2, fontsize=10.5)
fig.subplots_adjust(left=0.02, right=0.98, top=0.9, bottom=0.17, wspace=0.05)
fig.savefig(f"{OUT}/fig_struct_dipole.png")
plt.close(fig)
print(f"gauche 쌍극자 (B3LYP/cc-pVDZ) = {MU_GAUCHE:.2f} D")

box = Trajectory(f"{BASE}/water_md/nvt_prod/gauche_seed1/prod.traj")[-1]
L = box.cell.lengths()[0]
P = box.get_positions()
S = box.get_chemical_symbols()
cen = P[:8].mean(axis=0)
Q = P - cen
Q[:8] = Q[:8] - L * np.round((Q[:8] - Q[0]) / L)
for o in [i for i, s in enumerate(S) if s == "O"]:
    Q[o] -= L * np.round(Q[o] / L)
    for h in (o + 1, o + 2):
        Q[h] = Q[o] + (Q[h] - Q[o]) - L * np.round((Q[h] - Q[o]) / L)
ex = unit(Q[1] - Q[0])
v = Q[2] - Q[0]
ey = unit(v - np.dot(v, ex) * ex)
R = np.array([ex, ey, np.cross(ex, ey)])
Qm = Q @ R.T
W_BOX = (-0.45, 0.4, 1.0)
scr = view(Qm, W_BOX)
fig, ax = plt.subplots(figsize=(6.0, 6.0), dpi=220)
wat = list(range(8, len(S)))
bw = [(i, j) for (i, j) in find_bonds(S, Q) if i >= 8 and j >= 8 and abs(i - j) <= 2]
draw(ax, [S[i] for i in wat], scr[wat], [(i - 8, j - 8) for i, j in bw], alpha=0.28, scale=0.75, bw=4)
draw(ax, S[:8], scr[:8], find_bonds(S[:8], Q[:8]), scale=1.1, zshift=100)
corners = np.array([[i, j, k] for i in (-.5, .5) for j in (-.5, .5) for k in (-.5, .5)]) * L
cs = view(corners @ R.T, W_BOX)
for a in range(8):
    for b in range(a + 1, 8):
        if np.sum(np.abs(corners[a] - corners[b]) > 1e-6) == 1:
            ax.plot(cs[[a, b], 0], cs[[a, b], 1], color="#9a9a9a", lw=1, ls=(0, (4, 3)), zorder=-50)
ax.text(0.5, 0.02, f"1 DFE + 60 H$_2$O,  L = {L:.2f} Å,  0.997 g/cm$^3$  (MD snapshot, 300 K)",
        transform=ax.transAxes, ha="center", color=INK2, fontsize=11)
finish(ax)
fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
fig.savefig(f"{OUT}/fig_struct_water_box.png")
plt.close(fig)

TARGET = {"vacuum": (f"{BASE}/vacuum_md/runs/gauche_seed1/prod.traj", 73.32, 1.3935),
          "water": (f"{BASE}/water_md/nvt_prod/gauche_seed1/prod.traj", 66.52, 1.4061)}
rep = {}
for name, (path, phi0, rcf0) in TARGET.items():
    t = Trajectory(path)
    best, score = None, 1e9
    for i in range(0, min(len(t), 20000), 5):
        a = t[i][:8]
        phi = a.get_dihedral(*IDX)
        phi = phi - 360 if phi > 180 else phi
        if abs(phi - phi0) > 0.5:
            continue
        rcf = 0.5 * (a.get_distance(0, 2) + a.get_distance(1, 3))
        sc = abs(rcf - rcf0)
        if sc < score:
            best, score = a.copy(), sc
    rep[name] = best
    print(f"{name}: 대표 프레임 φ = {best.get_dihedral(*IDX):.1f}°, r(C–F) 평균 {0.5 * (best.get_distance(0, 2) + best.get_distance(1, 3)):.4f} Å")

W_NEW = (-1.0, -0.06, -0.10)
fig, ax = plt.subplots(figsize=(6.0, 6.0), dpi=220)
ang = {}
for name, tint, zs in [("vacuum", C_VAC, 0), ("water", C_WAT, 0.05)]:
    a = rep[name]
    p = mol_frame(a.get_positions())
    scr = view(p, W_NEW)
    draw(ax, sym, scr, find_bonds(sym, p), alpha=0.8, scale=0.6, tint=tint, tf=0.8, zshift=zs, bw=6)
    a_front = np.degrees(np.arctan2(*(scr[2, :2] - scr[0, :2])[::-1]))
    a_back = np.degrees(np.arctan2(*(scr[3, :2] - scr[1, :2])[::-1]))
    ang[name] = (a_front, a_back, abs(a.get_dihedral(*IDX)))
for name, tint, rad in [("vacuum", C_VAC, 1.75), ("water", C_WAT, 1.45)]:
    a_front, a_back, phi = ang[name]
    t = np.radians(np.linspace(a_front, a_back, 60))
    ax.plot(rad * np.cos(t), rad * np.sin(t), color=tint, lw=2.5, zorder=300)
    tm = np.radians(0.5 * (a_front + a_back))
    ax.text((rad + 0.32) * np.cos(tm), (rad + 0.32) * np.sin(tm), f"{phi:.0f}°", color=tint,
            fontsize=15, fontweight="bold", ha="center", va="center", zorder=301)
hs = [plt.Line2D([], [], ls="none", marker="o", ms=11, mfc=c, mec="#333333", label=l)
      for c, l in [(blend(ECOL["C"], C_VAC, 0.8), "vacuum MD (mean 73.3°)"),
                   (blend(ECOL["C"], C_WAT, 0.8), "water MD (mean 66.5°)")]]
ax.legend(handles=hs, loc="upper left", frameon=False, fontsize=11.5)
ax.text(0.5, 0.01, "Newman view along C–C  ·  large spheres = F (front F aligned)\nrepresentative 300 K MD frames",
        transform=ax.transAxes, ha="center", color=INK2, fontsize=10.5, linespacing=1.4)
ax.set_xlim(-2.6, 2.6)
ax.set_ylim(-2.4, 2.8)
finish(ax)
fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
fig.savefig(f"{OUT}/fig_struct_overlay.png")
plt.close(fig)
print(f"저장: {OUT}/fig_struct_gauche_anti.png, fig_struct_dipole.png, fig_struct_water_box.png, fig_struct_overlay.png")
