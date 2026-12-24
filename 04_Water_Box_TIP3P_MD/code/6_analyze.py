"""
Analyse the water box runs: temperature, NPT convergence and density, O-O and O-H RDF, hydrogen bonds, diffusion.
Input : results/nvt_eq.txt, results/npt_molecular.txt, results/npt_atomic.txt, results/nvt_prod.traj
Output: images/nvt_equilibration.png, images/npt_convergence.png, images/npt_atomic_vs_molecular.png,
        images/rdf.png, images/msd.png, results/analysis.txt, results/liquid_wrapped.traj
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase.io import read

EXP_DENSITY = 0.997
DR = 0.05

nvt = np.loadtxt('results/nvt_eq.txt')
npt = np.loadtxt('results/npt_molecular.txt')
atm = np.loadtxt('results/npt_atomic.txt')
frames = read('results/nvt_prod.traj', ':')
L = frames[0].cell[0, 0]
V = L ** 3
nmol = len(frames[0]) // 3
lines = []

half = nvt[len(nvt) // 2:]
lines.append(f'NVT 5-10 ps: T = {half[:, 1].mean():.1f} +- {half[:, 1].std():.1f} K '
             f'(ase gui T = {half[:, 2].mean():.1f} K), Epot = {half[:, 3].mean():.4f} eV/molecule')
half = npt[len(npt) // 2:]
rho, rho_sd = half[:, 4].mean(), half[:, 4].std()
lines.append(f'NPT molecular 10-20 ps: density = {rho:.4f} +- {rho_sd:.4f} g/cm3, T = {half[:, 1].mean():.1f} K, '
             f'P = {half[:, 2].mean():.0f} +- {half[:, 2].std():.0f} bar, V = {half[:, 3].mean():.1f} A3')
lines.append(f'NPT atomic scaling: density {atm[0, 4]:.4f} -> {atm[-1, 4]:.4f} g/cm3 in {atm[-1, 0]:.1f} ps, '
             f'mean P = {atm[:, 2].mean():.0f} bar')

pos = np.array([a.get_positions() for a in frames])
O, H = pos[:, 0::3], np.concatenate([pos[:, 1::3], pos[:, 2::3]], axis=1)
own_h = np.concatenate([np.arange(nmol), np.arange(nmol)])


def mic(d):
    return d - L * np.round(d / L)


edges = np.arange(0, L / 2 + 1e-9, DR)
r = 0.5 * (edges[1:] + edges[:-1])
shell = 4 / 3 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
h_oo, h_oh = np.zeros(len(r)), np.zeros(len(r))
iu = np.triu_indices(nmol, 1)
other = own_h[None, :] != np.arange(nmol)[:, None]
n_hb = []
for f in range(len(frames)):
    d_oo = np.linalg.norm(mic(O[f][:, None] - O[f][None]), axis=2)
    h_oo += np.histogram(d_oo[iu], edges)[0]
    v_oh = mic(H[f][None] - O[f][:, None])
    d_oh = np.linalg.norm(v_oh, axis=2)
    h_oh += np.histogram(d_oh[other], edges)[0]
    hb = 0
    for o_acc, h in zip(*np.nonzero((d_oh < 2.5) & other)):
        donor = mic(O[f][own_h[h]] - H[f][h])
        acc = v_oh[o_acc, h] * -1
        cos = donor @ acc / np.linalg.norm(donor) / np.linalg.norm(acc)
        if np.degrees(np.arccos(np.clip(cos, -1, 1))) > 130:
            hb += 1
    n_hb.append(2 * hb / nmol)
nf = len(frames)
g_oo = h_oo / (nf * nmol * (nmol - 1) / 2 / V * shell)
g_oh = h_oh / (nf * nmol * (2 * nmol - 2) / V * shell)

i1 = np.argmax(g_oo)
i_min = i1 + np.argmin(g_oo[i1:int(4.0 / DR)])
n_coord = 4 * np.pi * nmol / V * np.sum(g_oo[:i_min + 1] * r[:i_min + 1] ** 2 * DR)
j1 = np.argmax(np.where((r > 1.2) & (r < 2.5), g_oh, 0))
lines.append(f'O-O RDF: first peak {r[i1]:.3f} A (g = {g_oo[i1]:.2f}), first minimum {r[i_min]:.3f} A, '
             f'coordination number {n_coord:.2f}')
j2 = np.argmax(np.where(r > 2.5, g_oh, 0))
lines.append(f'O-H RDF (other molecules): H-bond peak {r[j1]:.3f} A (g = {g_oh[j1]:.2f}), '
             f'second peak {r[j2]:.3f} A (g = {g_oh[j2]:.2f})')
lines.append(f'hydrogen bonds per molecule (H...O < 2.5 A, O-H...O > 130 deg): '
             f'{np.mean(n_hb):.2f} +- {np.std(n_hb):.2f}')

lags = np.arange(1, nf // 2)
msd = np.array([((O[k:] - O[:-k]) ** 2).sum(2).mean() for k in lags])
tau = lags * 0.2
fit = (tau >= 5) & (tau <= 20)
slope, icept = np.polyfit(tau[fit], msd[fit], 1)
D = slope / 6 * 1e-4
lines.append(f'diffusion coefficient (MSD of O, 5-20 ps): D = {D * 1e5:.2f} x 10^-5 cm2/s')
open('results/analysis.txt', 'w').write('\n'.join(lines) + '\n')

last = frames[-1].copy()
r3 = last.get_positions().reshape(-1, 3, 3)
m3 = last.get_masses().reshape(-1, 3, 1)
com = (r3 * m3).sum(1) / m3.sum(1)
last.set_constraint()
last.set_positions((r3 - L * np.floor(com / L)[:, None, :]).reshape(-1, 3))
last.write('results/liquid_wrapped.traj')
print('\n'.join(lines))

fig, (a1, a2) = plt.subplots(2, 1, figsize=(7, 5.5), sharex=True)
a1.plot(nvt[:, 0], nvt[:, 1], lw=0.8, label='T (rigid water, 6N-3 dof)')
a1.plot(nvt[:, 0], nvt[:, 2], lw=0.8, label='T shown by ase gui (3N dof)')
a1.axhline(300, c='k', ls='--', lw=1, label='target 300 K')
a1.set_ylabel('Temperature (K)')
a1.legend(fontsize=8)
a2.plot(nvt[:, 0], nvt[:, 3], lw=0.8, c='C2')
a2.set_ylabel('Epot (eV / molecule)')
a2.set_xlabel('Time (ps)')
fig.suptitle(f'NVT pre-equilibration ({nmol} TIP3P waters, Langevin 300 K)')
fig.tight_layout()
fig.savefig('images/nvt_equilibration.png', dpi=200)

fig, ax = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
ax[0, 0].plot(npt[:, 0], npt[:, 3], lw=0.8)
ax[0, 0].set_ylabel('Volume (A$^3$)')
ax[0, 1].plot(npt[:, 0], npt[:, 1], lw=0.6, c='C3')
ax[0, 1].axhline(300, c='k', ls='--', lw=1)
ax[0, 1].set_ylabel('Temperature (K)')
ax[1, 0].plot(npt[:, 0], npt[:, 2], lw=0.4, c='C2')
ax[1, 0].axhline(1.01325, c='k', ls='--', lw=1)
ax[1, 0].set_ylabel('Pressure (bar)')
ax[1, 0].set_xlabel('Time (ps)')
ax[1, 1].plot(npt[:, 0], npt[:, 4], lw=0.8, c='C4')
ax[1, 1].axhline(rho, c='C4', ls=':', lw=1, label=f'mean 10-20 ps: {rho:.3f}')
ax[1, 1].axhline(EXP_DENSITY, c='k', ls='--', lw=1, label=f'experiment 300 K: {EXP_DENSITY}')
ax[1, 1].set_ylim(0.94, 1.04)
ax[1, 1].set_ylabel('Density (g/cm$^3$)')
ax[1, 1].set_xlabel('Time (ps)')
ax[1, 1].legend(fontsize=8, loc='lower right')
fig.suptitle('NPT with the molecular pressure (Berendsen, 300 K, 1 atm)')
fig.tight_layout()
fig.savefig('images/npt_convergence.png', dpi=200)

fig, (c1, c2) = plt.subplots(1, 2, figsize=(10, 4))
c1.plot(npt[:, 0], npt[:, 4], lw=0.8, c='C4', label='molecular pressure (centres scaled)')
c1.plot(atm[:, 0], atm[:, 4], lw=0.8, c='C1', label='atomic scaling pressure (O-H stretched)')
c1.axhline(EXP_DENSITY, c='k', ls='--', lw=1, label=f'experiment 300 K: {EXP_DENSITY}')
c1.set_xlabel('Time (ps)')
c1.set_ylabel('Density (g/cm$^3$)')
c1.legend(fontsize=8, loc='center right')
c2.plot(npt[:, 0], npt[:, 2], lw=0.4, c='C4', alpha=0.8, label=f'molecular: mean {npt[:, 2].mean():.0f} bar')
c2.plot(atm[:, 0], atm[:, 2], lw=0.4, c='C1', alpha=0.8, label=f'atomic scaling: mean {atm[:, 2].mean():.0f} bar')
c2.axhline(1.01325, c='k', ls='--', lw=1)
c2.set_xlabel('Time (ps)')
c2.set_ylabel('Pressure (bar)')
c2.legend(fontsize=8)
fig.suptitle('Same NPT loop, two ways of computing the pressure')
fig.tight_layout()
fig.savefig('images/npt_atomic_vs_molecular.png', dpi=200)

fig, (b1, b2) = plt.subplots(1, 2, figsize=(11, 4))
b1.plot(r, g_oo, c='C0')
b1.axvline(r[i_min], c='gray', ls=':', lw=1)
b1.set_title(f'O-O: peak {r[i1]:.2f} A, coordination {n_coord:.1f}')
b1.set_ylabel('g(r)')
b2.plot(r, g_oh, c='C3')
b2.set_title(f'O-H (other molecules): H-bond peak {r[j1]:.2f} A, second {r[j2]:.2f} A')
for b in (b1, b2):
    b.axhline(1, c='k', lw=0.5)
    b.set_xlabel('r (A)')
fig.tight_layout()
fig.savefig('images/rdf.png', dpi=200)

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(tau, msd, label='MSD of O')
ax.plot(tau[fit], slope * tau[fit] + icept, 'k--', label=f'fit 5-20 ps: D = {D * 1e5:.2f}e-5 cm$^2$/s')
ax.set_xlabel('Time lag (ps)')
ax.set_ylabel('MSD (A$^2$)')
ax.legend()
fig.tight_layout()
fig.savefig('images/msd.png', dpi=200)
