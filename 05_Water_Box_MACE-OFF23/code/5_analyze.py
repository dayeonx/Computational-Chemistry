"""
Analyse the MACE-OFF23 water box and compare it with TIP3P from 04: density, RDF, O-H length and H-O-H angle,
hydrogen bonds, diffusion and the vibrational spectrum.
Input : results/nvt_eq.txt, results/dt_test.npz, results/npt.txt, results/nvt_prod.traj, results/velocities.npz,
        ../04_Water_Box_TIP3P_MD/results/nvt_prod.traj, ../04_Water_Box_TIP3P_MD/results/npt_molecular.txt
Output: images/nvt_equilibration.png, images/dt_test.png, images/npt_convergence.png, images/rdf_mace_vs_tip3p.png,
        images/geometry.png, images/msd.png, images/vibrational_spectrum.png, results/analysis.txt
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase.io import read
from ase.calculators.tip3p import rOH, angleHOH

TIP3P = '../04_Water_Box_TIP3P_MD/results/'
EXP_DENSITY = 0.997
DR = 0.05
R_COORD = 3.5
C_CM = 2.99792458e10


def mic(d, L):
    return d - L * np.round(d / L)


def structure(frames, hbonds=True):
    pos = np.array([a.get_positions() for a in frames])
    L = frames[0].cell[0, 0]
    nmol = len(frames[0]) // 3
    O, H = pos[:, 0::3], np.concatenate([pos[:, 1::3], pos[:, 2::3]], axis=1)
    own = np.concatenate([np.arange(nmol), np.arange(nmol)])
    other = own[None, :] != np.arange(nmol)[:, None]
    edges = np.arange(0, L / 2 + 1e-9, DR)
    r = 0.5 * (edges[1:] + edges[:-1])
    shell = 4 / 3 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    h_oo, h_oh, n_hb = np.zeros(len(r)), np.zeros(len(r)), []
    iu = np.triu_indices(nmol, 1)
    for f in range(len(frames)):
        d_oo = np.linalg.norm(mic(O[f][:, None] - O[f][None], L), axis=2)
        h_oo += np.histogram(d_oo[iu], edges)[0]
        v_oh = mic(H[f][None] - O[f][:, None], L)
        d_oh = np.linalg.norm(v_oh, axis=2)
        h_oh += np.histogram(d_oh[other], edges)[0]
        if hbonds:
            hb = 0
            for o_acc, h in zip(*np.nonzero((d_oh < 2.5) & other)):
                donor = mic(O[f][own[h]] - H[f][h], L)
                acc = -v_oh[o_acc, h]
                cos = donor @ acc / np.linalg.norm(donor) / np.linalg.norm(acc)
                hb += np.degrees(np.arccos(np.clip(cos, -1, 1))) > 130
            n_hb.append(2 * hb / nmol)
    V, nf = L ** 3, len(frames)
    g_oo = h_oo / (nf * nmol * (nmol - 1) / 2 / V * shell)
    g_oh = h_oh / (nf * nmol * (2 * nmol - 2) / V * shell)
    i1 = np.argmax(g_oo)
    i_min = i1 + np.argmin(g_oo[i1:int(4.0 / DR)])
    n_coord = 4 * np.pi * nmol / V * np.sum((g_oo * r ** 2 * DR)[r < R_COORD])
    j1 = np.argmax(np.where((r > 1.2) & (r < 2.5), g_oh, 0))
    return dict(r=r, g_oo=g_oo, g_oh=g_oh, peak_oo=r[i1], g_peak_oo=g_oo[i1], min_oo=r[i_min],
                n_coord=n_coord, peak_oh=r[j1], g_peak_oh=g_oh[j1], n_hb=np.array(n_hb), O=O)


nvt = np.loadtxt('results/nvt_eq.txt')
dtt = np.load('results/dt_test.npz')
npt = np.loadtxt('results/npt.txt')
frames = read('results/nvt_prod.traj', ':')
nmol = len(frames[0]) // 3
mace = structure(frames)
tip = structure(read(TIP3P + 'nvt_prod.traj', ':'), hbonds=False)
npt_tip = np.loadtxt(TIP3P + 'npt_molecular.txt')
rho_tip = npt_tip[len(npt_tip) // 2:, 4].mean()
lines = []

half = nvt[len(nvt) // 2:]
lines.append(f'NVT 2.5-5 ps: T = {half[:, 1].mean():.1f} +- {half[:, 1].std():.1f} K, Epot = {half[:, 2].mean():.4f} eV/molecule')
half = npt[len(npt) // 2:]
rho, rho_sd = half[:, 4].mean(), half[:, 4].std()
lines.append(f'NPT 5-10 ps: density = {rho:.4f} +- {rho_sd:.4f} g/cm3 (TIP3P {rho_tip:.4f}, experiment {EXP_DENSITY}), '
             f'T = {half[:, 1].mean():.1f} K, P = {half[:, 2].mean():.0f} +- {half[:, 2].std():.0f} bar')
for name, s in (('MACE', mace), ('TIP3P', tip)):
    lines.append(f'{name} O-O RDF: peak {s["peak_oo"]:.3f} A (g = {s["g_peak_oo"]:.2f}), first minimum {s["min_oo"]:.3f} A, '
                 f'coordination (r < {R_COORD} A) {s["n_coord"]:.2f}; O-H H-bond peak {s["peak_oh"]:.3f} A (g = {s["g_peak_oh"]:.2f})')
lines.append(f'MACE hydrogen bonds per molecule: {mace["n_hb"].mean():.2f} +- {mace["n_hb"].std():.2f}')

pos = np.array([a.get_positions() for a in frames]).reshape(len(frames), nmol, 3, 3)
L = frames[0].cell[0, 0]
v1, v2 = mic(pos[:, :, 1] - pos[:, :, 0], L), mic(pos[:, :, 2] - pos[:, :, 0], L)
d_oh = np.concatenate([np.linalg.norm(v1, axis=2).ravel(), np.linalg.norm(v2, axis=2).ravel()])
ang = np.degrees(np.arccos(((v1 * v2).sum(2) / np.linalg.norm(v1, axis=2) / np.linalg.norm(v2, axis=2)).ravel()))
lines.append(f'MACE O-H length {d_oh.mean():.4f} +- {d_oh.std():.4f} A (TIP3P fixed {rOH}), '
             f'H-O-H angle {ang.mean():.2f} +- {ang.std():.2f} deg (TIP3P fixed {angleHOH})')

O = mace['O']
lags = np.arange(1, len(frames) // 2)
msd = np.array([((O[k:] - O[:-k]) ** 2).sum(2).mean() for k in lags])
tau = lags * 0.1
fit = (tau >= 1) & (tau <= 5)
slope, icept = np.polyfit(tau[fit], msd[fit], 1)
D = slope / 6 * 1e-4
lines.append(f'MACE diffusion coefficient (MSD of O, 1-5 ps): D = {D * 1e5:.2f} x 10^-5 cm2/s')

vz = np.load('results/velocities.npz')
v, dt_v, m = vz['v'].astype(float), float(vz['dt_fs']), vz['masses']
v = v - v.mean(0)
win = np.hanning(len(v))[:, None, None]
spec = (m[None, :, None] * np.abs(np.fft.rfft(v * win, axis=0)) ** 2).sum((1, 2))
nu = np.fft.rfftfreq(len(v), dt_v * 1e-15) / C_CM
kern = np.exp(-0.5 * ((np.arange(-30, 31) * (nu[1] - nu[0])) / 15) ** 2)
spec = np.convolve(spec, kern / kern.sum(), mode='same')
spec /= spec.max()
peaks = {}
for name, lo, hi in (('bend', 1400, 1900), ('stretch', 2800, 4000)):
    sel = (nu > lo) & (nu < hi)
    peaks[name] = nu[sel][np.argmax(spec[sel])]
lines.append('MACE vibrational spectrum peaks: ' + ', '.join(f'{k} {v:.0f} cm-1' for k, v in peaks.items()))

dt_lines = []
for key in sorted(dtt.files, key=lambda k: float(k.split('_')[1])):
    d = dtt[key]
    e = (d[:, 1] - d[0, 1]) / nmol * 1000
    dt_lines.append((float(key.split('_')[1]), d[:, 0] / 1000, e))
open('results/analysis.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))

fig, (a1, a2) = plt.subplots(2, 1, figsize=(7, 5.5), sharex=True)
a1.plot(nvt[:, 0], nvt[:, 1], lw=0.8)
a1.axhline(300, c='k', ls='--', lw=1, label='target 300 K')
a1.set_ylabel('Temperature (K)')
a1.legend(fontsize=8)
a2.plot(nvt[:, 0], nvt[:, 2], lw=0.8, c='C2')
a2.set_ylabel('Epot (eV / molecule)')
a2.set_xlabel('Time (ps)')
fig.suptitle(f'NVT pre-equilibration ({nmol} waters, MACE-OFF23 small, Langevin 300 K)')
fig.tight_layout()
fig.savefig('images/nvt_equilibration.png', dpi=200)

fig, ax = plt.subplots(figsize=(7, 4))
for dt, t, e in dt_lines:
    ax.plot(t, e, lw=0.8, label=f'dt = {dt} fs')
ax.set_xlabel('Time (ps)')
ax.set_ylabel('E$_{tot}$ - E$_{tot}$(0) (meV / molecule)')
ax.set_title('NVE energy conservation with MACE-OFF23')
ax.legend()
fig.tight_layout()
fig.savefig('images/dt_test.png', dpi=200)

fig, ax = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
ax[0, 0].plot(npt[:, 0], npt[:, 3], lw=0.8)
ax[0, 0].set_ylabel('Volume (A$^3$)')
ax[0, 1].plot(npt[:, 0], npt[:, 1], lw=0.5, c='C3')
ax[0, 1].axhline(300, c='k', ls='--', lw=1)
ax[0, 1].set_ylabel('Temperature (K)')
ax[1, 0].plot(npt[:, 0], npt[:, 2], lw=0.4, c='C2')
ax[1, 0].axhline(1.01325, c='k', ls='--', lw=1)
ax[1, 0].set_ylabel('Pressure (bar)')
ax[1, 0].set_xlabel('Time (ps)')
ax[1, 1].plot(npt[:, 0], npt[:, 4], lw=0.8, c='C4')
ax[1, 1].axhline(rho, c='C4', ls=':', lw=1, label=f'MACE mean 5-10 ps: {rho:.3f}')
ax[1, 1].axhline(rho_tip, c='C0', ls='-.', lw=1, label=f'TIP3P (04): {rho_tip:.3f}')
ax[1, 1].axhline(EXP_DENSITY, c='k', ls='--', lw=1, label=f'experiment 300 K: {EXP_DENSITY}')
ax[1, 1].set_ylim(0.98, 1.15)
ax[1, 1].set_ylabel('Density (g/cm$^3$)')
ax[1, 1].set_xlabel('Time (ps)')
ax[1, 1].legend(fontsize=8)
fig.suptitle('NPT with MACE-OFF23 (Berendsen, 300 K, 1 atm)')
fig.tight_layout()
fig.savefig('images/npt_convergence.png', dpi=200)

fig, (b1, b2) = plt.subplots(1, 2, figsize=(11, 4))
for s, name, c in ((mace, 'MACE-OFF23', 'C3'), (tip, 'TIP3P (04)', 'C0')):
    b1.plot(s['r'], s['g_oo'], c=c, label=f'{name}: peak {s["peak_oo"]:.2f} A')
    b2.plot(s['r'], s['g_oh'], c=c, label=f'{name}: H-bond peak {s["peak_oh"]:.2f} A')
b1.set_title('O-O')
b2.set_title('O-H (other molecules)')
b1.set_ylabel('g(r)')
for b in (b1, b2):
    b.axhline(1, c='k', lw=0.5)
    b.set_xlabel('r (A)')
    b.set_xlim(0, 8)
    b.legend(fontsize=8)
fig.tight_layout()
fig.savefig('images/rdf_mace_vs_tip3p.png', dpi=200)

fig, (c1, c2) = plt.subplots(1, 2, figsize=(10, 3.8))
c1.hist(d_oh, bins=80, color='C3', density=True)
c1.axvline(rOH, c='C0', ls='--', label=f'TIP3P (fixed) {rOH} A')
c1.set_xlabel('O-H length (A)')
c1.set_title(f'MACE: {d_oh.mean():.3f} +- {d_oh.std():.3f} A')
c2.hist(ang, bins=80, color='C3', density=True)
c2.axvline(angleHOH, c='C0', ls='--', label=f'TIP3P (fixed) {angleHOH} deg')
c2.set_xlabel('H-O-H angle (deg)')
c2.set_title(f'MACE: {ang.mean():.1f} +- {ang.std():.1f} deg')
for c in (c1, c2):
    c.legend(fontsize=8)
fig.tight_layout()
fig.savefig('images/geometry.png', dpi=200)

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(tau, msd, c='C3', label='MSD of O')
ax.plot(tau[fit], slope * tau[fit] + icept, 'k--', label=f'fit 1-5 ps: D = {D * 1e5:.2f}e-5 cm$^2$/s')
ax.set_xlabel('Time lag (ps)')
ax.set_ylabel('MSD (A$^2$)')
ax.legend()
fig.tight_layout()
fig.savefig('images/msd.png', dpi=200)

fig, ax = plt.subplots(figsize=(8, 3.8))
ax.plot(nu, spec, c='C3')
for name, x in peaks.items():
    ax.annotate(f'{name}\n{x:.0f}', (x, spec[np.argmin(np.abs(nu - x))]), textcoords='offset points',
                xytext=(0, 6), ha='center', fontsize=8)
ax.set_xlim(0, 4200)
ax.set_ylim(0, 1.25)
ax.set_xlabel('Wavenumber (cm$^{-1}$)')
ax.set_ylabel('VDOS (normalised)')
ax.set_title('Vibrational density of states from velocities (MACE-OFF23, 300 K)')
fig.tight_layout()
fig.savefig('images/vibrational_spectrum.png', dpi=200)
