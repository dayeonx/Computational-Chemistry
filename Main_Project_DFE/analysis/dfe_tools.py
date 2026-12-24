"""
Shared analysis functions for DFE in vacuum and in a water box: atom detection, minimum-image geometry, conformer states, transitions and correlation functions.
Input : none (imported by the analysis scripts)
Output: none
"""
from dataclasses import dataclass

import numpy as np
from ase.geometry import find_mic

KB_KCAL = 0.0019872041
C_CM_PER_S = 2.99792458e10

GAUCHE_ANTI_BOUNDARY = 120.0
GAUCHE_CORE = (40.0, 100.0)
ANTI_CORE = 150.0


@dataclass
class DFEIndex:
    C0: int
    C1: int
    F0: int
    F1: int
    H0: tuple
    H1: tuple

    @property
    def all(self):
        return [self.C0, self.C1, self.F0, self.F1, *self.H0, *self.H1]

    @property
    def dihedral(self):
        return (self.F0, self.C0, self.C1, self.F1)


def uses_pbc(atoms):
    return bool(np.any(atoms.pbc))


def detect_dfe(atoms, ch_cut=1.25):
    sym = np.array(atoms.get_chemical_symbols())
    F = np.where(sym == "F")[0]
    C = np.where(sym == "C")[0]
    H = np.where(sym == "H")[0]
    if len(F) != 2 or len(C) != 2:
        raise ValueError(f"DFE는 F 2개, C 2개여야 한다 (찾은 개수: F {len(F)}, C {len(C)})")
    mic = uses_pbc(atoms)

    F0, F1 = sorted(F)
    C_of = {}
    for f in (F0, F1):
        d = atoms.get_distances(f, C, mic=mic)
        C_of[f] = int(C[np.argmin(d)])
    if C_of[F0] == C_of[F1]:
        raise ValueError("두 F가 같은 C에 붙어 있다: 1,1-difluoroethane 구조인지 확인")

    def h_on(c):
        d = atoms.get_distances(c, H, mic=mic)
        hs = tuple(int(h) for h in H[d < ch_cut])
        if len(hs) != 2:
            raise ValueError(f"C{c}에 결합한 H가 2개가 아니다: {hs}")
        return hs

    C0, C1 = C_of[F0], C_of[F1]
    return DFEIndex(C0=C0, C1=C1, F0=int(F0), F1=int(F1), H0=h_on(C0), H1=h_on(C1))


def wrap180(phi):
    return (np.asarray(phi) + 180.0) % 360.0 - 180.0


def dihedral_series(frames, idx):
    return np.array([wrap180(a.get_dihedral(*idx.dihedral, mic=uses_pbc(a))) for a in frames])


def geometry_series(frames, idx):
    out = {"r_CC": [], "r_CF": [], "ang_FCC": []}
    for a in frames:
        mic = uses_pbc(a)
        out["r_CC"].append(a.get_distance(idx.C0, idx.C1, mic=mic))
        out["r_CF"].append([a.get_distance(idx.C0, idx.F0, mic=mic),
                            a.get_distance(idx.C1, idx.F1, mic=mic)])
        out["ang_FCC"].append([a.get_angle(idx.F0, idx.C0, idx.C1, mic=mic),
                               a.get_angle(idx.F1, idx.C1, idx.C0, mic=mic)])
    return {k: np.array(v) for k, v in out.items()}


def populations(phi, boundary=GAUCHE_ANTI_BOUNDARY):
    g = np.abs(phi) < boundary
    return g.mean(), 1.0 - g.mean()


def delta_G(p_anti, p_gauche, T=300.0):
    if p_anti <= 0 or p_gauche <= 0:
        return np.nan
    return -KB_KCAL * T * np.log(p_anti / p_gauche)


def block_average(x, nblocks=5):
    x = np.asarray(x, dtype=float)
    n = len(x) // nblocks
    if n == 0:
        return x.mean(), np.nan
    blocks = x[: n * nblocks].reshape(nblocks, n).mean(axis=1)
    return blocks.mean(), blocks.std(ddof=1) / np.sqrt(nblocks)


def committed_states(phi, gauche_core=GAUCHE_CORE, anti_core=ANTI_CORE):
    s = np.full(len(phi), np.nan)
    cur = np.nan
    for i, p in enumerate(phi):
        ap = abs(p)
        if gauche_core[0] <= ap <= gauche_core[1]:
            cur = 1.0 if p > 0 else -1.0
        elif ap >= anti_core:
            cur = 0.0
        s[i] = cur
    return s


def transitions(phi, dt_ps):
    s = committed_states(phi)
    s = s[~np.isnan(s)]
    change = np.nonzero(np.diff(s))[0]
    prev, nxt = s[change], s[change + 1]
    g_to_a = int(np.sum((prev != 0) & (nxt == 0)))
    a_to_g = int(np.sum((prev == 0) & (nxt != 0)))
    gp_gm = int(np.sum((prev != 0) & (nxt != 0)))
    total_ns = len(s) * dt_ps / 1000.0
    n = len(change)
    seg = np.diff(np.concatenate([[0], change + 1, [len(s)]])) * dt_ps
    return {
        "n_transitions": n,
        "g_to_a": g_to_a,
        "a_to_g": a_to_g,
        "gplus_gminus": gp_gm,
        "rate_per_ns": n / total_ns if total_ns > 0 else np.nan,
        "mean_residence_ps": seg.mean() if len(seg) else np.nan,
    }


def cc_unit_vectors(frames, idx):
    v = []
    for a in frames:
        d = a.positions[idx.C1] - a.positions[idx.C0]
        if uses_pbc(a):
            d = find_mic(d, a.cell, a.pbc)[0]
        v.append(d / np.linalg.norm(d))
    return np.array(v)


def rotational_acf(frames, idx, max_lag):
    u = cc_unit_vectors(frames, idx)
    max_lag = min(max_lag, len(u) - 1)
    c = np.empty(max_lag + 1)
    for lag in range(max_lag + 1):
        dot = np.sum(u[: len(u) - lag] * u[lag:], axis=1)
        c[lag] = np.mean(1.5 * dot**2 - 0.5)
    return c


def com_msd(frames, idx, max_lag):
    m = frames[0].get_masses()[idx.all]
    com = []
    for a in frames:
        pos = a.positions[idx.all]
        if uses_pbc(a):
            pos = pos[0] + find_mic(pos - pos[0], a.cell, a.pbc)[0]
        com.append((m[:, None] * pos).sum(0) / m.sum())
    com = np.array(com)
    if uses_pbc(frames[0]):
        step = find_mic(np.diff(com, axis=0), frames[0].cell, frames[0].pbc)[0]
        com = np.vstack([com[0], com[0] + np.cumsum(step, axis=0)])
    max_lag = min(max_lag, len(com) - 1)
    return np.array([np.mean(np.sum((com[lag:] - com[: len(com) - lag]) ** 2, axis=1))
                     for lag in range(max_lag + 1)])


def diffusion_coefficient(msd, dt_ps, fit_range=(0.2, 0.8)):
    t = np.arange(len(msd)) * dt_ps
    i0, i1 = int(fit_range[0] * len(msd)), int(fit_range[1] * len(msd))
    slope = np.polyfit(t[i0:i1], msd[i0:i1], 1)[0]
    return slope / 6.0 * 1e-8


def vacf_spectrum(frames, idx, dt_fs, max_lag=None):
    m = frames[0].get_masses()[idx.all]
    v = np.array([a.get_velocities()[idx.all] for a in frames])
    n = len(v)
    max_lag = max_lag or n // 2
    acf = np.empty(max_lag)
    for lag in range(max_lag):
        dots = np.sum(v[: n - lag] * v[lag:], axis=2)
        acf[lag] = np.sum(m * dots.mean(axis=0))
    acf /= acf[0]
    win = np.hanning(2 * max_lag)[max_lag:]
    spec = np.abs(np.fft.rfft(acf * win, n=4 * max_lag))
    freq_hz = np.fft.rfftfreq(4 * max_lag, d=dt_fs * 1e-15)
    return freq_hz / C_CM_PER_S, spec, acf


def boltzmann_from_scan(phi_scan, E_scan_eV, T=300.0, grid=None):
    phi = wrap180(np.asarray(phi_scan, float))
    E = np.asarray(E_scan_eV, float) * 23.0605
    if phi.min() >= -1e-6:
        phi, E = np.concatenate([phi, -phi]), np.concatenate([E, E])
    order = np.argsort(phi)
    phi, E = phi[order], E[order]
    grid = np.linspace(-180, 180, 721) if grid is None else grid
    E_g = np.interp(grid, phi, E, period=360.0)
    w = np.exp(-(E_g - E_g.min()) / (KB_KCAL * T))
    trapz = getattr(np, "trapezoid", None) or np.trapz
    w /= trapz(w, grid)
    return grid, w
