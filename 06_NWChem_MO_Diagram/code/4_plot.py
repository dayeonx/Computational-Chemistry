"""
Plot the basis-set convergence, the MO energy diagrams of H2, HF, HCl, HBr and CH4, and xz-plane slices of their orbitals.
Input : results/basis_convergence.txt, results/mo_{molecule}.txt, results/orbital_slices_diatomics.npz,
        results/orbital_slices_CH4.npz
Output: images/basis_convergence.png, images/mo_diagram_H2_HF.png, images/mo_diagram_HX.png, images/mo_diagram_CH4.png,
        images/orbitals_H2_HF.png, images/orbitals_HX.png, images/orbitals_CH4.png
"""
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mo_tools import EXPERIMENT

OCC, VIRT, FRONT = '#257de0', '#8c8c8c', '#f47230'
BASES = ['cc-pVDZ', 'cc-pVTZ', 'cc-pVQZ']
DIATOMICS = ['H2', 'HF', 'HCl', 'HBr']
NAMES = {'H2': 'H$_2$', 'HF': 'HF', 'HCl': 'HCl', 'HBr': 'HBr', 'CH4': 'CH$_4$'}


def read_table(name):
    rows = []
    for line in open(f'results/mo_{name}.txt').read().splitlines()[2:]:
        m = re.match(r'(\d+)\s+(\S+)\s+(\S+)\s+(.*?)( HOMO| LUMO)?$', line)
        rows.append(dict(index=int(m.group(1)), occ=float(m.group(2)), energy=float(m.group(3)),
                         ao=m.group(4), tag=(m.group(5) or '').strip()))
    return rows


def pretty(ao):
    return re.sub(r'([spdf])([xyz]+)', lambda m: f'{m.group(1)}$_{{{m.group(2)}}}$', ao)


def merge_axes(ao):
    weight = {}
    for item in ao.split(', '):
        key, pct = item.rsplit(' ', 1)
        key = re.sub(r' p[xyz]$', ' p', key)
        weight[key] = weight.get(key, 0) + float(pct.rstrip('%'))
    return ', '.join(f'{k} {v:.0f}%' for k, v in sorted(weight.items(), key=lambda kv: -kv[1]))


def levels(rows, tol=0.02):
    groups = []
    for r in rows:
        if groups and abs(groups[-1][0]['energy'] - r['energy']) < tol:
            groups[-1].append(r)
        else:
            groups.append([r])
    return groups


def ladder(ax, rows, x0=0.0, width=0.5, text=True, emin=-40, extra=2):
    lumo = [r['index'] for r in rows if r['tag'] == 'LUMO'][0]
    groups = [g for g in levels([r for r in rows if r['energy'] > emin]) if g[0]['index'] <= lumo + extra]
    shown = [r for g in groups for r in g]
    for g in groups:
        n, e = len(g), g[0]['energy']
        w = width / n - 0.04
        front = any(r['tag'] for r in g)
        for k, r in enumerate(g):
            left = x0 + k * width / n
            colour = FRONT if front else (OCC if r['occ'] > 1 else VIRT)
            ax.plot([left, left + w], [e, e], c=colour, lw=2.2, solid_capstyle='butt')
            if r['occ'] > 1:
                c = left + w / 2
                ax.annotate('', (c - 0.03, e + 0.9), (c - 0.03, e - 0.9),
                            arrowprops=dict(arrowstyle='-|>', lw=0.8, color='#191919', mutation_scale=7))
                ax.annotate('', (c + 0.03, e - 0.9), (c + 0.03, e + 0.9),
                            arrowprops=dict(arrowstyle='-|>', lw=0.8, color='#191919', mutation_scale=7))
        if text:
            tag = ' / '.join(sorted({r['tag'] for r in g if r['tag']}))
            idx = ', '.join(str(r['index']) for r in g)
            ao = merge_axes(g[0]['ao']) if n > 1 else g[0]['ao']
            label = f'MO {idx}  {e:.2f} eV' + (f'  {tag}' if tag else '') + f'\n{pretty(ao)}'
            ax.text(x0 + width + 0.08, e, label, va='center', fontsize=7.5)
    return shown


def diagram_axes(ax, title):
    ax.set_title(title)
    ax.set_xticks([])
    for side in ('top', 'right', 'bottom'):
        ax.spines[side].set_visible(False)
    ax.set_ylabel('Orbital energy (eV)')


def orbital(ax, x, z, s, atoms_z, title, labels, lim=3.0, transpose=True):
    vmax = np.abs(s).max() * 0.6
    X, Z = np.meshgrid(x, z, indexing='ij')
    ax.pcolormesh(Z, X, s, cmap='RdBu_r', vmin=-vmax, vmax=vmax, shading='auto')
    lv = vmax * np.array([0.1, 0.3, 0.6])
    ax.contour(Z, X, s, levels=np.concatenate([-lv[::-1], lv]), colors='k', linewidths=0.4)
    for zz, lab in zip(atoms_z, labels):
        ax.plot(zz, 0, 'ko', ms=3)
        ax.text(zz, -0.35, lab, ha='center', va='top', fontsize=8)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect('equal')
    ax.set_title(title, fontsize=9)
    ax.set_xticks([])
    ax.set_yticks([])


def in_plane(npz, name, degenerate):
    slices = np.array([npz[f'{name}_{k}'] for k in degenerate])
    gram = np.einsum('ixy,jxy->ij', slices, slices)
    weights = np.linalg.eigh(gram)[1][:, -1]
    return np.tensordot(weights, slices, axes=1)


conv = [line.split() for line in open('results/basis_convergence.txt').read().splitlines()[1:]]
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
for i, name in enumerate(DIATOMICS):
    rows = [r for r in conv if r[0] == name]
    e = np.array([float(r[2]) for r in rows])
    d = np.array([float(r[4]) for r in rows])
    h = np.array([float(r[5]) for r in rows])
    ax[0].plot(BASES, (e - e[-1]) * 1000, 'o-', c=f'C{i}', label=NAMES[name])
    ax[1].plot(BASES, (d - EXPERIMENT[name]['bond']) * 1000, 'o-', c=f'C{i}', label=NAMES[name])
    ax[2].plot(BASES, h, 'o-', c=f'C{i}', label=NAMES[name])
ax[0].set_ylabel('E - E(cc-pVQZ) (meV)')
ax[0].set_yscale('symlog', linthresh=10)
ax[1].axhline(0, c='k', ls='--', lw=1)
ax[1].set_ylabel('Bond length - experiment (mA)')
ax[2].set_ylabel('HOMO energy (eV)')
for a in ax:
    a.legend(fontsize=8)
fig.suptitle('Basis-set convergence, B3LYP (BFGS-optimised at each basis)')
fig.tight_layout()
fig.savefig('images/basis_convergence.png', dpi=200)

fig, ax = plt.subplots(1, 2, figsize=(11, 6))
for a, name in zip(ax, ['H2', 'HF']):
    rows = read_table(name)
    ladder(a, rows)
    diagram_axes(a, f'{NAMES[name]}, B3LYP/cc-pVTZ')
    a.set_xlim(-0.1, 2.4)
ax[1].text(0, -35, f'F 1s core (MO 1, {read_table("HF")[0]["energy"]:.0f} eV) not shown', fontsize=7.5, c='#666666')
fig.tight_layout()
fig.savefig('images/mo_diagram_H2_HF.png', dpi=200)

fig, ax = plt.subplots(figsize=(9, 6))
for i, name in enumerate(['HF', 'HCl', 'HBr']):
    rows = read_table(name)
    homo = [r['index'] for r in rows if r['tag'] == 'HOMO'][0]
    rows = [r for r in rows if homo - 4 <= r['index'] <= homo + 1]
    ladder(ax, rows, x0=1.3 * i, width=0.6, text=False, emin=-60, extra=0)
    for r in rows:
        if r['tag'] == 'LUMO' or r['index'] in (homo, homo - 2, homo - 3):
            name_mo = {homo + 1: 'σ* (LUMO)', homo: 'π (HOMO)', homo - 2: 'σ', homo - 3: 'ns'}[r['index']]
            ax.text(1.3 * i + 0.65, r['energy'], f'{name_mo} {r["energy"]:.1f}', va='center', fontsize=7.5)
    ie = EXPERIMENT[name]['ie']
    ax.plot([1.3 * i, 1.3 * i + 0.6], [-ie, -ie], c='k', ls=':', lw=1)
    ax.text(1.3 * i + 0.3, 0.6, NAMES[name], ha='center', va='bottom', fontsize=11)
ax.plot([], [], c='k', ls=':', lw=1, label='- (experimental ionisation energy)')
ax.legend(loc='lower right', fontsize=8)
diagram_axes(ax, 'Valence MOs of HF, HCl and HBr (B3LYP/cc-pVTZ)')
ax.set_xlim(-0.2, 3.8)
fig.tight_layout()
fig.savefig('images/mo_diagram_HX.png', dpi=200)

fig, ax = plt.subplots(figsize=(6.5, 6))
rows = read_table('CH4')
ladder(ax, rows)
diagram_axes(ax, 'CH$_4$, B3LYP/cc-pVDZ')
ax.text(0, -21, f'C 1s core (MO 1, {rows[0]["energy"]:.0f} eV) not shown', fontsize=7.5, c='#666666')
ax.set_xlim(-0.1, 2.0)
ax.set_ylim(-22, 6)
fig.tight_layout()
fig.savefig('images/mo_diagram_CH4.png', dpi=200)

dia = np.load('results/orbital_slices_diatomics.npz')
x, z = dia['x'], dia['z']
atom_labels = {'H2': ['H', 'H'], 'HF': ['F', 'H'], 'HCl': ['Cl', 'H'], 'HBr': ['Br', 'H']}
hf_homo = [r['index'] for r in read_table('HF') if r['tag'] == 'HOMO'][0]
panels = [('H2', 1, 'H$_2$ MO 1: σ$_g$ (HOMO)'), ('H2', 2, 'H$_2$ MO 2: σ$_u$* (LUMO)'),
          ('HF', 2, 'HF MO 2: F 2s'), ('HF', 3, 'HF MO 3: σ'),
          ('HF', [hf_homo - 1, hf_homo], 'HF MO 4, 5 (HOMO): π (F 2p lone pair)'),
          ('HF', hf_homo + 1, 'HF LUMO: σ*')]
fig, ax = plt.subplots(2, 3, figsize=(10, 6.8))
for a, (name, k, title) in zip(ax.ravel(), panels):
    s = in_plane(dia, name, k) if isinstance(k, list) else dia[f'{name}_{k}']
    orbital(a, x, z, s, dia[f'{name}_atoms_z'], title, atom_labels[name])
fig.suptitle('Orbitals in the plane of the molecule (red +, blue -; molecular axis horizontal)')
fig.tight_layout()
fig.savefig('images/orbitals_H2_HF.png', dpi=200)

fig, ax = plt.subplots(3, 3, figsize=(10, 9.5))
for i, name in enumerate(['HF', 'HCl', 'HBr']):
    homo = [r['index'] for r in read_table(name) if r['tag'] == 'HOMO'][0]
    for j, (k, what) in enumerate([(homo - 2, f'MO {homo - 2}: σ'), ([homo - 1, homo], f'MO {homo - 1}, {homo}: π (HOMO)'),
                                   (homo + 1, f'MO {homo + 1}: σ* (LUMO)')]):
        s = in_plane(dia, name, k) if isinstance(k, list) else dia[f'{name}_{k}']
        orbital(ax[i, j], x, z, s, dia[f'{name}_atoms_z'], f'{NAMES[name]} {what}', atom_labels[name], lim=3.5)
fig.suptitle('σ, π and σ* orbitals of HF, HCl and HBr')
fig.tight_layout()
fig.savefig('images/orbitals_HX.png', dpi=200)

ch4 = np.load('results/orbital_slices_CH4.npz')
rows = read_table('CH4')
homo = [r['index'] for r in rows if r['tag'] == 'HOMO'][0]
lumo = homo + 1
xz = ch4['CH4_atoms_xz']
on_plane = np.abs(ch4['CH4_atoms_y']) < 0.1
fig, ax = plt.subplots(1, 3, figsize=(11, 4))
for a, (k, title) in zip(ax, [(2, 'MO 2: a$_1$ (C 2s + H 1s)'),
                              ([homo - 2, homo - 1, homo], f'MO {homo - 2}-{homo} (HOMO): t$_2$ (C 2p + H 1s)'),
                              (lumo, 'LUMO')]):
    s = in_plane(ch4, 'CH4', k) if isinstance(k, list) else ch4[f'CH4_{k}']
    vmax = np.abs(s).max() * 0.6
    X, Z = np.meshgrid(ch4['x'], ch4['z'], indexing='ij')
    a.pcolormesh(X, Z, s, cmap='RdBu_r', vmin=-vmax, vmax=vmax, shading='auto')
    lv = vmax * np.array([0.1, 0.3, 0.6])
    a.contour(X, Z, s, levels=np.concatenate([-lv[::-1], lv]), colors='k', linewidths=0.4)
    for (px, pz), on, lab in zip(xz, on_plane, ['C', 'H', 'H', 'H', 'H']):
        if on:
            a.plot(px, pz, 'ko', ms=3)
            a.text(px, pz - 0.3, lab, ha='center', va='top', fontsize=8)
    a.set_xlim(-3, 3)
    a.set_ylim(-3, 3)
    a.set_aspect('equal')
    a.set_xticks([])
    a.set_yticks([])
    a.set_title(f'CH$_4$ {title}' if k != lumo else f'CH$_4$ MO {k}: LUMO, a$_1$* (C s, opposite sign at H)', fontsize=9)
fig.suptitle('CH$_4$ orbitals in the plane of C and two H')
fig.tight_layout()
fig.savefig('images/orbitals_CH4.png', dpi=200)
