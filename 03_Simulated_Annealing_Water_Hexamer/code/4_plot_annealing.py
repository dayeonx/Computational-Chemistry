"""
Plot the annealing profile (temperature and energy) and compare the five runs.
Input : results/sa_seed{n}.txt, results/sa_summary.txt
Output: images/annealing_profile.png, images/runs_comparison.png
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from hexamer_tools import SEEDS

summary = [l.split() for l in open('results/sa_summary.txt').read().splitlines()[1:len(SEEDS) + 1]]
e_bfgs = {int(s[0]): float(s[3]) for s in summary}
names = {int(s[0]): ' '.join(s[6:]) for s in summary}
best = min(e_bfgs, key=e_bfgs.get)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
d = np.loadtxt(f'results/sa_seed{best}.txt')
t = d[:, 0]
ax1.plot(t, d[:, 4], lw=0.6, alpha=0.7, label='T (rigid water, 6N-3 dof)')
ax1.plot(t, d[:, 5], lw=0.6, alpha=0.7, label='T shown by ase gui (3N dof)')
ax1.step(t, d[:, 1], 'k', where='post', label='target T')
ax1.set_ylabel('Temperature (K)')
ax1.set_title(f'seed {best} (lowest final energy)', fontsize=10)
ax1.legend(fontsize=8)
for seed in SEEDS:
    d = np.loadtxt(f'results/sa_seed{seed}.txt')
    ax2.plot(d[:, 0], d[:, 2], lw=0.6, label=f'seed {seed}')
ax2.set_xlabel('Time (ps)')
ax2.set_ylabel('Potential energy (eV)')
ax2.legend(fontsize=8, ncol=5)
fig.suptitle('Simulated annealing of the water hexamer (800 K -> 10 K)')
fig.tight_layout()
fig.savefig('images/annealing_profile.png', dpi=200)

fig, ax = plt.subplots(figsize=(7, 4))
x = np.arange(len(SEEDS))
vals = np.array([e_bfgs[s] for s in SEEDS])
top = -1.4
ax.bar(x, vals - top, bottom=top, color=['C3' if s == best else 'C0' for s in SEEDS])
for xi, v, s in zip(x, vals, SEEDS):
    ax.text(xi, v + 0.01, f'{names[s]}\n{v:.3f} eV', ha='center', va='bottom', color='white', fontsize=9)
ax.axhline(-2.03, ls='--', c='gray')
ax.text(x[-1] + 0.45, -2.035, 'reference book (-2.03 eV)', ha='right', va='top', color='gray', fontsize=9)
ax.set_xticks(x)
ax.set_xticklabels([f'seed {s}' for s in SEEDS])
ax.set_ylabel('Energy after BFGS, rc = 4.5 A (eV)')
ax.set_ylim(-2.1, top)
ax.set_title('Five independent annealing runs')
fig.tight_layout()
fig.savefig('images/runs_comparison.png', dpi=200)
