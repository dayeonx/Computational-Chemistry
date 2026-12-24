"""
Stretch one O-H bond of H2O from 0.7 to 3.5 A (other O-H and the angle at the optimum) with closed-shell B3LYP/cc-pVDZ,
to compare with the harmonic curve and with the OH + H dissociation limit.
Input : results/reference.json
Output: results/scan_1d.txt
"""
import json
from multiprocessing import Pool
import numpy as np
from pes_tools import energy

ref = json.load(open('results/reference.json'))['H2O']
r = np.round(np.arange(0.7, 3.501, 0.1), 3)
with Pool(1) as pool:
    e = pool.map(energy, [(f'stretch_{k}', x, ref['r'], ref['angle']) for k, x in enumerate(r)], chunksize=1)
np.savetxt('results/scan_1d.txt', np.column_stack([r, e, np.array(e) - ref['E']]),
           header='r1_A  E_eV  E-E_eq_eV  (r2 and angle fixed at the optimum)', fmt='%.6f')
print(np.column_stack([r, np.array(e) - ref['E']]))
