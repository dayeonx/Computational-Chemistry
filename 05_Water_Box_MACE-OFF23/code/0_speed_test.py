"""
Time one MACE-OFF23 energy + forces + stress call for different CPU thread counts, box sizes and precisions.
Input : none
Output: results/speed_test.txt
"""
import time
import torch
from mace_tools import mace_calculator, build_box


def time_call(calc, n_side, threads):
    torch.set_num_threads(threads)
    water = build_box(n_side)
    water.rattle(0.01, seed=1)
    water.calc = calc
    water.get_forces()
    start = time.time()
    for _ in range(3):
        water.positions[0, 0] += 1e-4
        water.get_forces()
        water.get_stress()
    return (time.time() - start) / 3 * 1000


lines = ['precision  threads  molecules  ms_per_call']
for dtype, cases in (('float64', [(t, n) for t in (1, 4, 8, 16, 22) for n in (3, 6)]),
                     ('float32', [(4, n) for n in (3, 4, 6)])):
    calc = mace_calculator(dtype)
    for threads, n_side in cases:
        ms = time_call(calc, n_side, threads)
        lines.append(f'{dtype:<10} {threads:<8} {n_side ** 3:<10} {ms:.0f}')
        print(lines[-1], flush=True)
open('results/speed_test.txt', 'w').write('\n'.join(lines) + '\n')
