"""
H6 / F6.13 mixed: is the I3 failure of the frozen F6.8b2 run with C5 a quadrature limit?
The null row J_ab(k = 0, T = 320) with C5 at level 1 (as frozen: -1.3e-5 on the author's PC) and level 2
(mult 2, boundary nodes doubled, as F6.8b2's own I4 rows), and the row k = 0.05, T = 320 at level 2.
Development; decides nothing.  Usage: PYTHONPATH=. python3 diag/h6_mixed_null.py [workers]
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

from phases.F6_order_dynamics import F6_08a_bd_action_conformal as F68A
from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S

C5 = [-2.0, 28.0, -82.0, 88.0, -32.0]
QUAD = (4, 16, 0.8, 8, 16)


def task(args):
    k, T, mult, bn = args
    F68A.BD_COEFFS[4] = list(C5)
    t = time.time()
    r = S.mixed_row(k, T, mult, QUAD, bn)
    return args, r, time.time() - t


if __name__ == "__main__":
    w = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    jobs = [(0.0, 320.0, 1.0, 32), (0.0, 320.0, 2.0, 64), (0.05, 320.0, 2.0, 64)]
    with ProcessPoolExecutor(w) as ex:
        for args, r, dt in ex.map(task, jobs):
            keys = {x: r[x] for x in r if isinstance(r[x], float)}
            print(f"k {args[0]} T {args[1]} mult {args[2]} bn {args[3]}: {keys}  ({dt:.0f}s)", flush=True)
