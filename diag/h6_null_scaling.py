"""
H6 / F6.13 mixed: how the k = 0 null J_ab of the frozen F6.8b2 instrument grows with the age cut T, BD and C5
(level 1, frozen panels). Does the mixed second-order flat residual vanish, stay or grow as T -> infinity?
Development; decides nothing.  Usage: PYTHONPATH=. python3 diag/h6_null_scaling.py [workers]
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

from phases.F6_order_dynamics import F6_08a_bd_action_conformal as F68A
from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S

C5 = [-2.0, 28.0, -82.0, 88.0, -32.0]
BD = list(F68A.BD_COEFFS[4])


def task(a):
    name, T = a
    F68A.BD_COEFFS[4] = list(C5 if name == "C5" else BD)
    t = time.time()
    r = S.mixed_row(0.0, T, 1.0, (4, 16, 0.8, 8, 16), 32)
    return a, r["J_ab"], r["bnd"], time.time() - t


if __name__ == "__main__":
    w = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    jobs = [(n, T) for T in (80.0, 240.0, 480.0, 640.0) for n in ("C5", "BD")]
    with ProcessPoolExecutor(w) as ex:
        for a, J, b, dt in ex.map(task, jobs):
            print(f"{a[0]} T {a[1]:.0f}: J_ab {J:+.5e} bnd {b:+.3e} ({dt:.0f}s)", flush=True)
