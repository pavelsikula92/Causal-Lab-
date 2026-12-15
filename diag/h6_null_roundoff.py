"""
H6 / F6.13 mixed: is the k = 0 null J_ab of the frozen F6.8b2 instrument rounding noise? The same row at T and at
T (1 + 1e-13), T (1 + 1e-12): a smooth integral moves by ~1e-13 relative, rounding noise moves by O(itself).
Development; decides nothing.  Usage: PYTHONPATH=. python3 diag/h6_null_roundoff.py [workers]
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

from phases.F6_order_dynamics import F6_08a_bd_action_conformal as F68A
from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S

C5 = [-2.0, 28.0, -82.0, 88.0, -32.0]
BD = list(F68A.BD_COEFFS[4])


def task(a):
    name, T, eps = a
    F68A.BD_COEFFS[4] = list(C5 if name == "C5" else BD)
    t = time.time()
    r = S.mixed_row(0.0, T * (1.0 + eps), 1.0, (4, 16, 0.8, 8, 16), 32)
    return a, r["J_ab"], time.time() - t


if __name__ == "__main__":
    w = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    jobs = [("C5", 320.0, 1e-13), ("C5", 320.0, 1e-12), ("C5", 640.0, 1e-13), ("BD", 640.0, 1e-13)]
    with ProcessPoolExecutor(w) as ex:
        for a, J, dt in ex.map(task, jobs):
            print(f"{a[0]} T {a[1]:.0f} (1 + {a[2]:.0e}): J_ab {J:+.5e} ({dt:.0f}s)", flush=True)
