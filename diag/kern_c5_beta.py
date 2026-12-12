"""
Development (decides nothing): beta at one wavenumber with the five-layer kernel C5, using the F6.12 code unchanged
(kernel table replaced in place for this process; no cache). docs/derivations/age_T_review.md section 9.
beta(k) - 1 = D21 / (3 D20) at n = kT = 4; BD at k 0.12: -0.080971 (F6.12 main record of 6 Dec).
Usage: python -m diag.kern_c5_beta [k] [workers]
"""
from __future__ import annotations

import sys
import time

import phases.F6_order_dynamics.F6_08a_bd_action_conformal as F68A
import phases.F6_order_dynamics.F6_12_beta_cubic as B
from core.stats.parallel import parallel_map

C5 = (-2.0, 28.0, -82.0, 88.0, -32.0)


def task(*args):
    F68A.BD_COEFFS[4] = C5
    return B._dir_task(*args)


def main():
    k = float(sys.argv[1]) if len(sys.argv) > 1 else 0.12
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    F68A.BD_COEFFS[4] = C5
    p = B.TEST["params"]
    common = dict(nth=int(p["nth"]), n_s=int(p["n_s"]), s_top=float(p["s_top"]), quad=tuple(p["quad"]), hfd=float(p["hfd"]))
    T = 4.0 / k
    cos, wa = B._row_dirs(k, T, 1.0)
    rows = [{"amps": ((1.0, 0.0),), "order": 2, "nth": common["nth"], "pdens": 1.0, "wa": wa},
            {"amps": ((1.0, 1.0),), "order": 3, "nth": common["nth"], "pdens": 1.0, "wa": wa}]
    jobs = []
    for r in rows:
        for CO in cos:
            jobs.append((k, T, float(CO), r["amps"], r["order"], 1.0, r["pdens"], 1.0, r["nth"], common["n_s"],
                         common["s_top"], common["quad"], common["hfd"]))
    print(f"C5, k {k}, n 4, T {T:.2f}: {len(cos)} directions per row, {len(jobs)} tasks", flush=True)
    t0 = time.time()
    res = parallel_map(task, jobs, workers, lambda m: print(m, flush=True), lambda i, r_, d, n: f"task {d}/{n} ({time.time() - t0:.0f}s)")
    n = len(cos)
    D2 = B._assemble(rows[0], res[:n])[(1.0, 0.0)]
    D3 = B._assemble(rows[1], res[n:])[(1.0, 1.0)]
    D20, D21 = D2[2], D3[3]
    print(f"D20 {D20:+.6e}  D21 {D21:+.6e}  K_hat_dir {-8 * D20 / k ** 2:.6f} (C5 normalisation: EH = 1/2)  "
          f"beta - 1 = {D21 / (3 * D20):+.6f}   (BD at k 0.12: -0.080971)  {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
