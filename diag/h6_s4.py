"""
H6 part S4 runner (development until the H6 card is frozen; docs/H6_card_draft.md section 2): the five judged rows of
F6.12 (k = 0.045 ... 0.12 at n = kT = 4) with a chosen kernel, beta(k) = 1 + D21/(3 D20), and the F6.12 fit
beta(k) = beta0 - k^2 (c1 ln(1/k) + c0).

The frozen F6.12 code is used unchanged (_row_dirs, _dir_task, _assemble, _kfit); only the kernel table of F6.8a is
replaced in each worker process. F6.12's own cache is NOT used: its keys carry file hashes but not the kernel, so a
C5 run would read BD entries. Every direction is cached here instead, in diag/out/h6_s4_cache, under a key that
includes the kernel coefficients; an interrupted run continues from its cache.

K_hat_dir = -8 D20/k^2 is printed in the BD operator normalisation (Einstein-Hilbert = 1 for BD, 1/2 for C5) together
with K_hat_dir / K_EH. beta is a ratio and free of the normalisation.

Usage:
  python -m diag.h6_s4 --kernel C5 [--ks 0.045,0.06,0.08,0.10,0.12] [--workers N]
  python -m diag.h6_s4 --kernel BD --ks 0.12        # control (H6 card I2): must give the F6.12 main record
  python -m diag.h6_s4 --kernel C5 --ks 0.5 --smoke # mechanics only (n_s 2), not cached
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np

import phases.F6_order_dynamics.F6_08a_bd_action_conformal as F68A
import phases.F6_order_dynamics.F6_12_beta_cubic as B
from core.stats.parallel import parallel_map
from diag import f68f_common as Cm

NAME = "h6_s4"
KERNELS = {"BD": (-1.0, 9.0, -16.0, 8.0), "C5": (-2.0, 28.0, -82.0, 88.0, -32.0)}
K_EH = {"BD": 1.0, "C5": 0.5}
CODE = Cm.code_md5([os.path.abspath(__file__), B.__file__, F68A.__file__, B.B3.__file__])
# F6.12 main record 20261206T161005Z (BD, n 4): the I2 control row
BD_REF = {0.12: {"D20": -1.879107e-03, "D21": 4.564577e-04}}


def _task(C, *args):
    F68A.BD_COEFFS[4] = tuple(C)
    return B._dir_task(*args)


def task(C, smoke, *args):
    if smoke:
        return _task(C, *args)
    return Cm.cached(NAME, CODE, _task, (list(C),) + tuple(args))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kernel", choices=sorted(KERNELS), default="C5")
    ap.add_argument("--ks", default="0.045,0.06,0.08,0.10,0.12")
    ap.add_argument("--n", type=float, default=4.0)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    C = KERNELS[a.kernel]
    F68A.BD_COEFFS[4] = C
    p = B.TEST["params"]
    n_s = 2 if a.smoke else int(p["n_s"])
    common = dict(nth=int(p["nth"]), n_s=n_s, s_top=float(p["s_top"]), quad=tuple(p["quad"]), hfd=float(p["hfd"]))
    ks = [float(x) for x in a.ks.split(",")]
    tmin = (common["s_top"] / F68A._L2) ** 0.5           # the interval needs T >= tau(s_top)
    bad = [k for k in ks if a.n / k < tmin]
    if bad:
        raise SystemExit(f"k {bad}: T = n/k below tau(s_top) = {tmin:.2f}; use k <= {a.n / tmin:.3f}")
    jobs, layout = [], []
    for k in ks:
        T = a.n / k
        cos, wa = B._row_dirs(k, T, 1.0)
        rows = [{"amps": ((1.0, 0.0),), "order": 2, "nth": common["nth"], "pdens": 1.0, "wa": wa},
                {"amps": ((1.0, 1.0),), "order": 3, "nth": common["nth"], "pdens": 1.0, "wa": wa}]
        for r in rows:
            start = len(jobs)
            for CO in cos:
                jobs.append((C, a.smoke, k, T, float(CO), r["amps"], r["order"], 1.0, r["pdens"], 1.0, r["nth"],
                             common["n_s"], common["s_top"], common["quad"], common["hfd"]))
            layout.append((k, r, start, len(jobs)))
    print(f"H6 S4, kernel {a.kernel} {C}, n {a.n:g}, ks {ks}: {len(jobs)} direction tasks, {a.workers} workers"
          + (" (SMOKE: n_s 2, no cache)" if a.smoke else f"; cache diag/out/{NAME}_cache"), flush=True)
    t0 = time.time()
    res = parallel_map(task, jobs, a.workers, lambda m: print(m, flush=True),
                       lambda i, r_, d, n: f"  task {d}/{n} ({time.time() - t0:.0f} s)")
    out = {}
    for k, r, i0, i1 in layout:
        D = B._assemble(r, res[i0:i1])
        out.setdefault(k, {})["D20" if r["order"] == 2 else "D21"] = (D[(1.0, 0.0)][2] if r["order"] == 2
                                                                     else D[(1.0, 1.0)][3])
    print(f"\n kernel {a.kernel}: k, D20, D21, K_hat_dir (BD norm.), K_hat_dir/K_EH, beta - 1", flush=True)
    betas = []
    for k in ks:
        D20, D21 = out[k]["D20"], out[k]["D21"]
        Kd = -8.0 * D20 / k ** 2
        b = 1.0 + D21 / (3.0 * D20)
        betas.append(b)
        line = f"  k {k:5.3f}  D20 {D20:+.6e}  D21 {D21:+.6e}  K_hat_dir {Kd:.6f}  /K_EH {Kd / K_EH[a.kernel]:.6f}  " \
               f"beta-1 {b - 1:+.6f}"
        if a.kernel == "BD" and k in BD_REF and not a.smoke:
            ref = BD_REF[k]
            line += f"   I2: dD20/D20 {D20 / ref['D20'] - 1:+.1e}, dD21/D21 {D21 / ref['D21'] - 1:+.1e}"
        print(line, flush=True)
    if len(ks) >= 3:
        b0, c1, c0, res_max = B._kfit(ks, betas)
        print(f"\n fit beta(k) = beta0 - k^2 (c1 ln(1/k) + c0): beta0 {b0:.6f}  (|beta0 - 1| {abs(b0 - 1):.2e}; "
              f"F6.12 band 0.01)  c1 {c1:+.4f}  c0 {c0:+.4f}  max|res| {res_max:.1e}", flush=True)
    print(f"\n {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
