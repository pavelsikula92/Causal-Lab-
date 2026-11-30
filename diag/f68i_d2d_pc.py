"""
f68i_d2d_pc -- the cusp point p_c and the limit N'_0 refined together (30 Nov 2026; development, decides nothing)
================================================================================================================
docs/derivations/f68i_dev.md section 7.4. N'(q) at (p, theta = -p/2) by the exact needle of diag/f68i_d2d.py (as in
diag/f68i_d2d_nprime.py), on a grid of q down to 6.9e-4 and of p = p_c + dp. At each q, N' is linear in dp (checked:
the residual is printed). The cusp is the dp* at which N'(q) is regular to the smallest q, i.e. F(q) = N'(q, dp*) fits
N'_0 + a q^b over the whole grid; dp* minimises the residual of that fit. Then N'_0 and the Psi factor
(N'_code / N'_0)^(9/7) against the N' used by the D2d records (f68i_d2d CUSPS).

Usage: python -m diag.f68i_d2d_pc 12:2.449046:1.1963:-2e-6,-1e-6,0,1e-6,2e-6,3e-6 20:4.3813227:1.3264:-2e-6,-1e-6,0,1e-6,2e-6,2.5e-6,3e-6,3.5e-6,4e-6
       (eps:p_c:N'_code:dp list); about 30 s per (eps, dp) in one process.
"""
from __future__ import annotations

import math
import sys
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import curve_fit, minimize_scalar

import diag.f68i_d2d as D

QS = np.array([0.0625, 0.044, 0.031, 0.0221, 0.0156, 0.011, 0.0078, 0.0055, 0.0039, 0.00276, 0.00195, 0.00138,
               0.00098, 0.00069])


def nprime(eps, p, cs, bq):
    N = D.Needle(eps, p, (-p / 2) % (2 * math.pi), float(cs.max()))
    return N.A(cs) * cs ** 0.25 / (4 ** 0.25 * bq), N.nray


def law(q, n0, a, b):
    return n0 + a * q ** b


def main(argv):
    warnings.filterwarnings("ignore")
    bq = 2 * quad(lambda x: (1 - x ** 4) ** 1.5, 0, 1, epsabs=1e-15, epsrel=1e-15)[0]
    cs = QS ** 2 / 2
    t0 = time.time()
    L = ["f68i_d2d_pc: p_c and N'_0 together (development, decides nothing; docs/derivations/f68i_dev.md section 7.4)",
         "q: " + " ".join(f"{q:g}" for q in QS)]
    for spec in argv:
        e, pc, ncode, dl = spec.split(":")
        eps, pc, ncode = float(e), float(pc), float(ncode)
        dps = np.array([float(x) for x in dl.split(",")])
        Y = []
        for dp in dps:
            y, nray = nprime(eps, pc + dp, cs, bq)
            Y.append(y)
            L.append(f"eps {eps:g} dp {dp:+.1e} nray {nray}: " + " ".join(f"{x:.6f}" for x in y))
            print(L[-1], flush=True)
        Y = np.array(Y)
        A = np.vstack([np.ones_like(dps), dps]).T
        coef = np.linalg.lstsq(A, Y, rcond=None)[0]
        lin = float(np.max(np.abs(A @ coef - Y)))

        def resid(ds):
            y = coef[0] + ds * coef[1]
            try:
                p, _ = curve_fit(law, QS, y, p0=(y[-1], 0.05, 1.0), maxfev=20000)
            except RuntimeError:
                return 1e9
            return float(np.sum((law(QS, *p) - y) ** 2))

        ds = minimize_scalar(resid, bounds=(dps.min(), dps.max()), method="bounded", options={"xatol": 1e-11}).x
        y = coef[0] + ds * coef[1]
        p, cv = curve_fit(law, QS, y, p0=(y[-1], 0.05, 1.0), maxfev=20000)
        L.append(f"eps {eps:g}: N' linear in dp to {lin:.1e}; p_c* = {pc:.7f} {ds:+.3e} = {pc + ds:.9f}")
        L.append("  N'(q) at p_c*: " + " ".join(f"{x:.6f}" for x in y))
        L.append(f"  fit N'_0 + a q^b: N'_0 {p[0]:.6f} (+- {math.sqrt(cv[0, 0]):.1e}), a {p[1]:.4f}, b {p[2]:.3f}, max "
                 f"residual {np.max(np.abs(law(QS, *p) - y)):.1e}")
        for lo in (0.0055, 0.0011):
            m = QS >= lo
            p2, _ = curve_fit(law, QS[m], y[m], p0=(y[-1], 0.05, 1.0), maxfev=20000)
            L.append(f"  fit on q >= {lo}: N'_0 {p2[0]:.6f}, b {p2[2]:.3f}")
        L.append(f"  Psi factor against the N' of the D2d records ({ncode}): (N'_code / N'_0)^(9/7) = "
                 f"{(ncode / p[0]) ** (9 / 7):.5f}")
        print("\n".join(L[-6:]), flush=True)
    L.append(f"total {time.time() - t0:.0f} s")
    out = Path(__file__).resolve().parent / "out"
    out.mkdir(exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    (out / f"f68i_d2d_pc_{stamp}.txt").write_text("\n".join(L) + "\n")
    print(f"saved diag/out/f68i_d2d_pc_{stamp}.txt")


if __name__ == "__main__":
    main(sys.argv[1:])
