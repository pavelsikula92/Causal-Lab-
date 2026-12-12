"""
Development (decides nothing): the conformal age coefficient c_T(k) = -(dK_hat/dT)/k^3 of F6.8a with the C5 kernel,
against BD, in the range where the asymptotic instrument is resolved. docs/derivations/age_T_review.md section 10.

The frozen F6.8a code is used unchanged; only its module-level kernel table is replaced in this process. Each row is
computed at the default quadrature and at a finer one (phimax 1600, dphi 0.025, n_s 32); rows whose two values differ
by more than 1e-3 (relative) are marked unresolved and left out of the fit. Fit: c_T/k^2 = c8 + k^2 (d1 ln(1/k) + d0).
Usage: python -m diag.kern_c5_ct
"""
from __future__ import annotations

import numpy as np

import phases.F6_order_dynamics.F6_08a_bd_action_conformal as F

BD = (-1.0, 9.0, -16.0, 8.0)
C5 = (-2.0, 28.0, -82.0, 88.0, -32.0)
KS = (0.8, 0.6, 0.4, 0.3, 0.2, 0.15, 0.1, 0.05)


def rows(C):
    F.BD_COEFFS = {4: C}
    out = []
    for k in KS:
        a = F.age_coefficient_asymptotic(k)
        b = F.age_coefficient_asymptotic(k, phimax=1600.0, dphi=0.025, n_s=32)
        rel = abs(b - a) / abs(b)
        out.append((k, a, b, rel))
        print(f"  k {k:4.2f}  c_T {a:+.6e}  fine {b:+.6e}  rel {rel:.1e}  {'ok' if rel <= 1e-3 else 'UNRESOLVED'}",
              flush=True)
    return out


def fit(out, power):
    good = [(k, b) for k, a, b, rel in out if rel <= 1e-3 and k <= 0.6]
    k = np.array([g[0] for g in good])
    y = np.array([g[1] for g in good]) / k ** power
    A = np.stack([np.ones_like(k), k * k * np.log(1 / k), k * k], axis=1)
    p, *_ = np.linalg.lstsq(A, y, rcond=None)
    return p, len(good)


def main():
    print("Conformal age coefficient c_T(k), BD against C5 (development, decides nothing)\n")
    for name, C, power in (("BD", BD, 0), ("C5", C5, 2)):
        print(name)
        out = rows(C)
        p, n = fit(out, power)
        lab = "c_T" if power == 0 else "c_T/k^2"
        print(f"  fit {lab} = c + k^2 (d1 ln(1/k) + d0) over {n} resolved rows k <= 0.6: "
              f"c {p[0]:+.5e}  d1 {p[1]:+.3e}  d0 {p[2]:+.3e}\n", flush=True)


if __name__ == "__main__":
    main()
