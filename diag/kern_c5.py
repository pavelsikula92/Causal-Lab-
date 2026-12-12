"""
Development (decides nothing): a five-layer smeared kernel with one more vanishing moment, against the BD kernel.
docs/derivations/age_T_review.md section 4.

The 3+1 BD kernel g(w) = e^-w sum_i C_i w^i/i!, C = (-1, 9, -16, 8), has G(z) = int w^(z-1) g dw = 0 at z = 1/2, 1,
3/2 and G(2) = 1. The age terms of all three static sectors are the tau^6 survivor, i.e. G(2) (paper Sec. "The age
term"; f68f_dev section 7). A five-layer kernel with G(2) = 0 as well is fixed up to scale; the scale is fixed by
annihilating a constant field (J0 = 0 in F6.8a). Result: C5 = (-2, 28, -82, 88, -32).

The frozen F6.8a code is used unchanged; only its module-level kernel table is replaced in this process.
Usage: python -m diag.kern_c5 [--mixed-optical]
"""
from __future__ import annotations

import math
import sys
import time

import numpy as np

import phases.F6_order_dynamics.F6_08a_bd_action_conformal as F

BD = (-1.0, 9.0, -16.0, 8.0)


def G(C, z):
    return sum(c / math.factorial(i) * math.gamma(i + z) for i, c in enumerate(C))


def five_layer():
    A = np.array([[math.gamma(i + z) / math.factorial(i) for i in range(1, 5)] for z in (0.5, 1, 1.5, 2)])
    b = np.array([math.gamma(z) for z in (0.5, 1, 1.5, 2)])          # C0 = -1 provisionally
    C = (-1.0,) + tuple(np.linalg.solve(A, b))
    F.BD_COEFFS = {4: C}
    X = F.plane_wave_row(0.1, 80.0)["J0"] - 0.5                     # J0 = 1/2 + lambda X must vanish
    lam = -0.5 / X
    return tuple(lam * c for c in C), C, lam


def main():
    print("Five-layer kernel with G(2) = 0 against BD, conformal sector (development, decides nothing)\n")
    C5, C5u, lam = five_layer()
    print("unit solution", tuple(round(c, 9) for c in C5u), " scale", round(lam, 9))
    print("C5 =", tuple(round(c, 9) for c in C5))
    for name, C in (("BD", BD), ("C5", C5)):
        print(f"  {name}: G(1/2), G(1), G(3/2), G(2), G(5/2) =",
              " ".join(f"{G(C, z):+.3e}" for z in (0.5, 1, 1.5, 2, 2.5)))
    print("\nasymptotic conformal age coefficient c_T (F6.8a age_coefficient_asymptotic):")
    for name, C in (("BD", BD), ("C5", C5)):
        F.BD_COEFFS = {4: C}
        print(f"  {name}: k 0.1 {F.age_coefficient_asymptotic(0.1):+.6e}   k 0.2 {F.age_coefficient_asymptotic(0.2):+.6e}")
    print("\nK_hat (normalised with the BD a_4) at ages n/k, n = 8 and 16:")
    for name, C in (("BD", BD), ("C5", C5)):
        F.BD_COEFFS = {4: C}
        for k in (0.2, 0.1, 0.05, 0.025):
            r1 = F.plane_wave_row(k, max(20.0, 8.0 / k))
            r2 = F.plane_wave_row(k, max(20.0, 16.0 / k))
            print(f"  {name} k {k:5.3f}: K(T) {r1['Khat']:.6f}  K(2T) {r2['Khat']:.6f}  "
                  f"dK {r2['Khat'] - r1['Khat']:+.2e}  null J0/J {r1['J0'] / r1['J']:+.1e}", flush=True)


if __name__ == "__main__":
    main()
