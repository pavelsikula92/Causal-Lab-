"""
F8.1b-dev, step D3(b) (development, decides nothing): the needle of a weak point lens at order M^2, in closed form,
and its first surviving BD order. docs/derivations/f81b_dev.md section 15; decision 71 (D3).

Second order about the straight pair (section 15 of f81b_dev):
    V_s(c) = V0 + M^2 [ -int_disc Phi_2 + (1/2) oint delta(c - Phi_0) Phi_1^2 ] + O(M^3),
with the mean of 1/|W|^2 over a disc and the circle mean of ln^2 in closed form. Per slice, with
kappa(s) = 2 alpha^2 s (1 - s) / w0^2, lambda = 2 s_l (1 - s_l) / w0^2, w0 = s_l |Y|:

    A = 1 + M^2 sum_k a_k c^k,   a_k = 12 int ds s(1-s) [ lambda kappa^(k+1)/(k+2) - (k+1) kappa^(k+2)/(k+2)^2 ],

valid for c < c1 = s_l |Y|^2 / (2 (1 - s_l)) (the needle does not enclose the mass). The BD moments keep only k = 3:

    J = int ds g0(s^2 A(gamma s)) = - M^2 a_3 gamma^3 + O(M^3, M^4).

Checks against the gridless numerical needle of f81b_d3a at small M (Richardson in M).
Usage: python -m diag.f81b_d3b
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import quad

from diag import f81b_d3a as D3A
from diag.f68i_d2b_nf import g0


def kappa(s, sl, y):
    w0 = sl * y
    al = (1 - sl) / (1 - s) if s < sl else sl / s
    return 2 * al * al * s * (1 - s) / w0 ** 2


def a_k(k, y, sl=0.5):
    lam = 2 * sl * (1 - sl) / (sl * y) ** 2
    f = lambda s: s * (1 - s) * (lam * kappa(s, sl, y) ** (k + 1) / (k + 2)
                                 - (k + 1) * kappa(s, sl, y) ** (k + 2) / (k + 2) ** 2)
    return 12 * (quad(f, 0, sl, epsabs=0, epsrel=1e-13)[0] + quad(f, sl, 1, epsabs=0, epsrel=1e-13)[0])


def A2_closed(c, y, sl=0.5):
    """The full O(M^2) coefficient of A at c (no expansion in c), from the closed forms."""
    lam = 2 * sl * (1 - sl) / (sl * y) ** 2

    def f(s):
        ka = kappa(s, sl, y)
        q2 = ka * c
        if q2 >= 1:
            raise ValueError("needle encloses the mass")
        Dseg_inv_over = 0.5 * (lam - ka)                    # D_seg^-1 / w0^2
        mean = -math.log1p(-q2) / q2                         # w0^2 <1/|W|^2>_disc
        li2 = sum(q2 ** n / n ** 2 for n in range(1, 400))   # Li2(q2), q2 < 1
        return s * (1 - s) * (2 * c * Dseg_inv_over * mean - c * lam + li2)
    v = quad(f, 0, sl, epsabs=0, epsrel=1e-12)[0] + quad(f, sl, 1, epsabs=0, epsrel=1e-12)[0]
    return 12 * v / c ** 2


def numeric_A2(c, y, sl=0.5, M=1e-2):
    f1 = D3A.A_one([c], y, sl, M=M)[0] - 1
    f2 = D3A.A_one([c], y, sl, M=2 * M)[0] - 1
    return (8 * f1 - f2) / (4 * M * M)                       # removes the M^3 term


def main():
    print("F8.1b-dev D3(b): the weak point lens at order M^2 in closed form (development, decides nothing)\n")
    y = 4.0
    print(f"Y {y}, s_l 1/2: closed form against the gridless needle (Richardson in M from 1e-2, 2e-2)")
    print("c, A2 closed, A2 series a0..a5, A2 numeric:")
    aks = [a_k(k, y) for k in range(6)]
    for c in (0.01, 0.1, 1.0, 4.0):
        ser = sum(a * c ** k for k, a in enumerate(aks))
        print(f"  {c:5.2f}  {A2_closed(c, y): .10e}  {ser: .10e}  {numeric_A2(c, y): .10e}", flush=True)
    print("\na_k at Y 4:", " ".join(f"{a:.6e}" for a in aks))
    print("\nscaling: a_3 Y^10 at s_l 1/2 (exact power Y^-10 by construction):")
    for yy in (2.0, 4.0, 8.0):
        print(f"  Y {yy:4.1f}  a_3 Y^10 = {a_k(3, yy) * yy ** 10:.12f}")
    exact = 24 * quad(lambda s: 32 / 5 * s ** 5 / (1 - s) ** 3 - 128 / 25 * s ** 6 / (1 - s) ** 4, 0, 0.5,
                      epsabs=0, epsrel=1e-13)[0]
    print(f"  closed: 24 int_0^1/2 [32/5 s^5/(1-s)^3 - 128/25 s^6/(1-s)^4] ds = {exact:.12f}")
    print("\ns_l dependence of a_3 |Y|^10:")
    for sl in (0.1, 0.25, 0.5, 0.75, 0.9):
        print(f"  s_l {sl:4.2f}  {a_k(3, 1.0, sl):.10e}")
    print("\nBD integral against -M^2 a_3 gamma^3 (needle 1 + M^2 sum a_k c^k, k <= 5, Y 4, M^2 -> unit):")
    for gam in (1e-2, 3e-3, 1e-3):
        A = lambda c: sum(a * c ** k for k, a in enumerate(aks))
        # J2 = d/d(M^2) int ds g0(s^2 (1 + M^2 A2)) at M = 0 = int ds s^2 g0'(s^2) A2(gamma s)
        from diag.f68i_d2b_nf import kernel_derivs
        f = lambda s: float(kernel_derivs(s * s)[1]) / (s * s) * s * s * A(gam * s) if s > 0 else 0.0
        J2 = sum(quad(f, a, b, epsabs=0, epsrel=1e-12, limit=200)[0] for a, b in zip(np.linspace(0, 12, 25)[:-1],
                                                                                      np.linspace(0, 12, 25)[1:]))
        print(f"  gamma {gam:7.0e}  J2 {J2: .8e}  -a3 gamma^3 {-aks[3] * gam ** 3: .8e}  ratio "
              f"{J2 / (-aks[3] * gam ** 3):.6f}", flush=True)


if __name__ == "__main__":
    main()
