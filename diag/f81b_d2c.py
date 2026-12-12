"""
F8.1b-dev, step D2c (development, decides nothing): the ring model of the near-aligned point-lens needle, and the
coefficient K of the gamma^3 ln(1/gamma) term. docs/derivations/f81b_dev.md section 19.

For c, |Y| << 1 the set {Phi < c} hugs the Einstein ring. Radially Phi is harmonic about the ring, with curvature
H_r(s); along the ring the source offset adds, to first order in Y, Y g (1 - cos phi) with g = X_E/(1 - s_l) the
same at every slice (phi = 0 at the outer image). The radial integral gives (4 sqrt2/3)(c - u)^(3/2)/sqrt(H_r), so

    A(c, Y) = (8 sqrt2/pi) I_s c^-2 psi_c,  psi_c = int dphi (c - Y g (1 - cos phi))_+^(3/2),  I_s = int ds rho_r/sqrt(H_r),

i.e. A = c^-1/2 h(Y/c) with h(z) = (8 sqrt2/pi) I_s psi(g z), psi(r) = int dphi (1 - r(1 - cos phi))_+^(3/2).
For r > 1/2: psi(r) = sqrt(2/r) sum_n C_n (2r)^-n, C_n = binom(2n, n) 4^-n B(n + 1/2, 5/2) (exact).
Checks: a = 16 sqrt2 I_s against the computed 3.04007 (part 1 of D2b); j(x) against the collapse of D2b part 2.
Then K = lim x^2 j(x) from the large-z series by the moment formula.
Usage: python -m diag.f81b_d2c
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import quad
from scipy.special import beta as Beta

from diag.f68i_d2b_nf import g0
from diag.f81b_d3a import moment_J3


def ring(sl=0.5):
    XE2 = 2 * sl * (1 - sl)
    XE = math.sqrt(XE2)

    def H(s):
        if s < sl:
            G2 = 1 / (1 - sl) + 2 / XE2
            return 1 / s + G2 / (1 + (sl - s) * G2)
        G2 = 1 / sl + 2 / XE2
        return 1 / (1 - s) + G2 / (1 + (s - sl) * G2)

    def rho(s):
        return XE * s / sl if s < sl else XE * (1 - s) / (1 - sl)

    f = lambda s: rho(s) / math.sqrt(H(s))
    Is = quad(f, 0, sl, epsabs=0, epsrel=1e-13)[0] + quad(f, sl, 1, epsabs=0, epsrel=1e-13)[0]
    return XE, XE / (1 - sl), Is, H, rho


def H_fd(s, sl=0.5, h=1e-4):
    """Radial curvature at the ring from the closed-form Phi of f81b_d2 (finite differences), as a check."""
    from diag import f81b_d2 as D2
    _, _, _, _, rho = ring(sl)
    r0 = rho(s)
    X = np.array([[r0 - h, 0.0], [r0, 0.0], [r0 + h, 0.0]])
    p = D2.phi_field(s, X, np.zeros(2), sl)
    return (p[0] - 2 * p[1] + p[2]) / h ** 2, p[1]


def C(n):
    return math.comb(2 * n, n) / 4 ** n * Beta(n + 0.5, 2.5)


def psi(r):
    if r <= 0.5:
        return quad(lambda ph: (1 - r * (1 - math.cos(ph))) ** 1.5, 0, 2 * math.pi, epsabs=0, epsrel=1e-13)[0]
    if r < 2.0:     # direct, up to the edge phi_m
        phm = math.acos(1 - 1 / r)
        return 2 * quad(lambda ph: max(1 - r * (1 - math.cos(ph)), 0.0) ** 1.5, 0, phm, epsabs=0, epsrel=1e-13)[0]
    return math.sqrt(2 / r) * sum(C(n) * (2 * r) ** -n for n in range(60))


def main():
    print("F8.1b-dev D2c: ring model of the near-aligned point-lens needle; the coefficient K "
          "(development, decides nothing)\n")
    sl = 0.5
    XE, g, Is, H, rho = ring(sl)
    print(f"s_l 1/2: X_E {XE:.10f}, g = X_E/(1 - s_l) {g:.10f}, I_s {Is:.12f}")
    for s in (0.1, 0.3, 0.45, 0.6, 0.9):
        hfd, p0 = H_fd(s, sl)
        print(f"  H_r({s}) closed {H(s):.8f}  finite difference {hfd:.8f}  (Phi at the ring {p0:.1e})")
    a = 16 * math.sqrt(2) * Is
    print(f"\naxis amplitude a = 16 sqrt2 I_s = {a:.6f}   (computed in D2b part 1: 3.04007)")
    # continuity of psi across the two methods
    print(f"psi(0.5) {psi(0.5):.12f}; psi(1.999) {psi(1.999):.12f} vs series {math.sqrt(2/1.999)*sum(C(n)*(2*1.999)**-n for n in range(80)):.12f}")
    hfun = lambda z: 8 * math.sqrt(2) / math.pi * Is * psi(g * z)

    def j(x):
        f = lambda t: float(g0(t ** 1.5 * hfun(x / t))) if t > 0 else -1.0
        tmax = (90 / hfun(x / 50.0)) ** (2 / 3) * 2 if x > 0 else 50.0
        edges = np.concatenate([[0.0], np.geomspace(1e-6, max(tmax, 50.0), 120)])
        return sum(quad(f, edges[i], edges[i + 1], epsabs=0, epsrel=1e-12, limit=200)[0]
                   for i in range(len(edges) - 1))

    print("\nj(x) of the ring model against the collapse (D2b part 2, gamma 1e-3 / 1e-4 / 1e-5):")
    ref = {0.0: "2.6554e-2 (part 1)", 0.3: "8.286e-3 / 8.336e-3 / 8.301e-3", 1.0: "-2.757e-3 / -2.785e-3 / -2.796e-3",
           3.0: "-1.31e-4 / -1.19e-4 / -0.90e-4", 10.0: "below the floor 3e-5"}
    jx = {}
    for x in (0.0, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0):
        jx[x] = j(x)
        print(f"  x {x:6.1f}  j {jx[x]: .6e}  x^2 j {x * x * jx[x]: .6e}   {ref.get(x, '')}", flush=True)
    # K from the large-z series: h = h_inf z^-1/2 (1 + b1/z + b2/z^2 + b3/z^3), at Y = 1 the needle in c is
    # A = h_inf (1 + b1 c + b2 c^2 + b3 c^3)
    hinf = 8 * math.sqrt(2) / math.pi * Is * math.sqrt(2 / g) * C(0)
    b = [C(n) / C(0) * (2 * g) ** -n for n in range(4)]
    K = moment_J3([hinf, hinf * b[1], hinf * b[2], hinf * b[3]])
    print(f"\nh_inf {hinf:.10f}; b1 {b[1]:.6e} b2 {b[2]:.6e} b3 {b[3]:.6e}")
    print(f"K = lim x^2 j(x) from the series and the moments: {K:.8e}")
    print("\nK at other s_l (series and moments; the ring model as above):")
    for sl2 in (0.1, 0.25, 0.5, 0.75, 0.9):
        _, g2, Is2, _, _ = ring(sl2)
        hi2 = 8 * math.sqrt(2) / math.pi * Is2 * math.sqrt(2 / g2) * C(0)
        b2 = [C(n) / C(0) * (2 * g2) ** -n for n in range(4)]
        print(f"  s_l {sl2:4.2f}  g {g2:.6f}  I_s {Is2:.8f}  a {16 * math.sqrt(2) * Is2:.6f}  "
              f"K {moment_J3([hi2, hi2 * b2[1], hi2 * b2[2], hi2 * b2[3]]):.6e}")


if __name__ == "__main__" and "--strong" not in __import__("sys").argv:
    main()


def strong_integral(X_max=3000.0, n=160):
    """C_r = lim_{X->inf} [int_0^X x j(x) dx - K ln X] for the ring model at s_l 1/2 (section 20)."""
    sl = 0.5
    XE, g, Is, H, rho = ring(sl)
    hfun = lambda z: 8 * math.sqrt(2) / math.pi * Is * psi(g * z)

    def j(x):
        f = lambda t: float(g0(t ** 1.5 * hfun(x / t))) if t > 0 else -1.0
        tmax = max((90 / hfun(x / 50.0)) ** (2 / 3) * 2 if x > 0 else 50.0, 50.0)
        edges = np.concatenate([[0.0], np.geomspace(1e-6, tmax, 120)])
        return sum(quad(f, edges[i], edges[i + 1], epsabs=0, epsrel=1e-12, limit=200)[0]
                   for i in range(len(edges) - 1))

    hinf = 8 * math.sqrt(2) / math.pi * Is * math.sqrt(2 / g) * C(0)
    b = [C(k) / C(0) * (2 * g) ** -k for k in range(4)]
    K = moment_J3([hinf, hinf * b[1], hinf * b[2], hinf * b[3]])
    # x j(x) on [0, 1] linearly, then in ln x up to X_max
    from scipy.interpolate import CubicSpline
    xs1 = np.linspace(0, 1, 41)
    v1 = np.array([x * j(x) for x in xs1])
    I1 = np.trapezoid(v1, xs1) if hasattr(np, "trapezoid") else np.trapz(v1, xs1)
    I1 = quad(CubicSpline(xs1, v1), 0, 1, epsabs=0, epsrel=1e-12)[0]
    us = np.linspace(0, math.log(X_max), n)
    w = np.array([math.exp(2 * u) * j(math.exp(u)) for u in us])    # x^2 j(x) = integrand in ln x
    sp = CubicSpline(us, w)
    I2 = quad(sp, 0, us[-1], epsabs=0, epsrel=1e-12, limit=400)[0]
    # beyond X_max: x^2 j = K + d/x (fit d from the last points)
    d = (w[-1] - K) * math.exp(us[-1])
    tail_corr = d / X_max                                           # int_X^inf d/x^2 dx * ... in ln x: d e^-u du
    Cr = I1 + I2 - K * us[-1] + tail_corr
    return K, Cr, w[-5:], d


if __name__ == "__main__" and "--strong" in __import__("sys").argv:
    K, Cr, wl, d = strong_integral()
    print(f"K {K:.8e}  C_r {Cr:.8e}  (last x^2 j: {wl}, 1/x coefficient {d:.4e})")
