"""
F8.1b-dev, step D3(a) (development, decides nothing): the needle of one exterior ray off the caustic, and the first
surviving BD order. docs/derivations/f81b_dev.md section 13; decision 71 (D3: Delta Phi proportional to M off the
caustic first; no exponent assumed).

For an endpoint offset |Y| outside the strong-lens core, the outer image ray is the only stationary ray within reach
of small c, Phi has a line minimum (Phi = 0) along it, and the needle

    A(c) = (6/pi) c^-2 int ds V_s(c),   V_s(c) = int d^2X [c - Phi(s, X)]_+,

is analytic in c. V_s(c) is computed without a grid: in polar coordinates about the ray point of the slice, the edge
rho_max(theta) of {Phi < c} by bisection to machine precision, the radial integral by Gauss-Legendre, the angle by the
(spectral) trapezoid rule; s by Gauss-Legendre on [0, s_l] and [s_l, 1] (the ray bends at the mass).
A(c) on Chebyshev nodes in (0, c_max] gives a polynomial; J(gamma) = int ds g0(s^2 A(gamma s)) is then integrated
directly, and J/gamma^3 is compared with the moment prediction from the Taylor coefficients of A.

Usage: python -m diag.f81b_d3a
"""
from __future__ import annotations

import math

import numpy as np
from numpy.polynomial import chebyshev as Ch
from scipy.integrate import quad

from diag import f81b_d2 as D2
from diag.f68i_d2b_nf import G_mellin, g0

N_TH, N_RAD, N_SL = 64, 24, 40


def ray_point(s, sl, y, M=1.0):
    """The outer image ray at slice s, on the +x axis (Y = (y, 0), y > 0)."""
    w = 0.5 * (sl * y + math.sqrt(sl * sl * y * y + 8 * sl * (1 - sl) * M))
    return w * s / sl if s < sl else w + (y - w) * (s - sl) / (1 - sl)


def V_slice(s, cs, y, sl, M=1.0, n_th=N_TH, n_rad=N_RAD):
    """int d^2X [c - Phi]_+ at slice s for all c in cs (around the outer ray only)."""
    cs = np.asarray(cs, float)
    Y = np.array([y, 0.0])
    x0 = ray_point(s, sl, y, M)
    th = (np.arange(n_th) + 0.5) * 2 * math.pi / n_th
    e = np.stack([np.cos(th), np.sin(th)], -1)                      # (n_th, 2)

    def phi(rho):                                                   # rho (nc, n_th[, k])
        X = np.array([x0, 0.0]) + rho[..., None] * e.reshape((1, n_th) + (1,) * (rho.ndim - 2) + (2,))
        return D2.phi_field(s, X, Y, sl, M)

    lo = np.zeros((cs.size, n_th))
    hi = np.full((cs.size, n_th), 1e-3) * np.sqrt(cs[:, None] * max(s * (1 - s), 1e-300) / 1e-6)
    for _ in range(200):
        bad = phi(hi) < cs[:, None]
        if not bad.any():
            break
        hi = np.where(bad, hi * 2, hi)
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        inside = phi(mid) < cs[:, None]
        lo = np.where(inside, mid, lo)
        hi = np.where(inside, hi, mid)
    rmax = 0.5 * (lo + hi)
    xg, wg = np.polynomial.legendre.leggauss(n_rad)
    t, wt = 0.5 * (xg + 1), 0.5 * wg
    rho = rmax[..., None] * t                                       # (nc, n_th, n_rad)
    f = rho * np.maximum(cs[:, None, None] - phi(rho), 0.0)
    rad = np.sum(f * wt, -1) * rmax
    return rad.sum(-1) * 2 * math.pi / n_th


def A_one(cs, y, sl=0.5, M=1.0, n_sl=N_SL, **kw):
    xg, wg = np.polynomial.legendre.leggauss(n_sl)
    tot = np.zeros(len(cs))
    for a, b in ((0.0, sl), (sl, 1.0)):
        for x, w in zip(xg, wg):
            s = a + (b - a) * 0.5 * (x + 1)
            tot += 0.5 * (b - a) * w * V_slice(s, cs, y, sl, M, **kw)
    return 6 / math.pi * tot / np.asarray(cs) ** 2


def cheb_needle(y, cmax, deg=20, sl=0.5, M=1.0, **kw):
    k = np.arange(deg + 1)
    nodes = 0.5 * cmax * (1 - np.cos((2 * k + 1) * math.pi / (2 * deg + 2)))
    vals = A_one(nodes, y, sl, M, **kw)
    cf = Ch.chebfit(2 * nodes / cmax - 1, vals, deg)
    return cf, nodes, vals


def taylor(cf, cmax, n=6):
    """Power-series coefficients of A in c about c = 0."""
    p = Ch.cheb2poly(cf)                                            # in z = 2c/cmax - 1
    # substitute z = -1 + 2c/cmax
    out = np.zeros(len(p))
    for j, pj in enumerate(p):
        for i in range(j + 1):
            out[i] += pj * math.comb(j, i) * (2 / cmax) ** i * (-1.0) ** (j - i)
    return out[:n]


def moment_J3(a):
    """J/gamma^3 to leading order for A = a0 + a1 c + a2 c^2 + a3 c^3 + ..., via u = s (A/a0)^1/2."""
    import numpy.polynomial.polynomial as P
    a0 = a[0]
    al = np.array(a[:4]) / a0                                      # 1 + al1 t + al2 t^2 + al3 t^3, t = gamma s
    # u = s sqrt(1 + al1 g s + ...); work in powers of g with s as series variable: u = s (1 + b1 s + b2 s^2 + b3 s^3)
    # (gamma absorbed: coefficient of s^k carries gamma^k)
    r = np.zeros(4); r[0] = 1.0                                     # sqrt series
    q = al.copy(); q[0] = 0.0                                       # x = al1 s + al2 s^2 + al3 s^3
    x1 = q; x2 = P.polymul(q, q)[:4]; x3 = P.polymul(x2, q)[:4]
    for c_, xx in ((0.5, x1), (-0.125, x2), (0.0625, x3)):
        r[:len(xx)] += c_ * np.pad(xx, (0, 4 - len(xx)))[:4]
    # u = s r(s) = s + r1 s^2 + r2 s^3 + r3 s^4; invert s = u + d1 u^2 + d2 u^3 + d3 u^4
    r1, r2, r3 = r[1], r[2], r[3]
    d1 = -r1
    d2 = 2 * r1 ** 2 - r2
    d3 = -5 * r1 ** 3 + 5 * r1 * r2 - r3
    # ds/du = 1 + 2 d1 u + 3 d2 u^2 + 4 d3 u^3; int ds g0(s^2 A) = int du (ds/du) g0(a0 u^2)
    # int du u^m g0(a0 u^2) = a0^(-(m+1)/2) mu_m, mu_m = int u^m g0(u^2) du = G((m+1)/2)/2
    mu3 = G_mellin(2.0) / 2
    return 4 * d3 * a0 ** -2 * mu3


def J_direct(gam, cf, cmax, a0):
    A = lambda c: Ch.chebval(2 * c / cmax - 1, cf)
    smax = math.sqrt(90.0 / a0) * 1.3
    if gam * smax > cmax:
        raise ValueError("c range of the needle too short")
    f = lambda s: float(g0(s * s * A(gam * s)))
    edges = np.linspace(0, smax, 41)
    return sum(quad(f, edges[i], edges[i + 1], epsabs=0, epsrel=1e-13, limit=200)[0] for i in range(40))


def main():
    print("F8.1b-dev D3(a): one exterior ray off the caustic, the first surviving BD order "
          "(development, decides nothing)\n")
    # checks
    a_flat = A_one([1e-3, 1e-2, 1e-1], 1.0, M=0.0)
    print(f"M = 0: A - 1 = {np.max(np.abs(a_flat - 1)):.2e}")
    a_g = A_one([1e-3], 1.0)[0]
    a_g2 = A_one([1e-3], 1.0, n_sl=60, n_th=128, n_rad=32)[0]
    print(f"resolution at Y 1, c 1e-3: {a_g:.15f} vs {a_g2:.15f} (diff {abs(a_g - a_g2):.1e})")
    g = float(D2.A([1e-3], [1.0, 0.0], n_rho=3000, n_phi=720)[0])
    print(f"against the D2 grid (both images) at Y 1, c 1e-3: {a_g:.6f} vs {g:.6f}\n")
    print("y, cmax, a0..a3, J3 (moments), J/gamma^3 at gamma 3e-3, 1e-3, 3e-4:")
    for y in (1.0, 2.0, 4.0, 8.0, 16.0):
        cmax = min(0.3, 0.05 * y)
        cf, nodes, vals = cheb_needle(y, cmax)
        resid = np.max(np.abs(Ch.chebval(2 * nodes / cmax - 1, cf) - vals))
        a = taylor(cf, cmax)
        J3 = moment_J3(a)
        Js = [J_direct(gm, cf, cmax, a[0]) / gm ** 3 for gm in (3e-3, 1e-3, 3e-4)]
        print(f"  {y:5.1f} {cmax:5.2f}  a0 {a[0]:.12f}  a1 {a[1]: .6e}  a2 {a[2]: .6e}  a3 {a[3]: .6e}  "
              f"J3 {J3: .6e}  direct {Js[0]: .6e} {Js[1]: .6e} {Js[2]: .6e}  (fit resid {resid:.1e})", flush=True)


def born_check():
    """The needle change off the caustic against M: first order vanishes by the mean-value property (section 14)."""
    print("F8.1b-dev D3(a) Born check: A - 1 against M at Y 4 (development, decides nothing)\n")
    print("c, A - 1 at M 1e-2, 2e-2, 4e-2, ratios (4 = quadratic, 2 = linear):")
    y = 4.0
    for c in (0.01, 0.1, 1.0, 4.0):
        d = [A_one([c], y, M=M)[0] - 1 for M in (1e-2, 2e-2, 4e-2)]
        print(f"  {c:5.2f}  {d[0]:.6e} {d[1]:.6e} {d[2]:.6e}  {d[1] / d[0]:.6f} {d[2] / d[1]:.6f}", flush=True)


if __name__ == "__main__":
    import sys
    born_check() if "--born" in sys.argv else main()
