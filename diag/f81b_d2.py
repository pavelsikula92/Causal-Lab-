"""
F8.1b-dev, step D2a (development, decides nothing): the needle of a point lens, A(c, Y).
docs/derivations/f81b_dev.md sections 9 and 10; decision 71.

    A(c) = (6/pi) c^-2 int_0^1 ds int d^2X [c - Phi(s, X)]_+ ,  flat: A = 1,

Phi(s, X) = T(x -> z) + T(z -> y) - T(x -> y), z = (s, X), in units of R_s, transverse in units of l_E = sqrt(R_s L)
(f81b_d1). The segment that contains the mass (at s_l, on the axis X = 0) is lensed: its excess is the smaller of the
two stationary values of |W - P|^2/(2 d1) + |Q - W|^2/(2 d2) - 2 ln|W| over the crossing point W, which lie on the
line of u = P/d1 + Q/d2 at signed distance w = (|u| +- sqrt(|u|^2 + 8 D))/(2 D), D = 1/d1 + 1/d2.

The X-integral is done on a polar grid about the axis (rho, phi); the s-integral by Gauss-Legendre.
Usage:  python -m diag.f81b_d2
"""
from __future__ import annotations

import math

import numpy as np

N_S = 24
N_RHO = 3000
N_PHI = 720


def free(P, Q, d):
    """Excess of the straight segment from P to Q over a length d (arrays (..., 2))."""
    return np.sum((Q - P) ** 2, axis=-1) / (2 * d)


def lensed(P, Q, d1, d2, M=1.0):
    """First-arrival excess of a segment from P (d1 before the mass) to Q (d2 after), the mass on the axis."""
    if not M:
        return free(P, Q, d1 + d2)
    D = 1 / d1 + 1 / d2
    u = P / d1 + Q / d2
    un = np.linalg.norm(u, axis=-1)
    e = np.where(un[..., None] > 0, u / np.maximum(un, 1e-300)[..., None], np.array([1.0, 0.0]))
    best = None
    for sgn in (1.0, -1.0):
        w = (un + sgn * np.sqrt(un * un + 8 * D * M)) / (2 * D)
        W = w[..., None] * e
        val = (np.sum((W - P) ** 2, axis=-1) / (2 * d1) + np.sum((Q - W) ** 2, axis=-1) / (2 * d2)
               - M * np.log(np.sum(W * W, axis=-1)))
        best = val if best is None else np.minimum(best, val)
    return best


def phi_field(s, X, Y, sl, M=1.0):
    """Phi at the points X (array (..., 2)) of the slice s."""
    zero = np.zeros(2)
    Txy = lensed(zero, Y, sl, 1 - sl, M)
    if s < sl:
        return free(zero, X, s) + lensed(X, Y, sl - s, 1 - sl, M) - Txy
    return lensed(zero, X, sl, s - sl, M) + free(X, Y, 1 - s) - Txy


def ray_radius(s, sl, Y, M=1.0):
    """Largest |X| of the stationary rays at slice s (to size the grid)."""
    y = float(np.linalg.norm(Y))
    XE2 = 2 * sl * (1 - sl) * M
    w = 0.5 * (sl * y + math.sqrt(sl * sl * y * y + 4 * XE2))
    return (w * s / sl) if s < sl else (w * (1 - s) / (1 - sl) + y * (s - sl) / (1 - sl))


def A(cs, Y, sl=0.5, M=1.0, n_rho=N_RHO, n_phi=N_PHI):
    cs = np.atleast_1d(np.asarray(cs, float))
    Y = np.asarray(Y, float)
    xs, ws = np.polynomial.legendre.leggauss(N_S)
    sn, wn = 0.5 * (xs + 1), 0.5 * ws
    cmax = cs.max()
    tot = np.zeros(cs.size)
    phis = (np.arange(n_phi) + 0.5) * 2 * math.pi / n_phi
    for s, w in zip(sn, wn):
        rmax = ray_radius(s, sl, Y, M) + 6 * math.sqrt(2 * cmax * s * (1 - s)) + 1e-6
        rho = (np.arange(n_rho) + 0.5) * rmax / n_rho
        R, P = np.meshgrid(rho, phis, indexing="ij")
        X = np.stack([R * np.cos(P), R * np.sin(P)], axis=-1)
        Ph = phi_field(s, X, Y, sl, M)
        dA = R * (rmax / n_rho) * (2 * math.pi / n_phi)
        for i, c in enumerate(cs):
            tot[i] += w * np.sum(np.maximum(c - Ph, 0.0) * dA)
    return 6 / math.pi * tot / cs ** 2


def main():
    cs = np.array([1e-1, 3e-2, 1e-2, 3e-3, 1e-3])
    print("F8.1b-dev D2a: the needle of a point lens (development, decides nothing)\n")
    a0 = A(cs, [0.3, 0.0], M=0.0)
    print("M = 0 (flat, must be 1):", np.round(a0, 5))
    for y in (0.0, 1e-3, 1e-2, 1e-1, 1.0):
        a = A(cs, [y, 0.0])
        sl_ = np.diff(np.log(a)) / np.diff(np.log(cs))
        print(f"Y {y:7.1e}: A {np.array2string(a, precision=4)}  local d ln A/d ln c {np.round(sl_, 3)}", flush=True)


if __name__ == "__main__":
    main()
