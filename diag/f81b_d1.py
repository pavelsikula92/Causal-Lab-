"""
F8.1b-dev, step D1 (development, decides nothing): the geometry of a point source.
docs/derivations/f81b_dev.md section 8; decision 71.

The rays between the two ends of a long interval in the field of a static point mass, from the effective geometry of
the order: the static section ds^2 = -e^{2L} dt^2 + e^{-2L} dx^2 with L = -R_s/(2r) (young field, F6.8g, R_s = 2GM/c^2),
whose null rays are those of the optical index n = e^{-2L} = e^{R_s/r}. For impact parameters b >> R_s and an interval
long against b, the optical length of a path from x to y that passes the plane of the mass at transverse position X is

    T_opt = L + (R_s/1) * F(X) + const,     F(X) = |X|^2/(2 s_l) + |Y - X|^2/(2(1 - s_l)) - 2 ln|X|,

in the scaled variables below (the thin-lens Fermat potential). Corrections are O(R_s/b) (second order in the field)
and O(b/L) (paraxial); for the Sun at b ~ 1 AU and L ~ 1e25 m both are below 1e-8.

Scaled variables: the interval runs along z from x (s = 0) to y (s = 1), s = z/L; the mass sits at s = s_l on the axis;
transverse positions in units of l_E = sqrt(R_s L); y is at transverse offset Y (a 2-vector). Then the excess optical
length is R_s F(X) and the Einstein radius in the lens plane is X_E = sqrt(2 s_l (1 - s_l)) (R_E = X_E l_E).

Outputs: the stationary points of F (the rays: two images for Y != 0, the ring |X| = X_E for Y = 0), F at each, the
Hessian H = d^2F/dX^2 (the inverse Jacobi map of the bundle at the lens plane), det H, and the checks of decision 71:
  M = 0      (no ln term): one ray, X = s_l Y, det H = 1/(s_l(1 - s_l))^2 > 0;
  off axis   the lens equation of the thin point lens: X = [s_l|Y| +- sqrt(s_l^2|Y|^2 + 4 X_E^2)]/2 along Y,
             magnification of the bundle 1/det(A), A = s_l(1-s_l) H, against 1/(1 - (X_E/|X|)^4);
  alignment  Y -> 0: the two rays tend to the ring, det A -> 0 on |X| = X_E (the critical curve), and both rays map
             onto Y = 0 (the point caustic).
Usage:  python -m diag.f81b_d1
"""
from __future__ import annotations

import math

import numpy as np


def F(X, Y, sl, M=1.0):
    X = np.asarray(X, float)
    Y = np.asarray(Y, float)
    r2 = float(X @ X)
    return r2 / (2 * sl) + float((Y - X) @ (Y - X)) / (2 * (1 - sl)) - (M * math.log(r2) if M else 0.0)


def grad(X, Y, sl, M=1.0):
    X = np.asarray(X, float)
    return X / sl + (X - np.asarray(Y, float)) / (1 - sl) - (2 * M * X / float(X @ X) if M else 0.0)


def hess(X, sl, M=1.0):
    X = np.asarray(X, float)
    H = np.eye(2) * (1 / sl + 1 / (1 - sl))
    if M:
        r2 = float(X @ X)
        H -= 2 * M * (np.eye(2) / r2 - 2 * np.outer(X, X) / r2 ** 2)
    return H


def rays(Y, sl, M=1.0):
    """Stationary points of F. For Y != 0 they lie on the line of Y (the plane of x, y and the mass)."""
    Y = np.asarray(Y, float)
    y = float(np.linalg.norm(Y))
    if not M:
        return [sl * Y]
    if y == 0.0:
        raise ValueError("exact alignment: the rays form the ring |X| = X_E (handled separately)")
    e = Y / y
    XE2 = 2 * sl * (1 - sl)
    d = math.sqrt(sl * sl * y * y + 4 * XE2 * M)
    return [0.5 * (sl * y + d) * e, 0.5 * (sl * y - d) * e]


def report():
    L = ["F8.1b-dev D1: the rays of a point lens between the ends of a long interval (development, decides nothing)", ""]
    ok = True
    for sl in (0.5, 0.2):
        XE = math.sqrt(2 * sl * (1 - sl))
        L.append(f"s_l = {sl}: X_E = {XE:.6f} (R_E / sqrt(R_s L))")
        # M = 0
        Y = np.array([0.3, 0.0])
        X0 = rays(Y, sl, M=0.0)[0]
        g0 = np.linalg.norm(grad(X0, Y, sl, M=0.0))
        dA0 = np.linalg.det(sl * (1 - sl) * hess(X0, sl, M=0.0))
        L.append(f"  M = 0: one ray X = {X0.tolist()}, |grad F| {g0:.1e}, det A {dA0:.12f} (must be 1)")
        ok &= g0 < 1e-12 and abs(dA0 - 1) < 1e-12
        # off axis and towards alignment
        for y in (3.0, 1.0, 0.3, 0.1, 0.01, 1e-4):
            Y = np.array([y, 0.0])
            for X in rays(Y, sl):
                g = np.linalg.norm(grad(X, Y, sl))
                A = sl * (1 - sl) * hess(X, sl)
                mu = 1 / np.linalg.det(A)
                mu_tl = 1 / (1 - (XE / abs(X[0])) ** 4)
                L.append(f"  |Y| {y:8.1e}  X {X[0]:+.8f}  |X|/X_E {abs(X[0]) / XE:.6f}  F {F(X, Y, sl):+.8f}  "
                         f"|grad| {g:.1e}  mu {mu:+.6e}  thin-lens {mu_tl:+.6e}  ratio-1 {mu / mu_tl - 1:+.1e}")
                ok &= g < 1e-10 and abs(mu / mu_tl - 1) < 1e-10
        # exact alignment: the ring
        th = np.linspace(0, 2 * math.pi, 7)[:-1]
        ring = [XE * np.array([math.cos(t), math.sin(t)]) for t in th]
        gr = max(np.linalg.norm(grad(X, [0.0, 0.0], sl)) for X in ring)
        dets = [np.linalg.det(sl * (1 - sl) * hess(X, sl)) for X in ring]
        Fr = [F(X, [0.0, 0.0], sl) for X in ring]
        L.append(f"  Y = 0: ring |X| = X_E, max |grad F| {gr:.1e}, det A on the ring {max(abs(d) for d in dets):.1e} "
                 f"(critical curve), F constant on the ring to {max(Fr) - min(Fr):.1e}")
        ok &= gr < 1e-12 and max(abs(d) for d in dets) < 1e-12
        L.append("")
    # the Shapiro term of the static section: excess optical length of a straight path past the mass
    from scipy.integrate import quad
    Rs, z1, z2 = 1.0, 1e6, 1e6
    def excess(b):
        f = lambda z: math.expm1(Rs / math.hypot(z, b))
        return sum(quad(f, a_, b_, limit=400, epsabs=1e-12, epsrel=1e-13)[0]
                   for a_, b_ in ((-z1, -10 * b), (-10 * b, 0), (0, 10 * b), (10 * b, z2)))
    b1, b2 = 1e3, 1e4
    d = excess(b1) - excess(b2)
    L.append(f"Shapiro term of n = e^(R_s/r), straight path, ends at +-1e6 R_s: excess(b {b1:g}) - excess(b {b2:g}) "
             f"= {d:.8f} R_s against 2 ln(b2/b1) = {2 * math.log(b2 / b1):.8f} (relative {d / (2 * math.log(b2 / b1)) - 1:+.1e};"
             f" corrections O(R_s/b), O(b^2/z^2))")
    ok &= abs(d / (2 * math.log(b2 / b1)) - 1) < 1e-3
    L.append(f"checks: {'all passed' if ok else 'FAILED'}")
    return "\n".join(L), ok


if __name__ == "__main__":
    txt, ok = report()
    print(txt)
