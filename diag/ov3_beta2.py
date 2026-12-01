"""
OV3 section 10, stage beta2 (development, decides nothing; author_decisions 48, 57): the light cones to THIRD order
in a stratified medium.
====================================================================================================================

The medium. The optical index is n = e^{b h(zeta)}, zeta = khat . r, with the two-mode profile

    h(zeta) = A cos(k zeta + th) + C cos(2 k zeta + 2 th),

so a shift of the phase th is a translation along khat. Along the exponential metric of F6.12, b h = nu = 2u.

Step 1: the optical length T of a segment to third order (this file, stage "t3").
--------------------------------------------------------------------------------
Fermat: the ray from P to Q minimises F[path] = int e^{b h} |dx|. Write the path as x(l) = P + l e + eta(l),
with e the unit direction of the segment, eta perpendicular to e, eta(0) = eta(d) = 0. Then
|dx| = sqrt(1 + |eta'|^2) dl exactly. The first-order deviation is eta = b eta1 + O(b^2), with

    eta1(l) = -khat_perp phi(l),   phi(l) = int_0^d G(l, l') h'(zeta(l')) dl',   khat_perp = khat - (khat.e) e,

and G(l, l') = l_< (d - l_>) / d the Green function of -d^2/dl^2 with fixed ends. Because F is stationary in eta,
eta1 alone fixes F to third order (the 2n + 1 rule), so T = L + b T1 + b^2 T2 + b^3 T3 + O(b^4) with, for a
stratified h (s^2 = |khat_perp|^2 = 1 - (khat.e)^2, primes on h are d/dzeta, all at the straight segment):

    T1 = int h dl,
    T2 = int [ h^2/2 - (s^2/2) h' phi ] dl,
    T3 = int [ h^3/6 - s^2 h h' phi + (s^4/2) h'' phi^2 + (s^2/2) h phi'^2 ] dl.

Derivation: expand e^{b h(x0 + b eta1)} sqrt(1 + b^2 |eta1'|^2) to b^3:
    b^3 [ h^3/6 + h grad h . eta1 + (1/2) eta1 . Hess h . eta1 + (1/2) h |eta1'|^2 ],
with grad h = h' khat, Hess h = h'' khat khat, grad h . eta1 = -s^2 h' phi, khat . eta1 = -s^2 phi, |eta1'| = s |phi'|.

The check ("t3"): the exact optical length of the ray in the stratified medium. The ray stays in the plane of e and
khat, and n(zeta) sin(angle to khat) = p is conserved (Snell). With zeta monotonic along the ray,

    rho(p) = int p / sqrt(n^2 - p^2) dzeta = the transverse distance,   T = int n^2 / sqrt(n^2 - p^2) dzeta,

solved for p to rounding (Gauss-Legendre in zeta, Newton in p). Then T3 is read from the odd part,
(T(b) - T(-b))/2 = b T1 + b^3 T3 + b^5 T5 + ..., with Richardson over two b.

    python -m diag.ov3_beta2 t3
"""
from __future__ import annotations

import argparse
import math
import time

import numpy as np


# ============================================================================ the profile

class Profile:
    """h(zeta) = A cos(k zeta + th) + C cos(2 k zeta + 2 th) and its zeta-derivatives."""

    def __init__(self, k, A, C, th):
        self.k, self.A, self.C, self.th = float(k), float(A), float(C), float(th)

    def h(self, z, d=0):
        k, A, C, th = self.k, self.A, self.C, self.th
        a1 = k * z + th
        a2 = 2.0 * k * z + 2.0 * th
        if d == 0:
            return A * np.cos(a1) + C * np.cos(a2)
        if d == 1:
            return -A * k * np.sin(a1) - 2.0 * C * k * np.sin(a2)
        if d == 2:
            return -A * k * k * np.cos(a1) - 4.0 * C * k * k * np.cos(a2)
        raise ValueError(d)


# ============================================================================ T1, T2, T3 of a straight segment

def _gl(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * (x + 1.0) + a, 0.5 * (b - a) * w


def seg_T123(z0, cz, d, prof, n=400):
    """T1, T2, T3 of the straight segment of length d that starts at zeta = z0 with khat . e = cz.

    phi and phi' by the Green function on Gauss-Legendre nodes: with g = h'(zeta(l)),
        phi(l)  = ((d - l)/d) int_0^l l' g dl' + (l/d) int_l^d (d - l') g dl',
        phi'(l) = -(1/d) int_0^l l' g dl' + (1/d) int_l^d (d - l') g dl'.
    The inner integrals use a Gauss-Legendre rule on [0, l] and [l, d] for every node l (n^2 work; exact to rounding
    for the smooth integrands used here)."""
    s2 = 1.0 - cz * cz
    ls, wl = _gl(0.0, d, n)
    zeta = z0 + cz * ls
    h0, h1, h2 = prof.h(zeta), prof.h(zeta, 1), prof.h(zeta, 2)
    xg, wg = np.polynomial.legendre.leggauss(n)
    # nodes of [0, l] and [l, d] for every l
    lo = 0.5 * ls[:, None] * (xg[None, :] + 1.0)
    wlo = 0.5 * ls[:, None] * wg[None, :]
    hi = ls[:, None] + 0.5 * (d - ls)[:, None] * (xg[None, :] + 1.0)
    whi = 0.5 * (d - ls)[:, None] * wg[None, :]
    a = (wlo * lo * prof.h(z0 + cz * lo, 1)).sum(1)
    bq = (whi * (d - hi) * prof.h(z0 + cz * hi, 1)).sum(1)
    phi = ((d - ls) / d) * a + (ls / d) * bq
    dphi = (-a + bq) / d
    T1 = float((wl * h0).sum())
    T2 = float((wl * (0.5 * h0 * h0 - 0.5 * s2 * h1 * phi)).sum())
    T3 = float((wl * (h0 ** 3 / 6.0 - s2 * h0 * h1 * phi + 0.5 * s2 * s2 * h2 * phi * phi
                      + 0.5 * s2 * h0 * dphi * dphi)).sum())
    return T1, T2, T3


# ============================================================================ exact rays (the check)

def exact_T(z0, cz, d, prof, b, n=600):
    """Exact optical length of the ray between the ends of the segment (zeta from z0 to z0 + cz d, transverse distance
    rho = d sqrt(1 - cz^2)), index e^{b h}: Snell's invariant p by Newton, Gauss-Legendre in zeta. Needs cz != 0."""
    dz = cz * d
    rho = d * math.sqrt(max(1.0 - cz * cz, 0.0))
    sgn = 1.0 if dz > 0 else -1.0
    zs, wz = _gl(z0, z0 + dz, n)
    wz = np.abs(wz)
    n2 = np.exp(2.0 * b * prof.h(zs))
    # flat guess: p = sin(angle to khat) = rho / d
    p = rho / d
    for _ in range(60):
        q = np.sqrt(n2 - p * p)
        R = float((wz * p / q).sum())
        dR = float((wz * n2 / q ** 3).sum())
        step = (R - rho) / dR
        p -= step
        if abs(step) < 1e-17:
            break
    q = np.sqrt(n2 - p * p)
    _ = sgn
    return float((wz * n2 / q).sum())


def check_t3(cases=None, bs=(0.02, 0.01), n=600):
    """T3 of seg_T123 against the odd part of the exact optical length (Richardson over two b)."""
    if cases is None:
        cases = [(0.9, 0.7, -0.4, 0.3, 0.8, 3.0), (0.9, 1.0, 0.6, 1.1, 0.4, 5.0), (0.5, -0.3, 1.0, 2.0, 0.95, 4.0),
                 (1.3, 0.8, 0.8, 0.0, 0.25, 2.5), (0.7, 1.0, 0.0, 0.7, 0.6, 6.0), (0.7, 0.0, 1.0, 0.7, 0.6, 6.0)]
    out = []
    for k, A, C, th, cz, d in cases:
        prof = Profile(k, A, C, th)
        T1, T2, T3 = seg_T123(0.0, cz, d, prof, n=n)
        r = {}
        for b in bs:
            Tp, Tm = exact_T(0.0, cz, d, prof, b, n), exact_T(0.0, cz, d, prof, -b, n)
            r[b] = ((Tp - Tm) / 2.0 - b * T1) / b ** 3
            r[("e", b)] = ((Tp + Tm) / 2.0 - d) / b ** 2
        b1, b2 = bs
        q = (b1 / b2) ** 2
        t3n = (q * r[b2] - r[b1]) / (q - 1.0)
        t2n = (q * r[("e", b2)] - r[("e", b1)]) / (q - 1.0)
        T1n = None
        out.append({"k": k, "A": A, "C": C, "th": th, "cz": cz, "d": d, "T2": T2, "T2_num": t2n, "T3": T3,
                    "T3_num": t3n, "rel3": abs(T3 - t3n) / max(abs(t3n), 1e-300),
                    "rel2": abs(T2 - t2n) / max(abs(t2n), 1e-300)})
        _ = T1n
    return out


# ============================================================================ closed-form bending (fast segments)

def _E(x):
    """E(x) = (e^{ix} - 1 - ix) / x^2 (E(0) = -1/2), complex-safe and stable at small |x|."""
    x = np.asarray(x, complex)
    out = np.empty_like(x)
    sm = np.abs(x) < 0.1
    xs = x[sm]
    acc = np.zeros_like(xs)
    for n in range(12, 1, -1):
        acc = acc * xs + (1j ** n) / math.factorial(n)
    out[sm] = acc
    xb = x[~sm]
    out[~sm] = (np.exp(1j * xb) - 1.0 - 1j * xb) / (xb * xb)
    return out


def _F1(x):
    """F1(x) = (e^{ix} - 1) / (ix) (F1(0) = 1), complex-safe and stable at small |x|."""
    x = np.asarray(x, complex)
    out = np.empty_like(x)
    sm = np.abs(x) < 0.1
    xs = x[sm]
    acc = np.zeros_like(xs)
    for n in range(12, -1, -1):
        acc = acc * (1j * xs) + 1.0 / math.factorial(n + 1)
    out[sm] = acc
    xb = x[~sm]
    out[~sm] = (np.exp(1j * xb) - 1.0) / (1j * xb)
    return out


def _dF1(x):
    """F1'(x) = -i [(ix - 1) e^{ix} + 1] / x^2 (F1'(0) = i/2), stable at small |x|."""
    x = np.asarray(x, complex)
    out = np.empty_like(x)
    sm = np.abs(x) < 0.1
    xs = x[sm]
    acc = np.zeros_like(xs)
    for n in range(13, 0, -1):                       # sum_{n>=1} n i^n x^(n-1) / (n+1)!
        acc = acc * xs + n * (1j ** n) / math.factorial(n + 1)
    out[sm] = acc
    xb = x[~sm]
    out[~sm] = -1j * ((1j * xb - 1.0) * np.exp(1j * xb) + 1.0) / (xb * xb)
    return out


class Medium:
    """h(zeta) = sum_m a_m e^{i m k zeta} with a_{+-1} = (A/2) e^{+-i th}, a_{+-2} = (C/2) e^{+-2i th} (the Profile of
    stage t3), zeta = khat . r; khat a unit 3-vector."""

    def __init__(self, k, A, C, th, khat=(0.0, 0.0, 1.0)):
        self.k = float(k)
        self.khat = np.asarray(khat, float) / np.linalg.norm(khat)
        self.modes = [(m, a) for m, a in ((1, 0.5 * A * np.exp(1j * th)), (-1, 0.5 * A * np.exp(-1j * th)),
                                          (2, 0.5 * C * np.exp(2j * th)), (-2, 0.5 * C * np.exp(-2j * th))) if a != 0]
        self.prof = Profile(k, A, C, th)

    def h(self, z, d=0):
        """h and its zeta-derivatives at positions z (..., 3), real or complex (analytic in z)."""
        zeta = z @ self.khat
        out = 0.0
        for m, a in self.modes:
            out = out + a * (1j * m * self.k) ** d * np.exp(1j * m * self.k * zeta)
        return out if np.iscomplexobj(z) else np.real(out)

    def T1(self, P, Q):
        """Closed-form T1 = int h dl of the straight segments P -> Q (analytic in P, Q)."""
        D = Q - P
        d = np.sqrt((D * D).sum(-1))
        zP = P @ self.khat
        dz = D @ self.khat
        out = 0.0
        for m, a in self.modes:
            out = out + a * np.exp(1j * m * self.k * zP) * _F1(m * self.k * dz)
        out = d * out
        return out if (np.iscomplexobj(P) or np.iscomplexobj(Q)) else np.real(out)

    def T1_grad(self, P, Q):
        """T1 of the segments P -> Q and its gradients with respect to P and Q (real arrays (..., 3))."""
        D = Q - P
        d = np.sqrt((D * D).sum(-1))
        e = D / np.maximum(d, 1e-300)[..., None]
        zP = P @ self.khat
        dz = D @ self.khat
        S = 0.0
        Sq = 0.0
        Sp = 0.0
        for m, a in self.modes:
            x = m * self.k * dz
            ep = a * np.exp(1j * m * self.k * zP)
            f1, df1 = _F1(x), _dF1(x)
            S = S + ep * f1
            Sq = Sq + ep * m * self.k * df1
            Sp = Sp + ep * m * self.k * (1j * f1 - df1)
        S, Sq, Sp = np.real(S), np.real(Sq), np.real(Sp)
        T1 = d * S
        gQ = e * S[..., None] + (d * Sq)[..., None] * self.khat
        gP = -e * S[..., None] + (d * Sp)[..., None] * self.khat
        return T1, gP, gQ

    def seg(self, P, Q, nl=32):
        """T1, T2, T3 of the straight segments P -> Q (arrays (..., 3)): the integrands of stage t3 on nl
        Gauss-Legendre nodes, with phi and phi' in closed form for every mode (no kink, no inner quadrature):
            Phi_q(l)  = l^2 E(q l) - l d E(q d),          (-Phi'' = e^{iql}, Phi(0) = Phi(d) = 0)
            Phi'_q(l) = -l + i q l^2 E(q l) - d E(q d),   q = m k (khat . e)."""
        D = Q - P
        d = np.sqrt((D * D).sum(-1))
        dsafe = np.maximum(d, 1e-300)
        cz = (D @ self.khat) / dsafe
        s2 = np.maximum(1.0 - cz * cz, 0.0)
        z0 = P @ self.khat
        xg, wg = np.polynomial.legendre.leggauss(nl)
        u = 0.5 * (xg + 1.0)
        l = d[..., None] * u
        wl = d[..., None] * (0.5 * wg)
        zeta = z0[..., None] + cz[..., None] * l
        k = self.k
        h0 = np.zeros(l.shape)
        h1 = np.zeros(l.shape)
        h2 = np.zeros(l.shape)
        phi = np.zeros(l.shape, complex)
        dphi = np.zeros(l.shape, complex)
        dd = d[..., None]
        for m, a in self.modes:
            ez = a * np.exp(1j * m * k * zeta)
            h0 = h0 + np.real(ez)
            h1 = h1 + np.real(1j * m * k * ez)
            h2 = h2 + np.real(-(m * k) ** 2 * ez)
            q = (m * k * cz)[..., None]
            cm = a * (1j * m * k) * np.exp(1j * m * k * z0)[..., None]
            Eql, Eqd = _E(q * l), _E(q * dd)
            phi = phi + cm * (l * l * Eql - l * dd * Eqd)
            dphi = dphi + cm * (-l + 1j * q * l * l * Eql - dd * Eqd)
        phi, dphi = np.real(phi), np.real(dphi)
        S2 = s2[..., None]
        T1 = (wl * h0).sum(-1)
        T2 = (wl * (0.5 * h0 * h0 - 0.5 * S2 * h1 * phi)).sum(-1)
        T3 = (wl * (h0 ** 3 / 6.0 - S2 * h0 * h1 * phi + 0.5 * S2 * S2 * h2 * phi * phi
                    + 0.5 * S2 * h0 * dphi * dphi)).sum(-1)
        return T1, T2, T3


def check_seg(n_ref=400, nl=32):
    """The fast closed-form segments against seg_T123 (inner quadrature), several segments and media."""
    rng = np.random.default_rng(1)
    worst = 0.0
    for k, A, C, th in ((0.9, 0.7, -0.4, 0.3), (0.3, 1.0, 1.0, 2.0), (1.4, -0.5, 0.8, 0.9)):
        khat = rng.normal(size=3)
        med = Medium(k, A, C, th, khat)
        for _ in range(6):
            P = rng.normal(size=3) * 3.0
            Q = P + rng.normal(size=3) * 2.5
            d = float(np.linalg.norm(Q - P))
            cz = float((Q - P) @ med.khat) / d
            ref = seg_T123(float(P @ med.khat), cz, d, med.prof, n=n_ref)
            fast = med.seg(P[None, :], Q[None, :], nl)
            t1c = float(med.T1(P[None, :], Q[None, :])[0])
            for r, f in zip(ref, fast):
                worst = max(worst, abs(r - float(f[0])) / max(abs(r), 1e-12))
            worst = max(worst, abs(t1c - ref[0]) / max(abs(ref[0]), 1e-12))
    return worst


# ============================================================================ the interval volume to third order

def _series_sqrt(c0, c):
    """Coefficients 1..3 of sqrt(c0^2 + c[1] b + c[2] b^2 + c[3] b^3) (c0 > 0)."""
    X1, X2, X3 = c[1] / c0 ** 2, c[2] / c0 ** 2, c[3] / c0 ** 2
    return {1: c0 * X1 / 2.0, 2: c0 * (X2 / 2.0 - X1 * X1 / 8.0),
            3: c0 * (X3 / 2.0 - X1 * X2 / 4.0 + X1 ** 3 / 16.0)}


def dt_series(Txy, L, tau2):
    """dt(b) = sqrt(T_xy(b)^2 + tau^2) to third order, T_xy = L + b T1 + b^2 T2 + b^3 T3 (the past at fixed s)."""
    T1, T2, T3 = Txy
    c = {1: 2.0 * L * T1, 2: 2.0 * L * T2 + T1 * T1, 3: 2.0 * L * T3 + 2.0 * T1 * T2}
    return _series_sqrt(np.sqrt(L * L + tau2), c)


class Diamond:
    """Prolate coordinates of the spatial projection of the interval y -> x: foci y and x at distance L,
    d1 = c (sigma + te) to y, d2 = c (sigma - te) to x, c = L/2; the axial distance from y is c (1 + sigma te)."""

    def __init__(self, y, x):
        self.y, self.x = np.asarray(y, float), np.asarray(x, float)
        D = self.x - self.y
        self.L = float(np.linalg.norm(D))
        self.c = 0.5 * self.L
        self.n = D / self.L
        tmp = np.array([1.0, 0.0, 0.0]) if abs(self.n[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        self.e2 = np.cross(self.n, tmp)
        self.e2 /= np.linalg.norm(self.e2)
        self.e3 = np.cross(self.n, self.e2)

    def point(self, sig, te, ph):
        c = self.c
        xi = c * (1.0 + sig * te)
        rp = c * np.sqrt((sig * sig - 1.0) * (1.0 - te * te) + 0j) if np.iscomplexobj(sig) else \
            c * np.sqrt(np.maximum((sig * sig - 1.0) * (1.0 - te * te), 0.0))
        return (self.y + xi[..., None] * self.n
                + rp[..., None] * (np.cos(ph)[..., None] * self.e2 + np.sin(ph)[..., None] * self.e3))

    def dpoint(self, sig, te, ph):
        """d point / d sigma (sigma > 1)."""
        c = self.c
        dxi = c * te
        drp = c * sig * np.sqrt(np.maximum(1.0 - te * te, 0.0)) / np.sqrt(np.maximum(sig * sig - 1.0, 1e-300))
        return dxi[..., None] * self.n + drp[..., None] * (np.cos(ph)[..., None] * self.e2
                                                           + np.sin(ph)[..., None] * self.e3)


def vol123(med, dia, tau2, pdens=1.0, nsig=16, nte=64, nph=32, nl=32):
    """V0..V3 of the interval y -> x at fixed tau^2 (dt = sqrt(T_xy^2 + tau^2)), density e^{pdens b h}:

        V(b) = int d^3z P(z) [dt(b) - T(y,z;b) - T(z,x;b)]_+,   l = l0 + delta, l0 = dt0 - L sigma,
        V1 = int (f1 l0 + delta1),   V2 = int (f2 l0 + f1 delta1 + delta2) + (1/L) S[delta1^2 / 2],
        V3 = int (f3 l0 + f2 delta1 + f1 delta2 + delta3) + (1/L) S[f1 delta1^2/2 + delta1 delta2]
             + (1/L^2) d/dsigma S[w delta1^3/6] at sigma = dt0/L,
    the bulk over sigma in [1, dt0/L], S a surface integral at sigma = dt0/L (the delta and delta' terms of
    [l0 + delta]_+), f_n = (pdens h)^n / n!. The sigma-derivative of the delta' term from T1 in
    closed form, with its analytic gradient)."""
    L, c = dia.L, dia.c
    Txy = med.seg(dia.y[None, :], dia.x[None, :], 4 * nl)
    Txy = tuple(float(t[0]) for t in Txy)
    dt0 = math.sqrt(L * L + tau2)
    dts = dt_series(Txy, L, tau2)
    em1 = tau2 / (L * (dt0 + L))
    sm = 1.0 + em1
    xs, wx = _gl(0.0, 1.0, nsig)
    ts, wt = np.polynomial.legendre.leggauss(nte)
    phs = 2.0 * math.pi * (np.arange(nph) + 0.5) / nph
    wph = 2.0 * math.pi / nph
    S, TE, PH = np.meshgrid(1.0 + em1 * xs, ts, phs, indexing="ij")
    W = (em1 * wx)[:, None, None] * wt[None, :, None] * wph * c ** 3 * (S * S - TE * TE)
    l0 = L * em1 * (1.0 - xs)[:, None, None] * np.ones_like(S)
    Z = dia.point(S, TE, PH)
    Ya = np.broadcast_to(dia.y, Z.shape)
    Xa = np.broadcast_to(dia.x, Z.shape)
    A1, A2, A3 = med.seg(Ya, Z, nl)
    B1, B2, B3 = med.seg(Z, Xa, nl)
    d1, d2, d3 = dts[1] - A1 - B1, dts[2] - A2 - B2, dts[3] - A3 - B3
    hz = pdens * med.h(Z)
    f1, f2, f3 = hz, hz * hz / 2.0, hz ** 3 / 6.0
    V0 = float((W * l0).sum())
    V1 = float((W * (f1 * l0 + d1)).sum())
    V2 = float((W * (f2 * l0 + f1 * d1 + d2)).sum())
    V3 = float((W * (f3 * l0 + f2 * d1 + f1 * d2 + d3)).sum())
    # surface sigma = sm
    TEs, PHs = np.meshgrid(ts, phs, indexing="ij")
    Ss = np.full(TEs.shape, sm)
    Ws = wt[:, None] * wph * c ** 3 * (Ss * Ss - TEs * TEs)
    Zs = dia.point(Ss, TEs, PHs)
    Ys = np.broadcast_to(dia.y, Zs.shape)
    Xs = np.broadcast_to(dia.x, Zs.shape)
    a1, a2, _ = med.seg(Ys, Zs, nl)
    b1, b2, _ = med.seg(Zs, Xs, nl)
    s1, s2 = dts[1] - a1 - b1, dts[2] - a2 - b2
    hs = pdens * med.h(Zs)
    V2 += float((Ws * s1 * s1 / 2.0).sum()) / L
    V3 += float((Ws * (hs * s1 * s1 / 2.0 + s1 * s2)).sum()) / L
    # delta' term: (1/L^2) d/dsigma [c^3 (sigma^2 - te^2) delta1^3 / 6] at sm, analytic sigma-derivative of T1
    dZ = dia.dpoint(Ss, TEs, PHs)
    _, _, gya = med.T1_grad(Ys, Zs)
    _, gzb, _ = med.T1_grad(Zs, Xs)
    ds1 = -((gya + gzb) * dZ).sum(-1)
    dG = c ** 3 * (2.0 * Ss * s1 ** 3 / 6.0 + (Ss * Ss - TEs * TEs) * s1 * s1 * ds1 / 2.0)
    V3 += float((wt[:, None] * wph * dG).sum()) / (L * L)
    return {"V0": V0, "V0_flat": math.pi * tau2 ** 2 / 24.0, "V1": V1, "V2": V2, "V3": V3, "dts": dts, "Txy": Txy}


def vol_brute(med, dia, tau2, b, pdens=1.0, nsig=24, nte=64, nph=32, nl=32):
    """V(b) at finite b, from the third-order optical lengths of the segments: on every ray (te, ph) of prolate
    coordinates the root sigma*(b) of l = dt(b) - L sigma - sum_n b^n (T_n(y,z) + T_n(z,x)) by the secant method,
    then Gauss-Legendre in sigma up to the root, density e^{pdens b h}. No delta terms, no series in b."""
    L, c = dia.L, dia.c
    Txy = med.seg(dia.y[None, :], dia.x[None, :], 4 * nl)
    Tb = L + sum(b ** n * float(Txy[n - 1][0]) for n in (1, 2, 3))
    dtb = math.sqrt(Tb * Tb + tau2)
    ts, wt = np.polynomial.legendre.leggauss(nte)
    phs = 2.0 * math.pi * (np.arange(nph) + 0.5) / nph
    TE, PH = np.meshgrid(ts, phs, indexing="ij")

    def ell(S, TEa, PHa):
        Z = dia.point(S, TEa, PHa)
        A = med.seg(np.broadcast_to(dia.y, Z.shape), Z, nl)
        B = med.seg(Z, np.broadcast_to(dia.x, Z.shape), nl)
        return dtb - L * S - sum(b ** n * (A[n - 1] + B[n - 1]) for n in (1, 2, 3)), Z

    s0 = math.sqrt(L * L + tau2) / L
    em1 = tau2 / (L * (math.sqrt(L * L + tau2) + L))
    Sa = np.full(TE.shape, 1.0 + 0.9 * em1)
    Sb = np.full(TE.shape, 1.0 + 1.1 * em1)
    fa, fb = ell(Sa, TE, PH)[0], ell(Sb, TE, PH)[0]
    for _ in range(60):
        den = fb - fa
        Sc = Sb - np.where(den != 0, fb * (Sb - Sa) / np.where(den != 0, den, 1.0), 0.0)
        fc = ell(Sc, TE, PH)[0]
        Sa, fa, Sb, fb = Sb, fb, Sc, fc
        if np.max(np.abs(fc)) < 1e-15 * s0:
            break
    xs, wx = _gl(0.0, 1.0, nsig)
    # sigma - 1 = (sigma* - 1) t^2 removes the sqrt(sigma - 1) of the transverse radius on each ray
    sig = 1.0 + (Sb[..., None] - 1.0) * xs * xs
    lv, Z = ell(sig, TE[..., None], PH[..., None])
    f = np.exp(pdens * b * med.h(Z)) * lv * c ** 3 * (sig * sig - TE[..., None] ** 2)
    return float((wt[:, None, None] * (2.0 * math.pi / nph) * (Sb[..., None] - 1.0) * 2.0 * xs * wx * f).sum())


def check_vol(cases=None, b0=4e-3, pdens=1.0):
    """V1, V2, V3 of vol123 against finite differences of vol_brute (Richardson over b0 and b0/2)."""
    if cases is None:
        cases = [(0.7, 1.0, 0.6, 0.4, (0.3, 0.5, 0.8), 2.0, 1.2), (0.7, 1.0, 0.6, 1.9, (0.3, 0.5, 0.8), 2.0, 1.2),
                 (0.4, -0.8, 1.0, 0.0, (1.0, 0.0, 0.2), 5.0, 0.5), (1.1, 0.5, 0.9, 2.5, (0.0, 0.6, 0.8), 1.0, 1.5)]
    out = []
    for k, A, C, th, kh, L, tau in cases:
        med = Medium(k, A, C, th, kh)
        y = np.array([0.2, -0.1, 0.3])
        nvec = np.array([0.6, 0.0, 0.8])
        dia = Diamond(y, y + L * nvec)
        tau2 = tau * tau
        an = vol123(med, dia, tau2, pdens)
        fd = {}
        for h in (b0, b0 / 2.0):
            v = {bb: vol_brute(med, dia, tau2, bb, pdens) for bb in (-2 * h, -h, 0.0, h, 2 * h)}
            fd[h] = {1: (8 * (v[h] - v[-h]) - (v[2 * h] - v[-2 * h])) / (12 * h),
                     2: (-v[2 * h] + 16 * v[h] - 30 * v[0.0] + 16 * v[-h] - v[-2 * h]) / (12 * h * h) / 2.0,
                     3: (v[2 * h] - 2 * v[h] + 2 * v[-h] - v[-2 * h]) / (2 * h ** 3) / 6.0, 0: v[0.0]}
        num = {n: fd[b0][n] if n in (1, 2) else (4 * fd[b0 / 2][n] - fd[b0][n]) / 3.0 for n in (1, 2, 3)}
        out.append({"case": (k, A, C, th, L, tau), "V0": an["V0"], "V0_brute": fd[b0][0], "V0_flat": an["V0_flat"],
                    **{f"V{n}": an[f"V{n}"] for n in (1, 2, 3)}, **{f"N{n}": num[n] for n in (1, 2, 3)}})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["t3"])
    ap.add_argument("--n", type=int, default=600)
    a = ap.parse_args()
    if a.stage == "t3":
        t0 = time.time()
        for r in check_t3(n=a.n):
            print(f"k {r['k']:g} A {r['A']:g} C {r['C']:g} th {r['th']:g} cz {r['cz']:g} d {r['d']:g}: "
                  f"T2 {r['T2']:+.10f} vs {r['T2_num']:+.10f} (rel {r['rel2']:.1e});  "
                  f"T3 {r['T3']:+.10f} vs {r['T3_num']:+.10f} (rel {r['rel3']:.1e})", flush=True)
        print(f"({time.time() - t0:.1f} s)")


if __name__ == "__main__":
    main()
