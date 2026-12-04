"""
OV3 section 10, stage beta3 (development, decides nothing; author_decisions 48, 57): the expected BD action of the
static field to THIRD order, for the two-mode medium of stage beta2, at a past cut of age T.
====================================================================================================================

The field. Index n = e^{oind b h} (the cones), density sqrt(-g) = e^{pdens b h}, h = A cos(k zeta + th) +
C cos(2k zeta + 2th), zeta = z (khat = e3). Along the exponential metric of F6.12, g = -e^{-2u} dt^2 + e^{2u} dx^2,
nu = 2u = b h and sqrt(-g) = e^{2u} = e^{b h}: oind = 1, pdens = 1. The pure conformal sector of F6.8a is oind = 0,
pdens = 4 (omega = b h).

The density (F6.8a normalisation, eps rho = 1, l_k = 1):

    D(b) = a_4 < P_x [ 1 + int_past d^4y P_y gk(w0 V(b)/V0) ] >_th,

with the past of x cut at age T (dt <= T) and parametrised at fixed s = l2 (dt^2 - T_xy(b)^2) (dt = sqrt(T_xy^2 + s/l2),
measure d^3r ds / (2 l2 dt(b))), V(b) the interval volume of stage beta2 (vol123), w0 = s^2.

The order of integration is swapped (s outside): for each s the pairs in the past form the OPTICAL BALL
T_xy(b; r) <= R(s) = sqrt(T^2 - s/l2). In each direction its radius is rho*(b) = R + b rho1 + b^2 rho2 + b^3 rho3 from
T_xy(b; rho*) = R (t_n = T_n along the ray, primes d/drho):
    rho1 = -t1,  rho2 = -t2 - t1' rho1,  rho3 = -t3 - t1' rho2 - t1'' rho1^2 / 2 - t2' rho1.
With H = rho^2 F (F the pair integrand, H = H0 + b H1 + ...), the radial integral to third order is
    Q1 = int_0^R H1 + H0 rho1,
    Q2 = int_0^R H2 + H0 rho2 + H1 rho1 + H0' rho1^2 / 2,
    Q3 = int_0^R H3 + H0 rho3 + H1 rho2 + H2 rho1 + H0' rho1 rho2 + H1' rho1^2 / 2 + H0'' rho1^3 / 6,
all boundary values at rho = R(s). The pair integrand is smooth across rho = R (nothing happens to a pair at the age
cut), so H1' and the t_n' come from centred differences. The age cut thus needs no edge terms.

The pair integrand F = m P_x P_y gk(w0 (1 + v)), m = 1/(2 l2 dt(b)), v = sum_n b^n V_n / V0, as power series in b
(gk(w0(1 + v)) = g0 + g1 v + g2 v^2/2 + g3 v^3/6, g_n = w0^n gk^(n)(w0)).

Reported: the coefficients of b^2 and b^3 of D for (A, C) = (1, 0), (1, 1), (1, -1), averaged over NTH phases th
(exact for the harmonics <= 6 that occur at third order). With the phase average,
    o3(1, 1) = D21 (the A^2 C coefficient; A^3, A C^2, C^3 average to zero), o3(1, -1) = -D21;
    o2(1, 0) = D20.
Along the exponential metric (u = b h / 2): K_dir(k) = -8 D20 / k^2 and beta(k) - 1 = D21 / (3 D20) (OV3 10.1-10.2:
beta - 1 = (C3/Q2)/4 with Q2, C3 the coefficients of (grad u)^2 and u (grad u)^2).

    python -m diag.ov3_beta3 row --k 0.12 --n 4 [--oind 1 --pdens 1] [--order 3]
"""
from __future__ import annotations

import argparse
import math
import time

import numpy as np

from core.operators.bd_expect_curved import _s_edges_extended
from diag.ov3_beta1 import _g3
from diag.ov3_beta2 import Medium, _F1, _dF1, _gl, dt_series
from phases.F6_order_dynamics.F6_08a_bd_action_conformal import _A4, _L2, angle_nodes, kernel_derivs

KHAT = np.array([0.0, 0.0, 1.0])


# ============================================================================ power series in b (orders 0..3)

def smul(a, b, N=3):
    return [sum(a[i] * b[n - i] for i in range(n + 1)) for n in range(N + 1)]


def sexp(c, N=3):
    """exp(c1 b + c2 b^2 + c3 b^3) as a series (c = [0, c1, c2, c3])."""
    c1, c2, c3 = c[1], c[2], c[3]
    one = np.ones_like(np.asarray(c1, float))
    return [one, c1, c2 + c1 * c1 / 2.0, c3 + c1 * c2 + c1 ** 3 / 6.0][:N + 1]


def sinv(a, N=3):
    """1 / a for a series with a0 != 0."""
    r0 = 1.0 / a[0]
    r1 = -a[1] * r0 / a[0]
    r2 = -(a[1] * r1 + a[2] * r0) / a[0]
    r3 = -(a[1] * r2 + a[2] * r1 + a[3] * r0) / a[0]
    return [r0, r1, r2, r3][:N + 1]


# ============================================================================ batch interval volumes, x at the origin

def _frames(Y):
    """Prolate frames of the diamonds y -> x = 0: unit axis n (towards x), e2, e3; L."""
    L = np.linalg.norm(Y, axis=-1)
    n = -Y / L[:, None]
    tmp = np.where(np.abs(n[:, :1]) < 0.9, np.array([[1.0, 0.0, 0.0]]), np.array([[0.0, 1.0, 0.0]]))
    e2 = np.cross(n, tmp)
    e2 /= np.linalg.norm(e2, axis=-1)[:, None]
    e3 = np.cross(n, e2)
    return L, n, e2, e3


def _points(Y, L, n, e2, e3, S, TE, PH, SM1=None):
    """Points of the diamonds at prolate (S, TE, PH); S has the diamond index first, broadcast with TE, PH.
    SM1 = S - 1 given directly: S = 1 + em1 x keeps only ~13 digits of em1 x (em1 ~ tau^2/(2 L^2) is ~1e-4 for long
    near-null pairs), and the transverse radius from S * S - 1 then carries a ~1e-13 relative error that the
    cancelling optical bulk and surface terms of the volume amplify to ~1e-9 (2 Dec)."""
    c = (0.5 * L).reshape((-1,) + (1,) * (S.ndim - 1))
    xi = c * (1.0 + S * TE)
    s2m1 = (S * S - 1.0) if SM1 is None else SM1 * (2.0 + SM1)
    rp = c * np.sqrt(np.maximum(s2m1 * (1.0 - TE * TE), 0.0))
    sh = (-1,) + (1,) * (S.ndim - 1) + (3,)
    return (Y.reshape(sh) + xi[..., None] * n.reshape(sh)
            + rp[..., None] * (np.cos(PH)[..., None] * e2.reshape(sh) + np.sin(PH)[..., None] * e3.reshape(sh)))


def _dpoints(L, n, e2, e3, S, TE, PH, SM1=None):
    c = (0.5 * L).reshape((-1,) + (1,) * (S.ndim - 1))
    dxi = c * TE * np.ones_like(S)
    s2m1 = (S * S - 1.0) if SM1 is None else SM1 * (2.0 + SM1)
    drp = c * S * np.sqrt(np.maximum(1.0 - TE * TE, 0.0)) / np.sqrt(np.maximum(s2m1, 1e-300))
    sh = (-1,) + (1,) * (S.ndim - 1) + (3,)
    return dxi[..., None] * n.reshape(sh) + drp[..., None] * (np.cos(PH)[..., None] * e2.reshape(sh)
                                                              + np.sin(PH)[..., None] * e3.reshape(sh))


def T1_grad_batch(med, P, Q):
    return med.T1_grad(P, Q)


def vols(med, Y, tau2, order, oind=1.0, pdens=1.0, quad=(4, 16, 1.0, 12), nl=None):
    """V_n / V0 (n = 1..order) of the intervals y -> 0 at fixed tau^2, and the series of T_xy and dt.
    quad = (n_sig, te0, te per radian of the largest axial phase advance, n_phi). The optics of med are scaled by
    oind (index e^{oind b h}), the density is e^{pdens b h}."""
    N = Y.shape[0]
    L, n, e2, e3 = _frames(Y)
    k = med.k
    adv = float(np.max(2.0 * k * L))                      # the 2k mode along the axis
    if nl is None:
        nl = int(12 + math.ceil(2.0 * adv))
    X0 = np.zeros_like(Y)
    t1, t2, t3 = med.seg(Y, X0, nl + 8)
    Txy = (oind * t1, oind ** 2 * t2, oind ** 3 * t3)
    dts = dt_series(Txy, L, tau2)
    dt0 = np.sqrt(L * L + tau2)
    out = {"Txy": Txy, "dts": dts, "dt0": dt0, "L": L}
    if order == 0 or oind == 0.0 and pdens == 0.0:
        return out
    n_sig, te0, te_rad, n_phi = quad
    n_te = int(te0 + math.ceil(te_rad * adv))
    em1 = tau2 / (L * (dt0 + L))
    xs, wx = _gl(0.0, 1.0, n_sig)
    ts, wt = np.polynomial.legendre.leggauss(n_te)
    phs = 2.0 * math.pi * (np.arange(n_phi) + 0.5) / n_phi
    wph = 2.0 * math.pi / n_phi
    SM1 = em1[:, None, None, None] * xs[None, :, None, None]
    S = 1.0 + SM1
    TE = ts[None, None, :, None]
    PH = phs[None, None, None, :]
    c = 0.5 * L
    c3 = c[:, None, None, None] ** 3
    W = (em1[:, None, None, None] * wx[None, :, None, None]) * wt[None, None, :, None] * wph * c3 * (S * S - TE * TE)
    W = W * np.ones((1, 1, 1, n_phi))
    l0 = (L * em1)[:, None, None, None] * (1.0 - xs)[None, :, None, None]
    V0 = (W * l0).sum((1, 2, 3))
    Z = _points(Y, L, n, e2, e3, S, TE, PH, SM1)
    hz = pdens * med.h(Z)
    f = [None, hz, hz * hz / 2.0, hz ** 3 / 6.0]
    Ya = np.broadcast_to(Y[:, None, None, None, :], Z.shape)
    Xa = np.zeros_like(Z)
    if oind != 0.0:
        A = med.seg(Ya, Z, nl)
        B = med.seg(Z, Xa, nl)
        dl = {j: dts[j][:, None, None, None] - oind ** j * (A[j - 1] + B[j - 1]) for j in (1, 2, 3)}
    else:
        dl = {j: np.zeros(Z.shape[:-1]) for j in (1, 2, 3)}
    V = [V0]
    V.append((W * (f[1] * l0 + dl[1])).sum((1, 2, 3)))
    if order >= 2:
        V.append((W * (f[2] * l0 + f[1] * dl[1] + dl[2])).sum((1, 2, 3)))
    if order >= 3:
        V.append((W * (f[3] * l0 + f[2] * dl[1] + f[1] * dl[2] + dl[3])).sum((1, 2, 3)))
    if oind != 0.0 and order >= 2:
        SM1s = em1[:, None, None] * np.ones((1, n_te, n_phi))
        Ss = 1.0 + SM1s
        TEs = ts[None, :, None]
        PHs = phs[None, None, :]
        Ws = wt[None, :, None] * wph * c[:, None, None] ** 3 * (Ss * Ss - TEs * TEs) / L[:, None, None] * np.ones((1, 1, n_phi))
        Zs = _points(Y, L, n, e2, e3, Ss, TEs, PHs, SM1s)
        Ys = np.broadcast_to(Y[:, None, None, :], Zs.shape)
        Xs = np.zeros_like(Zs)
        a = med.seg(Ys, Zs, nl)
        bq = med.seg(Zs, Xs, nl)
        s1 = dts[1][:, None, None] - oind * (a[0] + bq[0])
        s2 = dts[2][:, None, None] - oind ** 2 * (a[1] + bq[1])
        V[2] = V[2] + (Ws * s1 * s1 / 2.0).sum((1, 2))
        if order >= 3:
            hs = pdens * med.h(Zs)
            V[3] = V[3] + (Ws * (hs * s1 * s1 / 2.0 + s1 * s2)).sum((1, 2))
            dZ = _dpoints(L, n, e2, e3, Ss, TEs, PHs, SM1s)
            _, _, gya = med.T1_grad(Ys, Zs)
            _, gzb, _ = med.T1_grad(Zs, Xs)
            ds1 = -oind * ((gya + gzb) * dZ).sum(-1)
            dG = c[:, None, None] ** 3 * (2.0 * Ss * s1 ** 3 / 6.0 + (Ss * Ss - TEs * TEs) * s1 * s1 * ds1 / 2.0)
            V[3] = V[3] + (wt[None, :, None] * wph * dG).sum((1, 2)) / (L * L)
    out["V0"] = V0
    out["v"] = [None] + [V[j] / V0 for j in range(1, order + 1)]
    return out


# ============================================================================ the pair integrand as a series in b

def pair_series(med, Y, s, order, oind=1.0, pdens=1.0, quad=(4, 16, 1.0, 12), hx=None):
    """F_n (n = 0..order) of F = m P_x P_y gk(w0 (1 + v)) for the pairs (x = 0, y = Y) at fixed s."""
    tau2 = s / _L2
    vo = vols(med, Y, tau2, order, oind, pdens, quad)
    w0 = s * s
    g0, g1, g2 = kernel_derivs(w0)
    g3 = _g3(w0)
    zero = np.zeros_like(s)
    v = vo.get("v", [None] + [zero] * order)
    v = v + [zero] * (4 - len(v))
    G = [g0, g1 * v[1], g1 * v[2] + g2 * v[1] ** 2 / 2.0, g1 * v[3] + g2 * v[1] * v[2] + g3 * v[1] ** 3 / 6.0]
    dt = [vo["dt0"], vo["dts"][1], vo["dts"][2], vo["dts"][3]]
    m = [x / (2.0 * _L2) for x in sinv(dt)]
    if hx is None:
        hx = float(med.h(np.zeros((1, 3)))[0])
    hy = med.h(Y)
    Pxy = sexp([0.0, pdens * (hx + hy), 0.0 * hy, 0.0 * hy])
    F = smul(smul(m, Pxy), G)
    return F[:order + 1], vo


# ============================================================================ one row

def s_panels(s_top=12.0, s_min=1e-6):
    """The kernel panels in s up to s_top, with the geometric panels down to s_min (the apex pairs make the
    radial integral non-smooth in s near 0: tau^2 ln tau terms)."""
    e = _s_edges_extended(4, 1.0)
    return np.r_[0.0, e[(e >= s_min) & (e < s_top)], s_top]


def rho_nodes(R, k, mult=1.0):
    """[0, R]: the apex [0, min(4, R)] with rho = 4 z^2, then panels of length <= min(1/k, 8), 8 nodes each."""
    R0 = min(4.0, R)
    z, wz = _gl(0.0, 1.0, int(24 * mult))
    out, wts = [R0 * z ** 2], [2.0 * R0 * z * wz]
    if R > R0:
        Lr = R - R0
        npan = max(2, int(math.ceil(Lr * max(k, 0.05) * mult)), int(math.ceil(Lr / 8.0)))
        pe = np.linspace(R0, R, npan + 1)
        for a, b in zip(pe[:-1], pe[1:]):
            x, w = _gl(a, b, int(8 * mult))
            out.append(x)
            wts.append(w)
    return np.concatenate(out), np.concatenate(wts)


def direction(CO):
    return np.array([math.sqrt(max(1.0 - CO * CO, 0.0)), 0.0, CO])


def row(k, T, amps=((1.0, 0.0),), order=3, oind=1.0, pdens=1.0, nth=8, mult=1.0, n_s=12, s_top=12.0,
        quad=(4, 16, 1.0, 12), hfd=0.05, chunk=48, verbose=False):
    """Coefficients D_n (n = 0..order) of the phase-averaged density for each (A, C) in amps."""
    t0 = time.time()
    cos, wa = angle_nodes(2.0 * k, T, mult)
    se = s_panels(s_top)
    out = {}
    for amp in amps:
        A, C = amp
        tot = np.zeros(order + 1)
        for th in 2.0 * math.pi * np.arange(nth) / nth:
            med = Medium(k, A, C, th, KHAT)
            hx = float(med.h(np.zeros((1, 3)))[0])
            # the P_x term
            px = sexp([0.0, pdens * hx, 0.0, 0.0])
            tot += np.array([float(px[j]) for j in range(order + 1)]) / nth
            for a_i, CO in enumerate(cos):
                nv = direction(float(CO))
                for lo, hi in zip(se[:-1], se[1:]):
                    ss, ws = _gl(lo, hi, n_s)
                    for s, w_s in zip(ss, ws):
                        R = math.sqrt(T * T - s / _L2)
                        rh, wr = rho_nodes(R, k, mult)
                        # the bulk
                        acc = np.zeros(order + 1)
                        for j0 in range(0, rh.size, chunk):
                            r = rh[j0:j0 + chunk]
                            F, _ = pair_series(med, r[:, None] * nv[None, :], np.full(r.size, s), order, oind,
                                               pdens, quad, hx)
                            for j in range(order + 1):
                                acc[j] += float((wr[j0:j0 + chunk] * r * r * F[j]).sum())
                        # the boundary of the optical ball at rho = R
                        if oind != 0.0 and order >= 1:
                            hs = np.array([-2.0, -1.0, 0.0, 1.0, 2.0]) * hfd
                            rb = R + hs
                            Fb, vb = pair_series(med, rb[:, None] * nv[None, :], np.full(5, s),
                                                 min(order, 2), oind, pdens, quad, hx)
                            H = [rb * rb * Fb[j] for j in range(len(Fb))]
                            t = vb["Txy"]
                            d1 = lambda f: (f[0] - 8 * f[1] + 8 * f[3] - f[4]) / (12 * hfd)
                            d2 = lambda f: (-f[0] + 16 * f[1] - 30 * f[2] + 16 * f[3] - f[4]) / (12 * hfd * hfd)
                            t1, t2, t3 = t[0][2], t[1][2], t[2][2]
                            t1p, t1pp, t2p = d1(t[0]), d2(t[0]), d1(t[1])
                            r1 = -t1
                            r2 = -t2 - t1p * r1
                            r3 = -t3 - t1p * r2 - t1pp * r1 * r1 / 2.0 - t2p * r1
                            H0, H0p, H0pp = H[0][2], d1(H[0]), d2(H[0])
                            acc[1] += H0 * r1
                            if order >= 2:
                                H1, H1p = H[1][2], d1(H[1])
                                acc[2] += H0 * r2 + H1 * r1 + H0p * r1 * r1 / 2.0
                            if order >= 3:
                                H2 = H[2][2]
                                acc[3] += (H0 * r3 + H1 * r2 + H2 * r1 + H0p * r1 * r2 + H1p * r1 * r1 / 2.0
                                           + H0pp * r1 ** 3 / 6.0)
                        tot += wa[a_i] * w_s * acc / nth
            if verbose:
                print(f"  amp {amp} th {th:.3f} done ({time.time() - t0:.0f} s)", flush=True)
        out[amp] = _A4 * tot
    return {"k": k, "T": T, "D": out, "n_ang": int(cos.size), "time": time.time() - t0}


# ============================================================================ all phases and amplitudes at once
# The positive modes m = 1, 2 of unit amplitude at th = 0 are computed once per geometry (the exponentials and the
# bending functions); a medium (A, C, th) is the real combination h = 2 Re(c1 e1 + c2 e2), c1 = (A/2) e^{i th},
# c2 = (C/2) e^{2i th}, and the same for h', h'', phi, phi' and the closed-form T1 and its gradient.

from diag.ov3_beta2 import _E


def combos_of(amps, nth):
    ths = 2.0 * math.pi * np.arange(nth) / nth
    cs = [(0.5 * A * np.exp(1j * th), 0.5 * C * np.exp(2j * th)) for A, C in amps for th in ths]
    return np.array(cs)                                    # (ncombo, 2)


class SegBasis:
    """Mode basis of the straight segments P -> Q (arrays (..., 3)) on nl Gauss nodes."""

    def __init__(self, k, P, Q, nl):
        D = Q - P
        d = np.sqrt((D * D).sum(-1))
        dsafe = np.maximum(d, 1e-300)
        cz = (D @ KHAT) / dsafe
        self.s2 = np.maximum(1.0 - cz * cz, 0.0)[..., None]
        z0 = P @ KHAT
        xg, wg = np.polynomial.legendre.leggauss(nl)
        u = 0.5 * (xg + 1.0)
        l = d[..., None] * u
        self.wl = d[..., None] * (0.5 * wg)
        zeta = z0[..., None] + cz[..., None] * l
        dd = d[..., None]
        self.k = k
        self.e, self.phi, self.dphi = [], [], []
        for m in (1, 2):
            e = np.exp(1j * m * k * zeta)
            q = (m * k * cz)[..., None]
            cm = (1j * m * k) * np.exp(1j * m * k * z0)[..., None]
            Eql, Eqd = _E(q * l), _E(q * dd)
            self.e.append(e)
            self.phi.append(cm * (l * l * Eql - l * dd * Eqd))
            self.dphi.append(cm * (-l + 1j * q * l * l * Eql - dd * Eqd))

    def T(self, c, order=3):
        """T1..T_order for one medium c = (c1, c2)."""
        k = self.k
        h0 = 2.0 * np.real(c[0] * self.e[0] + c[1] * self.e[1])
        out = [(self.wl * h0).sum(-1)]
        if order >= 2:
            h1 = 2.0 * np.real(c[0] * 1j * k * self.e[0] + c[1] * 2j * k * self.e[1])
            phi = 2.0 * np.real(c[0] * self.phi[0] + c[1] * self.phi[1])
            out.append((self.wl * (0.5 * h0 * h0 - 0.5 * self.s2 * h1 * phi)).sum(-1))
        if order >= 3:
            h2 = 2.0 * np.real(-c[0] * k * k * self.e[0] - c[1] * 4.0 * k * k * self.e[1])
            dphi = 2.0 * np.real(c[0] * self.dphi[0] + c[1] * self.dphi[1])
            S2 = self.s2
            out.append((self.wl * (h0 ** 3 / 6.0 - S2 * h0 * h1 * phi + 0.5 * S2 * S2 * h2 * phi * phi
                                   + 0.5 * S2 * h0 * dphi * dphi)).sum(-1))
        return out


class PointBasis:
    """e^{i m k zeta} at points z (..., 3), m = 1, 2."""

    def __init__(self, k, Z):
        zeta = Z @ KHAT
        self.e = [np.exp(1j * k * zeta), np.exp(2j * k * zeta)]

    def h(self, c):
        return 2.0 * np.real(c[0] * self.e[0] + c[1] * self.e[1])


class T1GradBasis:
    """Mode basis of T1 of P -> Q and its gradients (closed form)."""

    def __init__(self, k, P, Q):
        D = Q - P
        d = np.sqrt((D * D).sum(-1))
        self.d = d
        self.e = D / np.maximum(d, 1e-300)[..., None]
        zP = P @ KHAT
        dz = D @ KHAT
        self.S, self.Sq, self.Sp = [], [], []
        for m in (1, 2):
            x = m * k * dz
            ep = np.exp(1j * m * k * zP)
            f1, df1 = _F1(x), _dF1(x)
            self.S.append(ep * f1)
            self.Sq.append(ep * m * k * df1)
            self.Sp.append(ep * m * k * (1j * f1 - df1))

    def grads(self, c):
        comb = lambda L: 2.0 * np.real(c[0] * L[0] + c[1] * L[1])
        S, Sq, Sp = comb(self.S), comb(self.Sq), comb(self.Sp)
        gQ = self.e * S[..., None] + (self.d * Sq)[..., None] * KHAT
        gP = -self.e * S[..., None] + (self.d * Sp)[..., None] * KHAT
        return gP, gQ


def vols_multi(k, Y, tau2, cs, order, oind=1.0, pdens=1.0, quad=(4, 16, 1.0, 12), nl=None):
    """vols() for every medium in cs (ncombo, 2) at once; arrays (ncombo, N)."""
    L, n, e2, e3 = _frames(Y)
    adv = float(np.max(2.0 * k * L))
    if nl is None:
        nl = int(12 + math.ceil(2.0 * adv))
    X0 = np.zeros_like(Y)
    sxy = SegBasis(k, Y, X0, nl + 8)
    nc = cs.shape[0]
    dt0 = np.sqrt(L * L + tau2)
    Txy = np.array([sxy.T(c, 3) for c in cs])                     # (nc, 3, N)
    Txy = Txy * np.array([oind, oind ** 2, oind ** 3])[None, :, None]
    dts = [dt_series(tuple(Txy[i]), L, tau2) for i in range(nc)]
    out = {"Txy": Txy, "dts": np.array([[d[j] for j in (1, 2, 3)] for d in dts]), "dt0": dt0, "L": L}
    if order == 0:
        return out
    n_sig, te0, te_rad, n_phi = quad
    n_te = int(te0 + math.ceil(te_rad * adv))
    em1 = tau2 / (L * (dt0 + L))
    xs, wx = _gl(0.0, 1.0, n_sig)
    ts, wt = np.polynomial.legendre.leggauss(n_te)
    phs = 2.0 * math.pi * (np.arange(n_phi) + 0.5) / n_phi
    wph = 2.0 * math.pi / n_phi
    SM1 = em1[:, None, None, None] * xs[None, :, None, None]
    S = 1.0 + SM1
    TE = ts[None, None, :, None]
    PH = phs[None, None, None, :]
    c = 0.5 * L
    W = (em1[:, None, None, None] * wx[None, :, None, None]) * wt[None, None, :, None] * wph \
        * c[:, None, None, None] ** 3 * (S * S - TE * TE) * np.ones((1, 1, 1, n_phi))
    l0 = (L * em1)[:, None, None, None] * (1.0 - xs)[None, :, None, None]
    V0 = (W * l0).sum((1, 2, 3))
    Z = _points(Y, L, n, e2, e3, S, TE, PH, SM1)
    pb = PointBasis(k, Z)
    Ya = np.broadcast_to(Y[:, None, None, None, :], Z.shape)
    Xa = np.zeros_like(Z)
    if oind != 0.0:
        sa, sb = SegBasis(k, Ya, Z, nl), SegBasis(k, Z, Xa, nl)
        SM1s = em1[:, None, None] * np.ones((1, n_te, n_phi))
        Ss = 1.0 + SM1s
        TEs = ts[None, :, None]
        PHs = phs[None, None, :]
        Ws = wt[None, :, None] * wph * c[:, None, None] ** 3 * (Ss * Ss - TEs * TEs) / L[:, None, None] \
            * np.ones((1, 1, n_phi))
        Zs = _points(Y, L, n, e2, e3, Ss, TEs, PHs, SM1s)
        Ys = np.broadcast_to(Y[:, None, None, :], Zs.shape)
        Xs = np.zeros_like(Zs)
        ssa, ssb = SegBasis(k, Ys, Zs, nl), SegBasis(k, Zs, Xs, nl)
        pbs = PointBasis(k, Zs)
        if order >= 3:
            dZ = _dpoints(L, n, e2, e3, Ss, TEs, PHs, SM1s)
            ga, gb = T1GradBasis(k, Ys, Zs), T1GradBasis(k, Zs, Xs)
    v = np.zeros((nc, 4, Y.shape[0]))
    for i, cc in enumerate(cs):
        hz = pdens * pb.h(cc)
        f = [None, hz, hz * hz / 2.0, hz ** 3 / 6.0]
        d3 = out["dts"][i]
        if oind != 0.0:
            A_ = sa.T(cc, order)
            B_ = sb.T(cc, order)
            dl = {j: d3[j - 1][:, None, None, None] - oind ** j * (A_[j - 1] + B_[j - 1]) for j in range(1, order + 1)}
        else:
            dl = {j: 0.0 for j in (1, 2, 3)}
        V1 = (W * (f[1] * l0 + dl[1])).sum((1, 2, 3))
        v[i, 1] = V1 / V0
        if order >= 2:
            V2 = (W * (f[2] * l0 + f[1] * dl[1] + dl[2])).sum((1, 2, 3))
        if order >= 3:
            V3 = (W * (f[3] * l0 + f[2] * dl[1] + f[1] * dl[2] + dl[3])).sum((1, 2, 3))
        if oind != 0.0 and order >= 2:
            a_ = ssa.T(cc, 2)
            b_ = ssb.T(cc, 2)
            s1 = d3[0][:, None, None] - oind * (a_[0] + b_[0])
            s2 = d3[1][:, None, None] - oind ** 2 * (a_[1] + b_[1])
            V2 = V2 + (Ws * s1 * s1 / 2.0).sum((1, 2))
            if order >= 3:
                hs = pdens * pbs.h(cc)
                V3 = V3 + (Ws * (hs * s1 * s1 / 2.0 + s1 * s2)).sum((1, 2))
                _, gya = ga.grads(cc)
                gzb, _ = gb.grads(cc)
                ds1 = -oind * ((gya + gzb) * dZ).sum(-1)
                dG = c[:, None, None] ** 3 * (2.0 * Ss * s1 ** 3 / 6.0 + (Ss * Ss - TEs * TEs) * s1 * s1 * ds1 / 2.0)
                V3 = V3 + (wt[None, :, None] * wph * dG).sum((1, 2)) / (L * L)
        if order >= 2:
            v[i, 2] = V2 / V0
        if order >= 3:
            v[i, 3] = V3 / V0
    out["V0"] = V0
    out["v"] = v
    return out


def pair_series_multi(k, Y, s, cs, order, oind=1.0, pdens=1.0, quad=(4, 16, 1.0, 12)):
    """F_n (ncombo, order + 1, N) of F = m P_x P_y gk(w0 (1 + v)) for the pairs (0, Y) at fixed s, every medium."""
    tau2 = s / _L2
    vo = vols_multi(k, Y, tau2, cs, order, oind, pdens, quad)
    w0 = s * s
    g0, g1, g2 = kernel_derivs(w0)
    g3 = _g3(w0)
    pbY = PointBasis(k, Y)
    out = np.zeros((cs.shape[0], order + 1, Y.shape[0]))
    for i, cc in enumerate(cs):
        v = vo["v"][i]
        G = [g0, g1 * v[1], g1 * v[2] + g2 * v[1] ** 2 / 2.0, g1 * v[3] + g2 * v[1] * v[2] + g3 * v[1] ** 3 / 6.0]
        dts = vo["dts"][i]
        dt = [vo["dt0"], dts[0], dts[1], dts[2]]
        m = [x / (2.0 * _L2) for x in sinv(dt)]
        hx = 2.0 * float(np.real(cc[0] + cc[1]))
        hy = pbY.h(cc)
        c1 = pdens * (hx + hy)
        Pxy = [np.ones_like(c1), c1, c1 * c1 / 2.0, c1 ** 3 / 6.0]
        F = smul(smul(m, Pxy), G)
        for j in range(order + 1):
            out[i, j] = F[j]
    return out, vo


# ============================================================================ vectorised over the media (BLAS)

def _coef(cs, factors):
    """Real coefficient matrix (nc, 4) for 2 Re(f1 c1 e1 + f2 c2 e2) = M @ [e1r, e1i, e2r, e2i]."""
    a = cs[:, 0] * factors[0]
    b = cs[:, 1] * factors[1]
    return 2.0 * np.stack([a.real, -a.imag, b.real, -b.imag], axis=1)


class SegBasisV:
    """SegBasis with real basis matrices; T_all(cs) returns T1..T_order for every medium, shape (nc, ...)."""

    def __init__(self, k, P, Q, nl):
        sb = SegBasis(k, P, Q, nl)
        self.k, self.s2, self.wl = k, sb.s2, sb.wl
        self.shape = sb.e[0].shape
        st = lambda L: np.stack([L[0].real, L[0].imag, L[1].real, L[1].imag]).reshape(4, -1)
        self.E, self.PHI, self.DPHI = st(sb.e), st(sb.phi), st(sb.dphi)

    def T_all(self, cs, order=3):
        k = self.k
        nc = cs.shape[0]
        sh = (nc,) + self.shape
        h0 = (_coef(cs, (1.0, 1.0)) @ self.E).reshape(sh)
        wl = self.wl[None]
        out = [(wl * h0).sum(-1)]
        if order >= 2:
            h1 = (_coef(cs, (1j * k, 2j * k)) @ self.E).reshape(sh)
            phi = (_coef(cs, (1.0, 1.0)) @ self.PHI).reshape(sh)
            S2 = self.s2[None]
            out.append((wl * (0.5 * h0 * h0 - 0.5 * S2 * h1 * phi)).sum(-1))
        if order >= 3:
            h2 = (_coef(cs, (-k * k, -4.0 * k * k)) @ self.E).reshape(sh)
            dphi = (_coef(cs, (1.0, 1.0)) @ self.DPHI).reshape(sh)
            out.append((wl * (h0 ** 3 / 6.0 - S2 * h0 * h1 * phi + 0.5 * S2 * S2 * h2 * phi * phi
                              + 0.5 * S2 * h0 * dphi * dphi)).sum(-1))
        return out


def _T_fermat(sb, cs, order):
    """The non-local (Fermat) parts of T2, T3 of the segments of a SegBasisV: [0, F2, F3] (the local parts
    Int h^p / p! dl are handled by _slack without cancellation)."""
    k = sb.k
    nc = cs.shape[0]
    sh = (nc,) + sb.shape
    out = [0.0, 0.0, 0.0]
    if order < 2:
        return out
    h0 = (_coef(cs, (1.0, 1.0)) @ sb.E).reshape(sh)
    h1 = (_coef(cs, (1j * k, 2j * k)) @ sb.E).reshape(sh)
    phi = (_coef(cs, (1.0, 1.0)) @ sb.PHI).reshape(sh)
    wl, S2 = sb.wl[None], sb.s2[None]
    out[1] = (wl * (-0.5 * S2 * h1 * phi)).sum(-1)
    if order >= 3:
        h2 = (_coef(cs, (-k * k, -4.0 * k * k)) @ sb.E).reshape(sh)
        dphi = (_coef(cs, (1.0, 1.0)) @ sb.DPHI).reshape(sh)
        out[2] = (wl * (-S2 * h0 * h1 * phi + 0.5 * S2 * S2 * h2 * phi * phi + 0.5 * S2 * h0 * dphi * dphi)).sum(-1)
    return out


def _slack(k, Y, L, n, e2, e3, S, SM1, TE, PH, cs, order, oind, nl, Txy, tau2, dt0, Z):
    """dl_j = dts_j - oind^j (A_j + B_j) at the points Z (prolate S, TE, PH; S - 1 = SM1 given exactly), without
    subtracting O(L) numbers (3 Dec). Along the axis xi in [0, L] the broken path y -> z -> x is the straight one
    displaced by a transverse offset growing linearly to z and back; its local parts Int h^p/p! dl differ from the
    straight ones by Int [(l(h(q)) - l(h(p))) lam + l(h(p)) (lam - 1)] dxi, with h(q) - h(p) per mode from
    e^{i m k dz} - 1 = 2i sin(m k dz/2) e^{i m k dz/2} and lam - 1 = a^2/(1 + lam). With dts_j = (L/dt0) T_j + rho_j and
    L/dt0 = 1 - delta, delta = tau^2/(dt0 (dt0 + L)):
        dl_j = oind^j (T_j - A_j - B_j)_unit - delta T_j + rho_j,  T_j - A_j - B_j = -Lambda_j + Fermat parts."""
    nc = cs.shape[0]
    N = Y.shape[0]
    c = (0.5 * L).reshape((-1,) + (1,) * (S.ndim - 1))
    shp = np.broadcast_shapes(S.shape, TE.shape, PH.shape)
    S, SM1, TE, PH = (np.broadcast_to(a, shp) for a in (S, SM1, TE, PH))
    xi = c * (1.0 + S * TE)                                          # axial distance of z from y
    rp = c * np.sqrt(np.maximum(SM1 * (2.0 + SM1) * (1.0 - TE * TE), 0.0))
    sh_ = (-1,) + (1,) * (S.ndim - 1)
    rz = rp * (np.cos(PH) * (e2 @ KHAT).reshape(sh_) + np.sin(PH) * (e3 @ KHAT).reshape(sh_))
    yz = (Y @ KHAT).reshape(sh_)
    nz = (n @ KHAT).reshape(sh_)
    Lb = L.reshape(sh_)
    u, wu = _gl(0.0, 1.0, nl)
    U, WU = u.reshape((1,) * S.ndim + (-1,)), wu.reshape((1,) * S.ndim + (-1,))
    M = _coef(cs, (1.0, 1.0))                                        # (nc, 4)
    Lam = [0.0, 0.0, 0.0]
    for piece in (0, 1):
        # signed axial extent ln of the piece (z may lie beyond a focus: xi < 0 or xi > L); the piece's length is
        # hypot(ln, rp); its excess over the signed straight extent, hypot - ln, in a form without cancellation
        if piece == 0:
            ln = xi
            xg = xi[..., None] * U
            dz = rz[..., None] * U
        else:
            ln = Lb - xi
            xg = xi[..., None] + (Lb - xi)[..., None] * U
            dz = rz[..., None] * (1.0 - U)
        dlen = np.hypot(ln, rp)
        exc = np.where(ln > 0.0, rp * rp / (dlen + np.abs(ln)), dlen - ln)
        zp = yz[..., None] + nz[..., None] * xg
        base, dlt = [], []
        for m in (1, 2):
            ep = np.exp(1j * m * k * zp)
            th = m * k * dz
            d = ep * (2j * np.sin(0.5 * th) * np.exp(0.5j * th))
            base += [ep.real, ep.imag]
            dlt += [d.real, d.imag]
        sh = (nc,) + xg.shape
        hp = (M @ np.stack(base).reshape(4, -1)).reshape(sh)
        dh = (M @ np.stack(dlt).reshape(4, -1)).reshape(sh)
        hq = hp + dh
        wd = (dlen[..., None] * WU)[None]
        we = (exc[..., None] * WU)[None]
        Lam[0] = Lam[0] + (wd * dh + we * hp).sum(-1)
        if order >= 2:
            Lam[1] = Lam[1] + (wd * dh * (hq + hp) / 2.0 + we * hp * hp / 2.0).sum(-1)
        if order >= 3:
            Lam[2] = Lam[2] + (wd * dh * (hq * hq + hq * hp + hp * hp) / 6.0 + we * hp ** 3 / 6.0).sum(-1)
    Fe = [0.0, 0.0, 0.0]
    if order >= 2:
        sxy = SegBasisV(k, Y, np.zeros_like(Y), nl + 8)
        fxy = _T_fermat(sxy, cs, order)
        Ya = np.broadcast_to(Y.reshape((N,) + (1,) * (S.ndim - 1) + (3,)), Z.shape)
        fa = _T_fermat(SegBasisV(k, Ya, Z, nl), cs, order)
        fb = _T_fermat(SegBasisV(k, Z, np.zeros_like(Z), nl), cs, order)
        ex = lambda a_: a_.reshape(a_.shape + (1,) * (S.ndim - 1))
        for j in (1, 2):
            if j < order:
                Fe[j] = ex(fxy[j]) - fa[j] - fb[j]
    delta = tau2 / (dt0 * (dt0 + L))
    T1, T2, T3 = Txy[:, 0], Txy[:, 1], Txy[:, 2]
    ex = lambda a_: a_.reshape(a_.shape + (1,) * (S.ndim - 1))
    q = tau2 / dt0 ** 3
    rho = [0.0 * T1, T1 * T1 * q / 2.0, q * (T1 * T2 - L * T1 ** 3 / (2.0 * dt0 * dt0))]
    dl = {}
    for j in range(1, order + 1):
        dl[j] = oind ** j * (-Lam[j - 1] + Fe[j - 1]) - ex(delta * Txy[:, j - 1]) + ex(rho[j - 1])
    return dl


def _h_all(k, Z, cs):
    zeta = Z @ KHAT
    E = np.stack([np.cos(k * zeta), np.sin(k * zeta), np.cos(2 * k * zeta), np.sin(2 * k * zeta)]).reshape(4, -1)
    return (_coef(cs, (1.0, 1.0)) @ E).reshape((cs.shape[0],) + zeta.shape)


def _t1grads_all(k, P, Q, cs):
    """Gradients of T1 of P -> Q with respect to P and Q for every medium: (nc, ..., 3) each."""
    gb = T1GradBasis(k, P, Q)
    st = lambda L: np.stack([L[0].real, L[0].imag, L[1].real, L[1].imag]).reshape(4, -1)
    sh = (cs.shape[0],) + gb.d.shape
    M = _coef(cs, (1.0, 1.0))
    S, Sq, Sp = ((M @ st(L)).reshape(sh) for L in (gb.S, gb.Sq, gb.Sp))
    e = gb.e[None]
    d = gb.d[None]
    gQ = e * S[..., None] + (d * Sq)[..., None] * KHAT
    gP = -e * S[..., None] + (d * Sp)[..., None] * KHAT
    return gP, gQ


# ADV_FIX: when set, the axial phase advance that fixes nl and n_te for every pair. With None they follow the largest
# L of the current chunk of pairs, so the node counts change between chunks (a ~1e-10 relative step in the radial
# integrand). This is NOT the main error at small k (2 Dec): the dominant one is roundoff in the optical second-order
# volume, where the bulk term W dl2 and the surface term Ws s1^2/2 cancel ~4000-fold for long near-null pairs
# (k 0.06, L ~ 60, s 1: each ~610 V0, noise ~2.5e-10 V0 each); see the notes in OV3 10.7.
ADV_FIX = None
# EDGE_ANALYTIC (3 Dec): at the ball edge the radial derivatives known in closed form (H0', H0'' of the flat order-0
# integrand f(s)/dt0, T1' = oind h(y), T1'' = oind CO h'(z_y)) are not taken by finite differences, and the others
# (T2', H1') use 9-point 8th-order stencils with the step EDGE_H. The 5-point FD with step 0.05 multiplied by
# r1^2 ~ R^2 and r1^3 ~ R^3 gave the uniform null at T 89 a third-order error of -4.9e-5 (D21 at k 0.045: 1.8e-5).
EDGE_ANALYTIC = True
EDGE_H = 0.5
# EDGE_NREL (5 Dec): the step is min(EDGE_H, R / EDGE_NREL), R the ball radius at this s. With the fixed step 0.5 the
# uniform null at T 8 had D3/D0 - 4.5 = -3.2e-4 (F6.12 I3 failed, development run of 4 Dec); with 0.1, +2.3e-7. At the
# judged ages (R >= 33) the step is 0.42-0.5.
EDGE_NREL = 80.0
# SLACK_EXACT (3 Dec): the slack dl_j of the broken path y -> z -> x is computed by _slack, without subtracting O(L)
# numbers (its first order carried ~1e-16/em1 ~ 1e-12 relative noise for long near-null pairs).
SLACK_EXACT = True


def vols_v(k, Y, tau2, cs, order, oind=1.0, pdens=1.0, quad=(4, 16, 1.0, 12), nl=None):
    """vols_multi vectorised over the media."""
    L, n, e2, e3 = _frames(Y)
    adv = float(ADV_FIX) if ADV_FIX is not None else float(np.max(2.0 * k * L))
    if nl is None:
        nl = int(12 + math.ceil(2.0 * adv))
    nc = cs.shape[0]
    X0 = np.zeros_like(Y)
    sxy = SegBasisV(k, Y, X0, nl + 8)
    dt0 = np.sqrt(L * L + tau2)
    Txy = np.array(sxy.T_all(cs, 3)).transpose(1, 0, 2) * np.array([oind, oind ** 2, oind ** 3])[None, :, None]
    ds = dt_series((Txy[:, 0], Txy[:, 1], Txy[:, 2]), L[None], tau2[None])
    dts = np.stack([ds[1], ds[2], ds[3]], axis=1)                     # (nc, 3, N)
    out = {"Txy": Txy, "dts": dts, "dt0": dt0, "L": L}
    if order == 0:
        return out
    n_sig, te0, te_rad, n_phi = quad
    n_te = int(te0 + math.ceil(te_rad * adv))
    em1 = tau2 / (L * (dt0 + L))
    xs, wx = _gl(0.0, 1.0, n_sig)
    ts, wt = np.polynomial.legendre.leggauss(n_te)
    phs = 2.0 * math.pi * (np.arange(n_phi) + 0.5) / n_phi
    wph = 2.0 * math.pi / n_phi
    SM1 = em1[:, None, None, None] * xs[None, :, None, None]
    S = 1.0 + SM1
    TE = ts[None, None, :, None]
    PH = phs[None, None, None, :]
    c = 0.5 * L
    W = ((em1[:, None, None, None] * wx[None, :, None, None]) * wt[None, None, :, None] * wph
         * c[:, None, None, None] ** 3 * (S * S - TE * TE) * np.ones((1, 1, 1, n_phi)))
    l0 = ((L * em1)[:, None, None, None] * (1.0 - xs)[None, :, None, None]) * np.ones((1, 1, n_te, n_phi))
    V0 = (W * l0).sum((1, 2, 3))
    Z = _points(Y, L, n, e2, e3, S, TE, PH, SM1)
    hz = pdens * _h_all(k, Z, cs)                                    # (nc, N, ns, nte, nph)
    Wc = W[None]
    l0c = l0[None]
    dd = lambda j: dts[:, j - 1][:, :, None, None, None]
    if oind != 0.0 and SLACK_EXACT:
        dl = _slack(k, Y, L, n, e2, e3, S, SM1, TE, PH, cs, order, oind, nl, Txy, tau2, dt0, Z)
    elif oind != 0.0:
        Ya = np.broadcast_to(Y[:, None, None, None, :], Z.shape)
        A_ = SegBasisV(k, Ya, Z, nl).T_all(cs, order)
        B_ = SegBasisV(k, Z, np.zeros_like(Z), nl).T_all(cs, order)
        dl = {j: dd(j) - oind ** j * (A_[j - 1] + B_[j - 1]) for j in range(1, order + 1)}
        del A_, B_
    else:
        dl = {j: 0.0 for j in (1, 2, 3)}
    v = np.zeros((nc, 4, Y.shape[0]))
    v[:, 1] = (Wc * (hz * l0c + dl[1])).sum((2, 3, 4)) / V0
    if order >= 2:
        V2 = (Wc * (hz * hz / 2.0 * l0c + hz * dl[1] + dl[2])).sum((2, 3, 4))
    if order >= 3:
        V3 = (Wc * (hz ** 3 / 6.0 * l0c + hz * hz / 2.0 * dl[1] + hz * dl[2] + dl[3])).sum((2, 3, 4))
    del hz, dl
    if oind != 0.0 and order >= 2:
        SM1s = em1[:, None, None] * np.ones((1, n_te, n_phi))
        Ss = 1.0 + SM1s
        TEs = ts[None, :, None]
        PHs = phs[None, None, :]
        Ws = (wt[None, :, None] * wph * c[:, None, None] ** 3 * (Ss * Ss - TEs * TEs) / L[:, None, None]
              * np.ones((1, 1, n_phi)))[None]
        Zs = _points(Y, L, n, e2, e3, Ss, TEs, PHs, SM1s)
        Ys = np.broadcast_to(Y[:, None, None, :], Zs.shape)
        Xs = np.zeros_like(Zs)
        if SLACK_EXACT:
            sl = _slack(k, Y, L, n, e2, e3, Ss, SM1s, TEs, PHs, cs, min(order, 2), oind, nl, Txy, tau2, dt0, Zs)
            s1, s2 = sl[1], sl[2]
        else:
            a_ = SegBasisV(k, Ys, Zs, nl).T_all(cs, 2)
            b_ = SegBasisV(k, Zs, Xs, nl).T_all(cs, 2)
            s1 = dts[:, 0][:, :, None, None] - oind * (a_[0] + b_[0])
            s2 = dts[:, 1][:, :, None, None] - oind ** 2 * (a_[1] + b_[1])
        V2 = V2 + (Ws * s1 * s1 / 2.0).sum((2, 3))
        if order >= 3:
            hs = pdens * _h_all(k, Zs, cs)
            V3 = V3 + (Ws * (hs * s1 * s1 / 2.0 + s1 * s2)).sum((2, 3))
            dZ = _dpoints(L, n, e2, e3, Ss, TEs, PHs, SM1s)[None]
            _, gya = _t1grads_all(k, Ys, Zs, cs)
            gzb, _ = _t1grads_all(k, Zs, Xs, cs)
            ds1 = -oind * ((gya + gzb) * dZ).sum(-1)
            Sc, TEc = Ss[None], TEs[None]
            dG = (c[None, :, None, None] ** 3
                  * (2.0 * Sc * s1 ** 3 / 6.0 + (Sc * Sc - TEc * TEc) * s1 * s1 * ds1 / 2.0))
            V3 = V3 + (wt[None, None, :, None] * wph * dG).sum((2, 3)) / (L * L)[None]
    if order >= 2:
        v[:, 2] = V2 / V0
    if order >= 3:
        v[:, 3] = V3 / V0
    out["V0"] = V0
    out["v"] = v
    return out


def pair_series_v(k, Y, s, cs, order, oind=1.0, pdens=1.0, quad=(4, 16, 1.0, 12), nl=None):
    """pair_series_multi with vols_v."""
    tau2 = s / _L2
    vo = vols_v(k, Y, tau2, cs, order, oind, pdens, quad, nl)
    w0 = s * s
    g0, g1, g2 = kernel_derivs(w0)
    g3 = _g3(w0)
    v = vo["v"]
    G = [g0[None] * np.ones((cs.shape[0], 1)), g1 * v[:, 1], g1 * v[:, 2] + g2 * v[:, 1] ** 2 / 2.0,
         g1 * v[:, 3] + g2 * v[:, 1] * v[:, 2] + g3 * v[:, 1] ** 3 / 6.0]
    dt = [vo["dt0"][None] * np.ones((cs.shape[0], 1)), vo["dts"][:, 0], vo["dts"][:, 1], vo["dts"][:, 2]]
    m = [x / (2.0 * _L2) for x in sinv(dt)]
    hx = 2.0 * np.real(cs[:, 0] + cs[:, 1])[:, None]
    hy = _h_all(k, Y, cs)
    c1 = pdens * (hx + hy)
    Pxy = [np.ones_like(c1), c1, c1 * c1 / 2.0, c1 ** 3 / 6.0]
    F = smul(smul(m, Pxy), G)
    return np.stack(F[:order + 1], axis=1), vo


def row_multi(k, T, amps=((1.0, 0.0),), order=3, oind=1.0, pdens=1.0, nth=8, mult=1.0, n_s=12, s_top=12.0,
              quad=(4, 16, 1.0, 12), hfd=0.05, chunk=12, verbose=False, cos_sel=None):
    """row() with all phases and amplitudes at once (the mode basis computed once per geometry)."""
    t0 = time.time()
    cs = combos_of(amps, nth)
    nc = cs.shape[0]
    cos, wa = angle_nodes(2.0 * k, T, mult)
    se = s_panels(s_top)
    tot = np.zeros((nc, order + 1))
    for i, cc in enumerate(cs):
        hx = 2.0 * float(np.real(cc[0] + cc[1]))
        tot[i] += [(pdens * hx) ** j / math.factorial(j) for j in range(order + 1)]
    idx = range(cos.size) if cos_sel is None else cos_sel
    for a_i in idx:
        nv = direction(float(cos[a_i]))
        for lo, hi in zip(se[:-1], se[1:]):
            ss, ws = _gl(lo, hi, n_s)
            for s, w_s in zip(ss, ws):
                R = math.sqrt(T * T - s / _L2)
                rh, wr = rho_nodes(R, k, mult)
                acc = np.zeros((nc, order + 1))
                for j0 in range(0, rh.size, chunk):
                    r = rh[j0:j0 + chunk]
                    F, _ = pair_series_v(k, r[:, None] * nv[None, :], np.full(r.size, s), cs, order, oind,
                                         pdens, quad)
                    acc += (F * (wr[j0:j0 + chunk] * r * r)[None, None, :]).sum(-1)
                if oind != 0.0 and order >= 1:
                    rb = R + np.array([-2.0, -1.0, 0.0, 1.0, 2.0]) * hfd
                    Fb, vb = pair_series_v(k, rb[:, None] * nv[None, :], np.full(5, s), cs, min(order, 2), oind,
                                           pdens, quad)
                    H = Fb * (rb * rb)[None, None, :]
                    t = vb["Txy"]                                            # (nc, 3, 5)
                    d1 = lambda f: (f[..., 0] - 8 * f[..., 1] + 8 * f[..., 3] - f[..., 4]) / (12 * hfd)
                    d2 = lambda f: (-f[..., 0] + 16 * f[..., 1] - 30 * f[..., 2] + 16 * f[..., 3] - f[..., 4]) \
                        / (12 * hfd * hfd)
                    t1, t2, t3 = t[:, 0, 2], t[:, 1, 2], t[:, 2, 2]
                    t1p, t1pp, t2p = d1(t[:, 0]), d2(t[:, 0]), d1(t[:, 1])
                    r1 = -t1
                    r2 = -t2 - t1p * r1
                    r3 = -t3 - t1p * r2 - t1pp * r1 * r1 / 2.0 - t2p * r1
                    H0, H0p, H0pp = H[:, 0, 2], d1(H[:, 0]), d2(H[:, 0])
                    acc[:, 1] += H0 * r1
                    if order >= 2:
                        H1, H1p = H[:, 1, 2], d1(H[:, 1])
                        acc[:, 2] += H0 * r2 + H1 * r1 + H0p * r1 * r1 / 2.0
                    if order >= 3:
                        H2 = H[:, 2, 2]
                        acc[:, 3] += (H0 * r3 + H1 * r2 + H2 * r1 + H0p * r1 * r2 + H1p * r1 * r1 / 2.0
                                      + H0pp * r1 ** 3 / 6.0)
                tot += wa[a_i] * w_s * acc
        if verbose:
            print(f"  direction {a_i + 1}/{cos.size} ({time.time() - t0:.0f} s)", flush=True)
    D = _A4 * tot.reshape(len(amps), nth, order + 1).mean(1)
    return {"k": k, "T": T, "D": {amp: D[i] for i, amp in enumerate(amps)}, "n_ang": int(cos.size),
            "time": time.time() - t0}


def dir_contrib(args):
    """The contribution of one direction cos(n, khat) = CO (without its weight): (nc, order + 1)."""
    k, T, CO, cs, order, oind, pdens, mult, n_s, s_top, quad, hfd, chunk = args[:13]
    global ADV_FIX
    ADV_FIX = args[13] if len(args) > 13 else None
    nc = cs.shape[0]
    nv = direction(float(CO))
    se = s_panels(s_top)
    tot = np.zeros((nc, order + 1))
    for lo, hi in zip(se[:-1], se[1:]):
        ss, ws = _gl(lo, hi, n_s)
        for s, w_s in zip(ss, ws):
            R = math.sqrt(T * T - s / _L2)
            rh, wr = rho_nodes(R, k, mult)
            acc = np.zeros((nc, order + 1))
            for j0 in range(0, rh.size, chunk):
                r = rh[j0:j0 + chunk]
                F, _ = pair_series_v(k, r[:, None] * nv[None, :], np.full(r.size, s), cs, order, oind, pdens, quad)
                acc += (F * (wr[j0:j0 + chunk] * r * r)[None, None, :]).sum(-1)
            if oind != 0.0 and order >= 1:
                if EDGE_ANALYTIC:
                    he, ce = min(EDGE_H, R / EDGE_NREL), 4
                    rb = R + np.arange(-4.0, 5.0) * he
                    c1 = np.array([1 / 280, -4 / 105, 1 / 5, -4 / 5, 0.0, 4 / 5, -1 / 5, 4 / 105, -1 / 280]) / he
                    c2 = np.array([-1 / 560, 8 / 315, -1 / 5, 8 / 5, -205 / 72, 8 / 5, -1 / 5, 8 / 315, -1 / 560]) / he ** 2
                    d1 = lambda f: f @ c1
                    d2 = lambda f: f @ c2
                else:
                    ce = 2
                    rb = R + np.array([-2.0, -1.0, 0.0, 1.0, 2.0]) * hfd
                    d1 = lambda f: (f[..., 0] - 8 * f[..., 1] + 8 * f[..., 3] - f[..., 4]) / (12 * hfd)
                    d2 = lambda f: (-f[..., 0] + 16 * f[..., 1] - 30 * f[..., 2] + 16 * f[..., 3] - f[..., 4]) \
                        / (12 * hfd * hfd)
                Fb, vb = pair_series_v(k, rb[:, None] * nv[None, :], np.full(rb.size, s), cs, min(order, 2), oind,
                                       pdens, quad)
                H = Fb * (rb * rb)[None, None, :]
                t = vb["Txy"]
                t1, t2, t3 = t[:, 0, ce], t[:, 1, ce], t[:, 2, ce]
                t1p, t1pp, t2p = d1(t[:, 0]), d2(t[:, 0]), d1(t[:, 1])
                if EDGE_ANALYTIC:
                    zy = R * CO
                    e1, e2 = np.exp(1j * k * zy), np.exp(2j * k * zy)
                    t1p = oind * 2.0 * np.real(cs[:, 0] * e1 + cs[:, 1] * e2)
                    t1pp = oind * CO * 2.0 * np.real(1j * k * cs[:, 0] * e1 + 2j * k * cs[:, 1] * e2)
                r1 = -t1
                r2 = -t2 - t1p * r1
                r3 = -t3 - t1p * r2 - t1pp * r1 * r1 / 2.0 - t2p * r1
                H0, H0p, H0pp = H[:, 0, ce], d1(H[:, 0]), d2(H[:, 0])
                if EDGE_ANALYTIC:
                    a_ = s / _L2
                    q_ = R * R + a_
                    fs = H0 * math.sqrt(q_) / (R * R)
                    H0p = fs * R * (R * R + 2.0 * a_) / q_ ** 1.5
                    H0pp = fs * a_ * (2.0 * a_ - R * R) / q_ ** 2.5
                acc[:, 1] += H0 * r1
                if order >= 2:
                    H1, H1p = H[:, 1, ce], d1(H[:, 1])
                    acc[:, 2] += H0 * r2 + H1 * r1 + H0p * r1 * r1 / 2.0
                if order >= 3:
                    H2 = H[:, 2, ce]
                    acc[:, 3] += (H0 * r3 + H1 * r2 + H2 * r1 + H0p * r1 * r2 + H1p * r1 * r1 / 2.0
                                  + H0pp * r1 ** 3 / 6.0)
            tot += w_s * acc
    return tot


def row_par(k, T, amps=((1.0, 0.0),), order=3, oind=1.0, pdens=1.0, nth=8, mult=1.0, n_s=8, s_top=12.0,
            quad=(4, 12, 0.5, 8), hfd=0.05, chunk=12, workers=2, sym=True, adv_fix=None):
    """The row with a process pool over the directions (sym: only cos > 0, doubled; see below)."""
    from multiprocessing import Pool
    t0 = time.time()
    cs = combos_of(amps, nth)
    nc = cs.shape[0]
    cos, wa = angle_nodes(2.0 * k, T, mult)
    tot = np.zeros((nc, order + 1))
    for i, cc in enumerate(cs):
        hx = 2.0 * float(np.real(cc[0] + cc[1]))
        tot[i] += [(pdens * hx) ** j / math.factorial(j) for j in range(order + 1)]
    if sym:
        # z -> -z maps (CO, th) to (-CO, -th); the phase set is closed under th -> -th, so the directions CO < 0
        # equal those with CO > 0 (the angle nodes are symmetric and have no node at 0)
        assert np.allclose(np.sort(cos), np.sort(-cos)) and not np.any(cos == 0.0)
        sel = cos > 0
        cos, wa = cos[sel], 2.0 * wa[sel]
    jobs = [(k, T, float(CO), cs, order, oind, pdens, mult, n_s, s_top, quad, hfd, chunk, adv_fix) for CO in cos]
    with Pool(workers) as pool:
        parts = pool.map(dir_contrib, jobs, chunksize=1)
    for w, part in zip(wa, parts):
        tot += w * part
    D = _A4 * tot.reshape(len(amps), nth, order + 1).mean(1)
    return {"k": k, "T": T, "D": {amp: D[i] for i, amp in enumerate(amps)}, "n_ang": int(cos.size),
            "per_dir": [p.tolist() for p in parts], "time": time.time() - t0}


def kappa_row(k, n, workers=2, mult=1.0, nth=8, oind=1.0, pdens=1.0, n_s=16, part="both", adv_fix="auto"):
    """One row of the F6.12 reading: D20 from (1, 0) at second order, D21 from (1, 1) at third order;
    K_dir = -8 D20 / k^2, beta - 1 = D21 / (3 D20), kappa3 = 64 D21 / (3 k^2) (OV3 10.2, u = b h / 2)."""
    # n_s: Gauss nodes per kernel panel in s. 8 is NOT enough at small k: the edge terms of the optical ball grow
    # like T^2 and cancel against the bulk only after the s integral (k 0.08: K_dir 1.023473 / 1.022505 / 1.022563
    # at n_s 8 / 12 / 16, F6.8g combination 1.022564); default 16.
    # part: "2" (D20 only), "3" (D21 only) or "both"; the parts are combined in the reading (kappa_combine).
    T = n / k
    if adv_fix == "auto":
        adv_fix = 2.0 * k * T                     # every pair has L <= T: one node rule for the whole row
    out = {"k": k, "n": n, "T": T, "mult": mult, "nth": nth, "n_s": n_s, "part": part, "adv_fix": adv_fix,
           "time": 0.0}
    nan = float("nan")
    D20 = D21 = nan
    if part in ("2", "both"):
        r2 = row_par(k, T, ((1.0, 0.0),), 2, oind, pdens, nth, mult, n_s=n_s, workers=workers, adv_fix=adv_fix)
        D20 = float(r2["D"][(1.0, 0.0)][2])
        out["time"] += r2["time"]
    if part in ("3", "both"):
        r3 = row_par(k, T, ((1.0, 1.0),), 3, oind, pdens, nth, mult, n_s=n_s, workers=workers, adv_fix=adv_fix)
        D21 = float(r3["D"][(1.0, 1.0)][3])
        out["D2_11"] = float(r3["D"][(1.0, 1.0)][2])
        out["time"] += r3["time"]
    out.update({"D20": D20, "D21": D21, "K_dir": -8.0 * D20 / k / k, "beta_m1": D21 / (3.0 * D20),
                "kappa3": 64.0 * D21 / (3.0 * k * k)})
    return out


def main():
    import json
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["row", "rows"])
    ap.add_argument("--k", type=float, default=0.12)
    ap.add_argument("--ks", default="0.12")
    ap.add_argument("--n", type=float, default=4.0)
    ap.add_argument("--order", type=int, default=2)
    ap.add_argument("--oind", type=float, default=1.0)
    ap.add_argument("--pdens", type=float, default=1.0)
    ap.add_argument("--nth", type=int, default=8)
    ap.add_argument("--mult", type=float, default=1.0)
    ap.add_argument("--amps", default="1,0")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--n_s", type=int, default=16)
    ap.add_argument("--part", choices=["2", "3", "both"], default="both")
    a = ap.parse_args()
    if a.stage == "rows":
        stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
        res = []
        for k in [float(x) for x in a.ks.split(",")]:
            r = kappa_row(k, a.n, a.workers, a.mult, a.nth, a.oind, a.pdens, a.n_s, a.part)
            res.append(r)
            print(f"k {k:g} n {a.n:g} T {r['T']:.2f} mult {a.mult:g} n_s {a.n_s} part {a.part}: D20 {r['D20']:+.9e} D21 {r['D21']:+.9e}  "
                  f"K_dir {r['K_dir']:.6f}  beta-1 {r['beta_m1']:+.6f}  kappa3 {r['kappa3']:+.5f}  ({r['time']:.0f} s)",
                  flush=True)
            with open(f"diag/out/ov3_beta3_rows_{stamp}_p{a.part}.json", "w") as f:
                json.dump({"args": vars(a), "rows": res}, f, indent=1)
        return
    vals = [float(x) for x in a.amps.split(",")]
    amps = tuple((vals[i], vals[i + 1]) for i in range(0, len(vals), 2))
    r = row_par(a.k, a.n / a.k, amps, a.order, a.oind, a.pdens, a.nth, a.mult, workers=a.workers)
    k = a.k
    for amp, Dv in r["D"].items():
        line = f"k {k:g} n {a.n:g} oind {a.oind:g} pdens {a.pdens:g} amp {amp}: " + \
               " ".join(f"D{j} {Dv[j]:+.8e}" for j in range(len(Dv)))
        if len(Dv) > 2:
            line += f"  | -8 D2/k^2 {-8 * Dv[2] / k / k:.6f}  D2/(1.5 k^2) {Dv[2] / (1.5 * k * k):.6f}"
        print(line, flush=True)
    print(f"({r['time']:.0f} s, {r['n_ang']} directions)")


if __name__ == "__main__":
    main()
