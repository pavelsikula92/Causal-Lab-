"""
H6 / F6.13b (development, decides nothing): the mixed row of F6.8b2 with the spheroid pieces in extended precision.

age_T_review section 11: the noise of the F6.8b2 null is the cancellation in Dm = mean[(L/dt) D_xy - broken] (and Qm)
near the light cone; float64 gives Dm an absolute error ~1e-16 L, which AV = 4 dt/tau^2 multiplies. Here the delay
dt = sqrt(RS^2 + s/l2) and the whole spheroid average are computed in numpy long double (80-bit on x86-64 Linux; on
Windows long double is float64, so this runs in Linux only). The frozen file is not changed: this process replaces
the module attribute _pair_terms of F6_08b2 by _pair_terms_ld (same formulas, long double where it matters).
Usage: PYTHONPATH=. python3 diag/h6_mixed_ld.py [workers]
"""
from __future__ import annotations

import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from phases.F6_order_dynamics import F6_08a_bd_action_conformal as F68A
from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S

LD = np.longdouble
C5 = [-2.0, 28.0, -82.0, 88.0, -32.0]
BD = list(F68A.BD_COEFFS[4])
PI = LD("3.14159265358979323846264338327950288")


def _gl_ld(a, b, n):
    x, w = np.polynomial.legendre.leggauss(int(n))
    x, w = x.astype(LD), w.astype(LD)
    return LD(0.5) * (b - a) * (x + 1) + a, LD(0.5) * (b - a) * w


def _ediv_ld(num, p, base):
    num, p = np.broadcast_arrays(num, p)
    small = np.abs(p) < LD("1e-5")
    out = np.asarray(base * (1 + LD(0.5) * 1j * p - p * p / 6 - 1j * p ** 3 / 24), dtype=np.clongdouble) \
        * np.ones(p.shape, dtype=np.clongdouble)
    np.divide(num, 1j * p, out=out, where=~small)
    return out


def spheroid_pieces_ld(k, CO, RS, dt, n_sig, n_te, n_phi):
    """F6_08b2.spheroid_pieces in long double (RS, dt long double arrays)."""
    k = LD(k)
    CO = LD(CO)
    L = RS[..., None, None]
    dtt = dt[..., None, None]
    c = LD(0.5) * L
    smax = np.maximum(dtt / np.maximum(L, LD("1e-300")), LD(1))
    kpar = k * CO
    kperp = k * np.sqrt(np.maximum(1 - CO * CO, LD(0)))
    x_ = kpar * RS / 2
    sinc = np.where(np.abs(x_) > LD("1e-6"), np.sin(x_) / np.where(x_ == 0, 1, x_), 1 - x_ * x_ / 6)
    Dxy = RS * np.exp(1j * x_) * sinc
    LDxy = (RS / dt * Dxy)[..., None, None]
    xs, ws = _gl_ld(LD(0), LD(1), n_sig)
    ts, wt = _gl_ld(LD(-1), LD(1), n_te)
    te = ts[:, None]
    wte = wt[:, None]
    cph = np.cos(2 * PI * (np.arange(n_phi, dtype=LD) + LD(0.5)) / n_phi)[None, :]
    eL = np.exp(1j * kpar * L)
    num_D = np.zeros(RS.shape, dtype=np.clongdouble)
    num_Q = np.zeros(RS.shape, dtype=np.clongdouble)
    den = np.zeros(RS.shape, dtype=LD)
    for x, wx in zip(xs, ws):
        sig = 1 + (smax - 1) * x
        jac = (smax - 1) * wx
        xi = c * (1 + sig * te)
        d1 = c * (sig + te)
        d2 = c * (sig - te)
        rp = c * np.sqrt(np.maximum((sig * sig - 1) * (1 - te * te), LD(0)))
        wb = jac * wte * c ** 3 * (sig * sig - te * te) / n_phi
        ko = kpar * (L - xi) + kperp * rp * cph
        kzy = ko - kpar * L
        eko = np.exp(1j * ko)
        broken = d1 * _ediv_ld(eko - eL, kzy, eL) + d2 * _ediv_ld(eko - 1, ko, LD(1))
        dlt = LDxy - broken
        wbb = np.broadcast_to(wb, dlt.shape)
        num_D += (wbb * dlt).sum(axis=(-2, -1))
        num_Q += (wbb * eko * np.conj(dlt)).sum(axis=(-2, -1))
        den += wbb.sum(axis=(-2, -1))
    ok = den > 0
    dd = np.where(ok, den, 1)
    return np.where(ok, num_D / dd, 0), np.where(ok, num_Q / dd, 0), Dxy


def _pair_terms_ld(k, CO, RS, s, dt, quad):
    """F6_08b2._pair_terms with dt recomputed and the spheroid pieces, AV, beta and gamma in long double."""
    n_sig, te0, te_per_rad, n_phi = quad
    RSl, sl = RS.astype(LD), s.astype(LD)
    L2 = LD(S._L2)
    dtl = np.sqrt(RSl * RSl + sl / L2)
    tau2 = sl / L2
    g0, g1, g2 = F68A.kernel_derivs(s * s)
    ph = np.exp(1j * k * CO * RS)
    one = 1.0 + ph
    M = F68A.mean_exp_diamond(k, RS, CO, dt) if k > 0 else np.ones(RS.shape, complex)
    n_te = int(te0 + math.ceil(te_per_rad * abs(k * CO) * (float(np.max(RS)) if RS.size else 0.0)))
    Dm, Qm, Dxy = spheroid_pieces_ld(k, CO, RSl, dtl, n_sig, n_te, n_phi)
    AV = np.where(tau2 > 0, 4 * dtl / np.maximum(tau2, LD("1e-4000")), LD(0))
    Ml = M.astype(np.clongdouble)
    alpha = 4.0 * M
    beta = (3 * Ml + AV * Dm).astype(complex)
    gam = (6 + 2 * AV * np.real(Qm)).astype(float)
    mu = (-RSl * Dxy / (dtl * dtl)).astype(complex)
    mixed = (12.0 * (1.0 + ph.real) * g0
             + 2.0 * g1 * np.real(one * np.conj(beta))
             + 1.5 * g1 * np.real(alpha * np.conj(one))
             + 0.5 * g2 * np.real(alpha * np.conj(beta)) + g1 * gam
             + 0.5 * np.real((4.0 * one * g0 + g1 * alpha) * np.conj(mu)))
    conf = (1.0 + ph.real) * g0 + np.real(one * np.conj(M)) * g1 + 0.5 * np.abs(M) ** 2 * g2 + 0.5 * g1
    return mixed, conf, n_te


def task(args):
    name, k, T, prec = args
    F68A.BD_COEFFS[4] = list(C5 if name == "C5" else BD)
    if prec == "ld":
        S._pair_terms = _pair_terms_ld
    t = time.time()
    r = S.mixed_row(k, T, 1.0, (4, 16, 0.8, 8, 16), 32)
    return args, r, time.time() - t


if __name__ == "__main__":
    w = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    jobs = [("C5", 0.0, 320.0, "ld"), ("C5", 0.0, 320.0 * (1 + 1e-13), "ld"), ("BD", 0.0, 320.0, "ld"),
            ("C5", 0.05, 320.0, "ld"), ("C5", 0.1, 80.0, "ld"), ("C5", 0.1, 80.0, "f64")]
    with ProcessPoolExecutor(w) as ex:
        for a, r, dt in ex.map(task, jobs):
            extra = f"  Kab {r['Kab']:.6f}  Kc {r['Kc']:.6f}" if "Kab" in r else ""
            print(f"{a[0]} k {a[1]} T {a[2]!r} {a[3]}: J_ab {r['J_ab']:+.6e}  J_c {r['J_c']:+.4e}{extra}  ({dt:.0f} s)",
                  flush=True)
