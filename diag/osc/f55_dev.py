"""
F5.5 development in 2+1 (decides nothing): is the oscillon a source of the order's growth, with the active mass the
theory gives it?
=====================================================================================================================
The B3 growth (diag/b3_growth.grow, unchanged; the active side of F5.2d): every candidate gets the field by the chain
weight rule (variant B) from its realised past and the potential
    L(v) = -(kappa/rho) sum w(L_uv) q(u) - (kappa/2) s(t_v) f(v),   q = s [3V + (pi - phi) mu sin phi / 2] - s'' f / 2,
f = phi (2 pi - phi) / 2 (f(0) = 0 on the vacuum of the oscillon), the load being the trace of T, 3V + X/2; it is
realised with probability exp(Lmin - L) (density rho Pi^-1) and its cones follow Pi^2. Here the matter is the prepared
oscillon (A 3, R0 3, at rest at the centre of a square pyramid) instead of the kink wall. phi0: the flat free massless
wave of its data (declared approximation: on the curved order phi0 is wrong at O(kappa) times its value, so the
potential at O(kappa^2)); the term -s' d_t f of the load, zero for the static kink, is left out (it acts only while
gravity is switched on, t1 to t2).

Continuum reference (first order in kappa): the radial sine-Gordon oscillon phi_c(t, r) in flat 2+1, its trace load
q_c = s(t) [3V + X/2], X = -phi_t^2 + phi_r^2, and L_c from L_tt - lap L = -kappa q_c (the operator whose Green weight
the rule realises). For an oscillon the time average of the integrated trace load is its energy (von Laue), so the
active mass the theory predicts is E.

Readout (coordinates, declared): r_L = sum L L_c / sum L_c^2 over the realised events of a late band, inside (r < 3)
and outside (r in [4, 8)) the oscillon; binned profiles.

    python -m diag.osc.f55_dev --rho 10 --T 10
"""
from __future__ import annotations

import argparse
import math
import time

import numpy as np

from core.order.sprinkle import derive_seed
from diag import b0_chain_field as B0
from diag import b3_growth as B3
from diag.osc import osc_2p1_order as O

CALIB = B3.CALIB


def radial_osc(A, R0, T, dr=0.02, rmax=40.0):
    """sine-Gordon radial oscillon: phi and phi_t on a (t, r) grid (every 0.02)."""
    N = int(rmax / dr); r = (np.arange(N) + 0.5) * dr; dt = 0.4 * dr
    p = A * np.exp(-r * r / (R0 * R0)); v = np.zeros(N); rp, rm = r + 0.5 * dr, r - 0.5 * dr

    def acc(p):
        pm = np.concatenate([[p[0]], p[:-1]]); pp = np.concatenate([p[1:], [p[-1]]])
        return (rp * (pp - p) - rm * (p - pm)) / (r * dr * dr) - np.sin(p)
    ts, P, V = [0.0], [p.copy()], [v.copy()]; a = acc(p); every = int(round(0.02 / dt))
    for s in range(1, int(round(T / dt)) + 1):
        v += 0.5 * dt * a; p = p + dt * v; a = acc(p); v += 0.5 * dt * a
        if s % every == 0:
            ts.append(s * dt); P.append(p.copy()); V.append(v.copy())
    return np.array(ts), r, np.array(P), np.array(V)


def free_wave(f0, r, T, dr=0.02):
    """free massless radial 2+1 wave of data (f0, 0)."""
    dt = 0.4 * dr; rp, rm = r + 0.5 * dr, r - 0.5 * dr; p = f0.copy(); v = np.zeros_like(p)
    def acc(p):
        pm = np.concatenate([[p[0]], p[:-1]]); pp = np.concatenate([p[1:], [p[-1]]])
        return (rp * (pp - p) - rm * (p - pm)) / (r * dr * dr)
    ts, out = [0.0], [p.copy()]; a = acc(p); every = int(round(0.02 / dt))
    for s in range(1, int(round(T / dt)) + 1):
        v += 0.5 * dt * a; p = p + dt * v; a = acc(p); v += 0.5 * dt * a
        if s % every == 0:
            ts.append(s * dt); out.append(p.copy())
    return np.array(ts), r, np.array(out)


def ramp(t, t1, t2):
    u = np.clip((t - t1) / (t2 - t1), 0, 1)
    return u * u * (3 - 2 * u)


def radial_L(tg, rg, src, dr=0.02):
    """L_tt = L_rr + L_r/r - src(t, r), zero data, on the grid of src (every 0.02 in t)."""
    N = rg.size; r = rg; dt = 0.4 * dr; rp, rm = r + 0.5 * dr, r - 0.5 * dr
    p = np.zeros(N); v = np.zeros(N); out = [p.copy()]
    sub = int(round((tg[1] - tg[0]) / dt))
    damp = np.where(r > r[-1] - 6, 0.02 * ((r - (r[-1] - 6)) / 6) ** 2, 0.0)

    def acc(p, S):
        pm = np.concatenate([[p[0]], p[:-1]]); pp = np.concatenate([p[1:], [p[-1]]])
        return (rp * (pp - p) - rm * (p - pm)) / (r * dr * dr) - S
    for i in range(tg.size - 1):
        for k in range(sub):
            f = (k + 0.5) / sub
            S = (1 - f) * src[i] + f * src[i + 1]
            v += dt * acc(p, S); v *= (1 - damp); p = p + dt * v
        out.append(p.copy())
    return np.array(out)


def run(rho, T, kappa, seed, A=3.0, R0=3.0, t1=2.0, t2=3.0, Lmin=-0.7, bin_=0.5, cvac=0.0, from0=False):
    X = T + 7.0
    t, x, y = B3.sprinkle_pyramid(rho * math.exp(-Lmin), X, X, T, seed)
    r = np.hypot(x, y)
    mark = np.random.default_rng(derive_seed(seed, "marks")).uniform(0, 1, t.size)
    tgf, rgf, free = O.radial_solution(A, R0, T, False, rmax=X * 1.5 + 2)
    phi0 = O.interp(tgf, rgf, free, t, r)
    wL = B0.weight_table("B", rho, CALIB)
    tc = 1.15 * (12.0 * 25.0 / (math.pi * rho)) ** (1.0 / 3.0)
    a0 = time.time()
    from diag.osc import f55_growth as FG
    Lextra = np.zeros(t.size)
    if from0:      # gravity on from t = 0 (s = 1): the initial-surface term kappa f_free / 2
        t1, t2 = -2.0, -1.0
        rr = (np.arange(int((X * 1.5 + 2) / 0.02)) + 0.5) * 0.02
        f0 = cvac * A * np.exp(-rr ** 2 / R0 ** 2) - 0.5 * (A * np.exp(-rr ** 2 / R0 ** 2)) ** 2
        tff, rff, ffree = free_wave(f0, rr, T)
        Lextra = 0.5 * kappa * O.interp(tff, rff, ffree, t, r)
    real, phi, L, Pi, q, ls, le, links, over = FG.grow(t, x, y, mark, phi0, float(rho), 1.0, float(kappa), wL, tc * tc,
                                                       Lmin, t1, t2, X, X, 0.25, bin_, bin_, True, float(cvac), Lextra, np.zeros(t.size), 1.0, 3)
    sec = time.time() - a0
    # continuum
    tg, rg, PH, PT = radial_osc(A, R0, T, rmax=X * 1.5 + 8)
    s = ramp(tg, t1, t2)[:, None]
    PR = np.gradient(PH, rg, axis=1)
    qc = s * (3 * (1 - np.cos(PH)) + 0.5 * (-PT ** 2 + PR ** 2))
    Lc_tab = radial_L(tg, rg, kappa * qc)
    Lc = O.interp(tg, rg, Lc_tab, t, r)
    phic = O.interp(tg, rg, PH, t, r)
    R = real
    out = {"N": int(R.sum()), "Ncand": int(t.size), "over": int(over), "sec": sec, "minL": float(L[R].min())}
    for name, (r0, r1) in (("inside", (0.0, 3.0)), ("outside", (4.0, 8.0))):
        for (a, b) in ((max(t2, 0.0) + 1.0, max(t2, 0.0) + 3.5), (T - 3.0, T)):
            m = R & (r >= r0) & (r < r1) & (t >= a) & (t < b)
            out[f"rL_{name}_{a:g}-{b:g}"] = float(np.sum(L[m] * Lc[m]) / np.sum(Lc[m] ** 2))
    prof = []
    m = R & (t >= T - 3.0)
    for rb in np.arange(0.0, 9.0, 1.0):
        mm = m & (r >= rb) & (r < rb + 1)
        prof.append((rb + 0.5, float(L[mm].mean()), float(Lc[mm].mean()), int(mm.sum())))
    out["profile"] = prof
    cen = R & (r < 0.75)
    out["phi_c"] = [(a + 0.25, float(phi[cen & (t >= a) & (t < a + 0.5)].mean()),
                     float(phic[cen & (t >= a) & (t < a + 0.5)].mean())) for a in np.arange(0, T - 0.49, 0.5)]
    acc = np.exp(np.minimum(Lmin - L, 0.0))
    late = t > t2
    out["dens"] = float(R[late].sum() / acc[late].sum())
    # the energy of the continuum oscillon (r < 8) at the end, for the reading of the active mass
    i = -1
    e = 2 * np.pi * rg * (0.5 * PT[i] ** 2 + 0.5 * PR[i] ** 2 + 1 - np.cos(PH[i]))
    out["E_core"] = float(np.trapezoid(e[rg < 8], rg[rg < 8]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rho", type=float, default=10.0)
    ap.add_argument("--T", type=float, default=10.0)
    ap.add_argument("--kappa", type=float, default=0.01)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--cvac", type=float, default=0.0)
    ap.add_argument("--from0", action="store_true")
    a = ap.parse_args()
    o = run(a.rho, a.T, a.kappa, derive_seed(49000, "F55dev", a.rho, a.seed), cvac=a.cvac, from0=a.from0)
    print(f"rho {a.rho:g} T {a.T:g} kappa {a.kappa}: N {o['N']} of {o['Ncand']}, {o['sec']:.0f} s, overflow {o['over']}, "
          f"min L {o['minL']:+.4f}, density {o['dens']:.4f}, E_core {o['E_core']:.2f}")
    for k, v in o.items():
        if k.startswith("rL_"):
            print(f"  {k}: {v:.4f}")
    print("  late profile r, L(order), L(continuum), n:")
    for row in o["profile"]:
        print("   %4.1f  %+.5f  %+.5f  %d" % row)
    print("  centre phi order / exact:", " ".join(f"{t:.2f}:{p:+.2f}/{q:+.2f}" for t, p, q in o["phi_c"][::2]))


if __name__ == "__main__":
    main()
