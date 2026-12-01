"""
Q.4-dev, D1 (development, decides nothing): the cusp term with the soft mode quantised. Card docs/quantum/
Q4_card_draft.md (draft 0); decision 56 (1 Dec): construction R2, reference E_0, null = the classical needle and a
classical blur of the same width, hbar dimensionless; the card is frozen only if D1 confirms numerical stability and
the convergence of the plane integral.

The normal form of the cusp (diag/f68i_d2b_nf.py; f68i_dev section 6.2; lambda = 1, N' = 1):
    V(a) = a^4/4 + sig a^2/2 + tau a,
    classical needle   w(c)    = int da [c - (V - Vmin)]_+^{3/2}                     (f68i_d2b_nf.w_of_c),
    quantum needle     w_h(c)  = (3 pi hbar / (2 sqrt 2)) sum_n (c - (E_n - E_0))_+,  E_n the levels of
                                 H = -(hbar^2/2) d^2/da^2 + V(a)  (Weyl's law for the Riesz mean of order 1: w_h -> w
                                 as hbar -> 0 when the reference is Vmin),
    blurred needle     w_b(c)  = int da E_y[(c - (V - Vmin) - y)_+^{3/2}],  y ~ N(0, ell^2),  ell = e0 hbar^(4/3)
                                 (e0 = E_0 - Vmin of the pure quartic at hbar = 1: the zero-point width at the cusp),
    A = w / c^2,  J = int_0^inf ds g0(s^2 A(gamma s)),  I(gamma) = int dsig dtau J  (classical: C gamma^(11/7)).

Stages (python -m diag.q4_dev <stage> [options]):
    checks    the levels (grid halving, harmonic spacing, pure-quartic E_0), Weyl (w_h with Vmin -> w), J_h against
              doubled s nodes, symmetry in tau;
    scan      J_h, J_blur and the classical J away from the cusp (sig 1..16, three tau) and against gamma;
    domain    the plane integral of each needle over growing domains (|sig_hat| <= 1 ... 1024, tau_hat <= 0.1 ... 30
              max(|sig|,1)^1.5), without tail fits, at several gamma: does it settle or grow;
    plane     I_h, I_b and I_0 on the f68i_d2b_nf plane at the given hbar and gamma, with the sig tails of each
              (power fits as f68i_d2b_nf.plane) reported separately;
Output diag/out/q4_dev_<stage>_<UTC time>.json and .txt.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time
from multiprocessing import Pool

import numpy as np
from scipy.linalg import eig_banded
from scipy.special import pbdv, gamma as Gfun

from diag import f68i_d2b_nf as NF

E0_QUARTIC = 0.5 * 2 ** (-1 / 3) * 1.0603620905     # -1/2 d^2 + x^4/4 from -d^2 + x^4 (E_0 = 1.0603620905)
KW = 3 * math.pi / (2 * math.sqrt(2))
PTS_PER_WAVE = 40
DECAY = 30.0                                         # int sqrt(2 (V - E_top)) / hbar beyond the top turning points
NMAX = 200000
C_CUSP = -8.8324e-3


def V(a, sig, tau):
    return a ** 4 / 4 + sig * a * a / 2 + tau * a


# ------------------------------------------------------------------------------------------------ levels

def _domain(sig, tau, hb, etop):
    """[lo, hi] containing every point with V - Vmin <= etop plus a decay margin of DECAY (in units of hbar)."""
    r, Ve = NF.extrema(sig, tau)
    vmin = float(Ve.min())
    amin = float(r[np.argmin(Ve)])
    out = []
    for d in (-1.0, 1.0):
        # the outermost turning point at V - vmin = etop on this side (V is quartic: monotone beyond the extrema)
        a = amin + d * max(1e-3, (4 * (etop + abs(sig) ** 2 + 1.0)) ** 0.25) * 2.0
        lo, hi = (a, amin) if d < 0 else (amin, a)
        x = np.linspace(min(lo, hi), max(lo, hi), 20001)
        u = V(x, sig, tau) - vmin - etop
        idx = np.nonzero(u <= 0)[0]
        at = x[idx[0]] if d < 0 else x[idx[-1]]
        # decay margin
        step = 0.0
        acc = 0.0
        h = max(1e-4, abs(at - amin) * 1e-3 + 1e-3)
        while acc < DECAY:
            step += h
            y = at + d * step
            acc += math.sqrt(max(2 * (V(y, sig, tau) - vmin - etop), 0.0)) / hb * h
            if step > 50:
                break
        out.append(at + d * step)
    return out[0], out[1], vmin


def levels(sig, tau, hb, cmax, refine=1):
    """The levels E_n - Vmin of H with E_n <= E_0 + cmax (4th-order differences, banded eigensolver). Returns
    (rel levels, E_0 - Vmin, n points)."""
    w2 = max(3 * NF.extrema(sig, tau)[0][np.argmin(NF.extrema(sig, tau)[1])] ** 2 + sig, 0.0)
    est0 = 0.5 * hb * math.sqrt(w2) + E0_QUARTIC * hb ** (4 / 3)
    erel = cmax + 2.5 * est0 + 1e-12
    for _ in range(6):
        lo, hi, vmin = _domain(sig, tau, hb, erel)
        lam = 2 * math.pi * hb / math.sqrt(2 * erel)
        h = lam / (PTS_PER_WAVE * refine)
        n = int(math.ceil((hi - lo) / h)) + 1
        if n > NMAX:
            raise RuntimeError(f"grid too large ({n}) at sig {sig} tau {tau} hbar {hb} cmax {cmax}")
        a = np.linspace(lo, hi, n)
        h = a[1] - a[0]
        k = hb * hb / 2 / (12 * h * h)
        band = np.zeros((3, n))
        band[0] = 30 * k + (V(a, sig, tau) - vmin)
        band[1, :-1] = -16 * k
        band[2, :-2] = k
        ev = eig_banded(band, lower=True, eigvals_only=True, select="v", select_range=(-1.0, erel))
        if ev.size and ev[0] < erel - cmax:
            ev = ev[ev <= ev[0] + cmax]
            return ev, float(ev[0]), n
        erel *= 2.0
    raise RuntimeError("no ground level found")


def w_quant(c, lv, hb, ref):
    """(3 pi hbar / (2 sqrt 2)) sum_n (c - (E_n - ref))_+ for every c (lv relative to Vmin)."""
    c = np.atleast_1d(np.asarray(c, float))
    return KW * hb * np.maximum(c[:, None] - (lv[None, :] - ref), 0.0).sum(1)


# ------------------------------------------------------------------------------------------------ blur (null N2)

def _gauss_moment(x, ell, nu=1.5):
    """E_y[(x - y)_+^nu], y ~ N(0, ell^2). |x| <= 10 ell: ell^nu Gamma(nu+1) e^(-x^2/4ell^2) D_{-nu-1}(-x/ell) /
    sqrt(2 pi); x > 10 ell: the moment series sum_k binom(nu, 2k) (2k-1)!! x^(nu-2k) ell^2k (k <= 3); x < -10 ell: 0."""
    x = np.asarray(x, float)
    z = -x / ell
    out = np.zeros_like(x)
    mid = np.abs(z) <= 10.0
    d = pbdv(-nu - 1.0, z[mid])[0]
    out[mid] = ell ** nu * Gfun(nu + 1) * np.exp(-z[mid] ** 2 / 4) * d / math.sqrt(2 * math.pi)
    big = z < -10.0
    xb = x[big]
    co = [1.0, nu * (nu - 1) / 2, nu * (nu - 1) * (nu - 2) * (nu - 3) / 24 * 3,
          nu * (nu - 1) * (nu - 2) * (nu - 3) * (nu - 4) * (nu - 5) / 720 * 15]
    out[big] = sum(cf * xb ** (nu - 2 * k) * ell ** (2 * k) for k, cf in enumerate(co))
    return out


def w_blur(c, sig, tau, ell, na=4001):
    c = np.atleast_1d(np.asarray(c, float))
    r, Ve = NF.extrema(sig, tau)
    vmin = float(Ve.min())
    top = float(c.max()) + 12 * ell
    lo, hi, _ = _domain(sig, tau, 1.0, top)          # DECAY margin in units of 1 (generous)
    a = np.linspace(lo, hi, na)
    U = V(a, sig, tau) - vmin
    m = _gauss_moment(c[:, None] - U[None, :], ell)
    wt = np.full(na, a[1] - a[0])
    wt[0] *= 0.5
    wt[-1] *= 0.5
    return (m * wt[None, :]).sum(1)


# ------------------------------------------------------------------------------------------------ J

def J_from_w(wfun, kinks, gam, ngl=8, ngl0=48):
    """int_0^inf ds g0(s^2 w(gam s) / (gam s)^2); panels at the kinks s = kink / gam."""
    def A(s):
        cc = gam * np.asarray(s, float)
        return wfun(cc) / cc ** 2

    smax = 0.5
    while smax * smax * A([smax])[0] <= 70.0:
        smax *= 1.5
        if smax > 1e9:
            raise RuntimeError("smax")
    ks = sorted(k / gam for k in kinks if 0 < k / gam < smax)
    first = ks[0] if ks else smax
    pts = sorted(set([0.0, smax] + ks + [first * 4.0 ** (-j) for j in range(1, 8)]))
    tot = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        n = ngl0 if b <= first else ngl
        x, wt = np.polynomial.legendre.leggauss(n)
        s = 0.5 * (b - a) * (x + 1) + a
        tot += float(np.sum(0.5 * (b - a) * wt * NF.g0(s * s * A(s))))
    return tot


def J_quant(sig, tau, gam, hb, ngl=8, ngl0=48, refine=1):
    # cmax: the classical smax is ~ a few; take the s range of the classical J with a margin, enlarge if needed
    cmax = gam * 40.0
    for _ in range(8):
        lv, e0, _ = levels(sig, tau, hb, cmax, refine)
        wf = lambda cc: w_quant(cc, lv, hb, e0)
        # smax check
        smax = 0.5
        while smax * smax * wf(np.array([gam * smax]))[0] / (gam * smax) ** 2 <= 70.0:
            smax *= 1.5
        if gam * smax <= cmax:
            return J_from_w(wf, list(lv - e0), gam, ngl, ngl0), {"nlev": int(lv.size), "e0": e0, "smax": smax}
        cmax = 2 * gam * smax
    raise RuntimeError("cmax")


def J_blur(sig, tau, gam, ell):
    return J_from_w(lambda cc: w_blur(cc, sig, tau, ell), [], gam, ngl0=96)


# ------------------------------------------------------------------------------------------------ the plane

def row_job(args):
    sig, nt, gam, hb, which = args
    T, W, tend = NF.tau_nodes(sig, nt, gam)
    t0 = time.time()
    vals, info = [], []
    for t in T:
        if which == "q":
            j, inf = J_quant(sig, float(t), gam, hb)
            info.append(inf["nlev"])
        elif which == "b":
            j = J_blur(sig, float(t), gam, E0_QUARTIC * hb ** (4 / 3))
        else:
            j = NF.J(sig, float(t), gam)
        vals.append(j)
    vals = np.array(vals)
    return {"sig": sig, "which": which, "int": 2.0 * float(np.sum(W * vals)), "maxabs": float(np.max(np.abs(vals))),
            "Jend": float(vals[-1]), "nlev_max": max(info) if info else None, "seconds": time.time() - t0}


def plane(pool, ns, nt, gam, hb, which):
    brk = sorted(set([-b for b in NF.SIG_BRK] + NF.SIG_BRK))
    x, w = np.polynomial.legendre.leggauss(ns)
    S, Wt = [], []
    for a, b in zip(brk[:-1], brk[1:]):
        S += list(0.5 * (b - a) * (x + 1) + a)
        Wt += list(0.5 * (b - a) * w)
    rows = pool.map(row_job, [(s, nt, gam, hb, which) for s in S])
    core = float(sum(wt * r["int"] for wt, r in zip(Wt, rows)))
    tails = {}
    for side in (-1, 1):
        pts = [(abs(r["sig"]), r["int"]) for r in rows if side * r["sig"] >= NF.SIG_MAX / 2]
        ys = [p[1] for p in pts]
        sgn = np.sign(ys[-1])
        if all(np.sign(y) == sgn for y in ys):
            pf = np.polyfit(np.log([p[0] for p in pts]), np.log(np.abs(ys)), 1)
            p = -pf[0]
            B = sgn * math.exp(pf[1])
            tails[side] = {"p": float(p), "tail": float(B * NF.SIG_MAX ** (1 - p) / (p - 1)) if p > 1 else float("nan")}
        else:
            tails[side] = {"p": float("nan"), "tail": float("nan"), "note": "sign changes"}
    return {"core": core, "tails": tails, "total": core + sum(t["tail"] for t in tails.values()), "rows": rows,
            "S": S, "W": Wt}


# ------------------------------------------------------------------------------------------------ stages

def stage_checks(L, D):
    # levels: grid halving, harmonic spacing, pure quartic
    for sig, tau, hb in ((0.0, 0.0, 0.1), (0.0, 0.0, 0.01), (-4.0, 0.0, 0.05), (9.0, 0.0, 0.02), (-2.0, 5.0, 0.03)):
        lv1, e01, n1 = levels(sig, tau, hb, 1.0)
        lv2, e02, n2 = levels(sig, tau, hb, 1.0, refine=2)
        m = min(lv1.size, lv2.size)
        d = float(np.max(np.abs(lv1[:m] - lv2[:m]))) if m else float("nan")
        L.append(f"  levels sig {sig:g} tau {tau:g} hbar {hb:g}: {lv1.size} levels up to E_0 + 1, grid {n1} -> {n2}: "
                 f"max |dE| {d:.1e}, E_0 - Vmin {e01:.6e}")
        D.setdefault("levels", []).append({"sig": sig, "tau": tau, "hb": hb, "n": int(lv1.size), "dE": d, "e0": e01})
    lv, e0, _ = levels(0.0, 0.0, 0.01, 0.01)
    L.append(f"  pure quartic hbar 0.01: E_0 / hbar^(4/3) {e0 / 0.01 ** (4 / 3):.8f} (known {E0_QUARTIC:.8f})")
    D["quartic_e0"] = e0 / 0.01 ** (4 / 3)
    lv, e0, _ = levels(9.0, 0.0, 0.02, 0.5)
    sp = np.diff(lv[:6]) / (0.02 * 3.0)
    L.append(f"  harmonic sig 9 hbar 0.02: (E_n+1 - E_n) / (hbar sqrt sig) = " + ", ".join(f"{x:.5f}" for x in sp)
             + " (anharmonic corrections expected)")
    # Weyl: reference Vmin
    for sig, tau in ((0.0, 0.0), (-2.0, 0.0), (-2.0, 0.3), (2.0, 0.5)):
        for hb in (0.1, 0.03, 0.01):
            lv, e0, _ = levels(sig, tau, hb, 3.0)
            cs = np.array([0.3, 1.0, 3.0])
            wq = w_quant(cs, lv, hb, 0.0)
            wc = NF.w_of_c(sig, tau, cs)
            L.append(f"  Weyl sig {sig:g} tau {tau:g} hbar {hb:g}: w_h(ref Vmin)/w - 1 at c 0.3, 1, 3: "
                     + ", ".join(f"{x:+.1e}" for x in wq / wc - 1))
            D.setdefault("weyl", []).append({"sig": sig, "tau": tau, "hb": hb, "rel": (wq / wc - 1).tolist()})
    # blur -> classical as ell -> 0
    for ell in (1e-2, 1e-3):
        cs = np.array([0.3, 1.0])
        L.append(f"  blur ell {ell:g} sig -2 tau 0.3: w_b/w - 1 = "
                 + ", ".join(f"{x:+.1e}" for x in w_blur(cs, -2.0, 0.3, ell) / NF.w_of_c(-2.0, 0.3, cs) - 1))
    # J: nodes doubled, tau symmetry, classical limit
    for sig, tau, gam, hb in ((0.0, 0.0, 0.1, 0.01), (-3.0, 0.2, 0.05, 0.03), (4.0, 1.0, 0.02, 0.01),
                              (0.0, 0.0, 0.003, 0.03)):
        j1, inf = J_quant(sig, tau, gam, hb)
        j2, _ = J_quant(sig, tau, gam, hb, ngl=16, ngl0=96)
        j3, _ = J_quant(sig, tau, gam, hb, refine=2)
        jm, _ = J_quant(sig, -tau, gam, hb)
        jc = NF.J(sig, tau, gam)
        L.append(f"  J_h sig {sig:g} tau {tau:g} gamma {gam:g} hbar {hb:g}: {j1:+.8e} ({inf['nlev']} levels); "
                 f"nodes x2 {abs(j2 / j1 - 1):.1e}, grid x2 {abs(j3 / j1 - 1):.1e}, tau -> -tau {abs(jm / j1 - 1):.1e}; "
                 f"classical {jc:+.8e}")
        D.setdefault("J", []).append({"sig": sig, "tau": tau, "gam": gam, "hb": hb, "J": j1, "J_nodes2": j2,
                                      "J_grid2": j3, "J_mirror": jm, "J_cl": jc, "nlev": inf["nlev"]})


def stage_scan(L, D):
    """J of the three needles away from the cusp (the question of the sig-tail before any plane run)."""
    for hb in (0.03, 0.01):
        for sig in (1.0, 2.0, 4.0, 8.0, 16.0):
            for tf in (0.0, 0.5, 2.0):
                tau = tf * sig ** 1.5
                jq = J_quant(sig, tau, 0.1, hb)[0]
                jc = NF.J(sig, tau, 0.1)
                L.append(f"  sig scan hbar {hb:g} gamma 0.1 sig {sig:g} tau {tau:.3f}: J_h {jq:+.4e}  J_0 {jc:+.4e}")
                D.setdefault("sig_scan", []).append({"hb": hb, "sig": sig, "tau": tau, "Jq": jq, "Jc": jc})
                print(L[-1], flush=True)
    hb = 0.03
    ell = E0_QUARTIC * hb ** (4 / 3)
    for sig in (0.0, 4.0, 16.0):
        for gam in (0.4, 0.2, 0.1, 0.05, 0.025):
            jq = J_quant(sig, 0.0, gam, hb)[0]
            jb = J_blur(sig, 0.0, gam, ell)
            jc = NF.J(sig, 0.0, gam)
            L.append(f"  gamma scan hbar {hb:g} (ell {ell:.3e}) sig {sig:g} tau 0 gamma {gam:g}: J_h {jq:+.4e}  "
                     f"J_blur {jb:+.4e}  J_0 {jc:+.4e}")
            D.setdefault("gamma_scan", []).append({"hb": hb, "ell": ell, "sig": sig, "gam": gam, "Jq": jq, "Jb": jb,
                                                   "Jc": jc})
            print(L[-1], flush=True)


SIG_DOM = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0]
T_DOM = [0.0, 0.1, 0.3, 1.0, 4.0, 10.0, 30.0]        # t = tau / max(|sig|, 1)^1.5; the reported cumulative columns


def dom_row(args):
    """Row integrals 2 int_0^{t_k s3} J dtau at one canonical sig_hat, cumulative at the T_DOM columns, for one needle.
    The plane is laid out in the canonical variables of the cusp, sig = gamma^(4/7) sig_hat, tau = gamma^(6/7) tau_hat
    (the scaling of the classical term; F6.8j patch_nodes), with the tau segments of f68i_d2b_nf.tau_nodes at gamma 1
    (the tie window with 2 nt nodes for sig_hat < 0, the fold line t = 2/3^1.5), extended from t = 10 to 30. The
    returned integrals include the tau Jacobian gamma^(6/7); the sig Jacobian gamma^(4/7) is applied by the caller."""
    sh, gam, hb, which, nt = args
    a_s, a_t = gam ** (4 / 7), gam ** (6 / 7)
    s3 = max(abs(sh), 1.0) ** 1.5
    if sh < 0:
        tw = min(2.5 * abs(sh) ** -0.25, 0.1 * s3)
        tb = [0.0, tw] + [t * s3 for t in NF.T_BRK_NEG if t * s3 > tw] + [30.0 * s3]
        nts = [2 * nt] + [nt] * (len(tb) - 2)
    else:
        tb = [t * s3 for t in NF.T_BRK_POS] + [30.0 * s3]
        nts = [nt] * (len(tb) - 1)
    marks = [t * s3 for t in T_DOM[1:]]
    segs = []
    for (a, b), n in zip(zip(tb[:-1], tb[1:]), nts):
        cuts = [m for m in marks if a < m < b]
        pts = [a] + cuts + [b]
        segs += [(u, v, n, any(abs(v - m) <= 1e-12 * s3 for m in marks)) for u, v in zip(pts[:-1], pts[1:])]
    ell = E0_QUARTIC * hb ** (4 / 3)
    sig = a_s * sh
    cum, tot, t0 = [], 0.0, time.time()
    for a, b, n, mark in segs:
        x, w = np.polynomial.legendre.leggauss(n)
        part = 0.0
        for th, wt in zip(0.5 * (b - a) * (x + 1) + a, 0.5 * (b - a) * w):
            tau = a_t * float(th)
            if which == "q":
                j = J_quant(sig, tau, gam, hb)[0]
            elif which == "b":
                j = J_blur(sig, tau, gam, ell)
            else:
                j = NF.J(sig, tau, gam)
            part += wt * j
        tot += 2.0 * a_t * part
        if mark:
            cum.append(tot)
    return {"sig_hat": sh, "sig": sig, "which": which, "gam": gam, "cum": cum, "seconds": time.time() - t0}


def stage_domain(L, D, pool, gams, hb, ns, nt):
    """The plane integral over growing domains |sig| <= Sig, tau <= t max(|sig|,1)^1.5 (no tail fits): does it
    settle (classical) or grow (quantum, blur)?"""
    brk = [0.0] + SIG_DOM
    x, w = np.polynomial.legendre.leggauss(ns)
    nodes = []
    for lo, hi in zip(brk[:-1], brk[1:]):
        for xi, wi in zip(0.5 * (hi - lo) * (x + 1) + lo, 0.5 * (hi - lo) * w):
            nodes += [(float(xi), float(wi), hi), (float(-xi), float(wi), hi)]
    L.append(f"  domain (canonical sig_hat = sig / gamma^(4/7), tau_hat = tau / gamma^(6/7)): sig_hat nodes "
             f"Gauss-Legendre {ns} per segment of {brk} (both signs); tau columns t = "
             f"{T_DOM} (t = tau / max(|sig|,1)^1.5) inside the tau segments of f68i_d2b_nf.tau_nodes extended to t = 30, "
             f"{nt} nodes each (the tie window 2 x {nt}); hbar {hb:g}")
    for gam in gams:
        for which in ("c", "b", "q"):
            t0 = time.time()
            rows = pool.map(dom_row, [(s, gam, hb, which, nt) for s, _, _ in nodes])
            tab = np.zeros((len(SIG_DOM), len(T_DOM) - 1))
            for (s, wi, hi), r in zip(nodes, rows):
                k = SIG_DOM.index(hi)
                tab[k:, :] += gam ** (4 / 7) * wi * np.array(r["cum"])
            D.setdefault("domain", []).append({"gam": gam, "hb": hb, "which": which, "Sig_hat": SIG_DOM,
                                               "t": T_DOM[1:], "partial": tab.tolist(), "rows": rows})
            name = {"c": "classical", "b": "blur", "q": "quantum R2"}[which]
            L.append(f"  [{name}] gamma {gam:g}: partial plane integrals (rows: |sig_hat| <= Sig_hat, i.e. |sig| <= "
                     f"{gam ** (4 / 7):.4f} Sig_hat; columns: t <= " + ", ".join(f"{t:g}" for t in T_DOM[1:])
                     + f"); classical cusp term C gamma^(11/7) = {C_CUSP * gam ** (11 / 7):+.4e}  ({time.time() - t0:.0f} s)")
            for k, S in enumerate(SIG_DOM):
                L.append(f"    Sig_hat {S:>4g}: " + "  ".join(f"{v:+.4e}" for v in tab[k]))
            print("\n".join(L[-len(SIG_DOM) - 1:]), flush=True)


def stage_plane(L, D, pool, ns, nt, gams, hbs, which):
    for hb in hbs:
        for gam in gams:
            for wh in which:
                t0 = time.time()
                P = plane(pool, ns, nt, gam, hb, wh)
                tl = P["tails"]
                pred = C_CUSP * gam ** (11 / 7)
                L.append(f"  [{wh}] hbar {hb:g} gamma {gam:g}: core {P['core']:+.6e}, tails p {tl[-1]['p']:.2f} "
                         f"{tl[-1]['tail']:+.2e} / p {tl[1]['p']:.2f} {tl[1]['tail']:+.2e}; total {P['total']:+.6e}; "
                         f"total / C gamma^(11/7) {P['total'] / pred:.5f}  ({time.time() - t0:.0f} s)")
                D.setdefault("plane", []).append({"which": wh, "hb": hb, "gam": gam, "core": P["core"],
                                                  "tails": tl, "total": P["total"], "pred": pred,
                                                  "rows": P["rows"]})
                print(L[-1], flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["checks", "scan", "domain", "plane"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--ns", type=int, default=3)
    ap.add_argument("--nt", type=int, default=6)
    ap.add_argument("--gammas", default="0.1")
    ap.add_argument("--hbars", default="0.03")
    ap.add_argument("--which", default="q,c")
    a = ap.parse_args()
    t0 = time.time()
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    L = [f"Q.4-dev D1 ({a.stage}); development, decides nothing; {stamp}"]
    D = {"stage": a.stage, "args": vars(a)}
    if a.stage == "checks":
        stage_checks(L, D)
    elif a.stage == "scan":
        stage_scan(L, D)
    elif a.stage == "domain":
        with Pool(a.workers) as pool:
            stage_domain(L, D, pool, [float(x) for x in a.gammas.split(",")], float(a.hbars), a.ns, a.nt)
    else:
        with Pool(a.workers) as pool:
            stage_plane(L, D, pool, a.ns, a.nt, [float(x) for x in a.gammas.split(",")],
                        [float(x) for x in a.hbars.split(",")], a.which.split(","))
    L.append(f"({time.time() - t0:.0f} s)")
    os.makedirs("diag/out", exist_ok=True)
    base = f"diag/out/q4_dev_{a.stage}_{stamp}"
    with open(base + ".json", "w") as f:
        json.dump(D, f, indent=1, default=float)
    with open(base + ".txt", "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L))
    print("saved:", base)


if __name__ == "__main__":
    main()
