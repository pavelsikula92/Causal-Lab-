"""
F6.8j -- the cusp term of the optical age term, pi^2 < eps < 4 pi^2
====================================================================

Why this test exists (card docs/F6_8j_card_draft.md; decisions of 26 Nov 13:47, 52 and 54)
------------------------------------------------------------------------------------------
Beyond the first caustic (eps = b (kT)^2 > pi^2) the first-arrival ray of a needle jumps along a cut locus that ends in a
cusp. The normal form of the cusp (docs/derivations/f68i_dev.md sections 6.2, 6.5, 7.1) predicts a non-analytic age term

    Q(gamma, eps) = C Psi(eps) gamma^(11/7) / (2 pi)   per cusp in p >= 0,   gamma = k^2 / (2 l2),
    C = -8.8324e-3 (universal),   Psi = 1 / (sig' tau' N'_0^(9/7))   (the cusp constants at eps),

which dominates the smooth Phi(eps) gamma^3 for small gamma. The development check (f68i_dev sections 7.2-7.4, eps 12
and 20) found exponent 1.5707 / 1.5714 and the coefficient within 0.06 % / 0.04 % at gamma = 6.25e-5. F6.8j asks whether
the law holds, with the constants fixed before the run, at eps not used in development: 11, 16, 30 (one part each).
Part B of the card (the smooth Phi) is F6.8i's and is not judged here.

Construction (copied from diag/f68i_d2d.py revision 4, md5 32ccc4d4, decision 54; numerics unchanged)
-----------------------------------------------------------------------------------------------------
Per phase (eps, p, theta): J(gamma) = int_0^inf ds g0(s^2 A(c = gamma s)), A(c) the exact needle volume (the envelopes
of the ray families from x and from y, f68f_1b_exact), per-decade psi windows (NPSI 16001, MAX_WIDEN 12, guide rays
+-3 W if the plain window is refused), the s nodes with a panel edge at every s = gap / gamma (N_GL 60). The patch: the
30 rows of the f68i_d2b_nf layout (ns 3, nt 6, tau >= 0 doubled), mapped with the card's constants to p = p_c + sig /
sig', theta = -p/2 + tau / tau'; Q = (1/2 pi) int dp int dtheta J with the sig tails beyond |sig_hat| = 16 from a power
fit. The normal form on the same nodes, Q_nf, uses the same constants. The shared frozen modules f68f_1b, f68f_1b_exact,
f68f_1c, f68f_common and f68i_d2b_nf are imported from diag (as F6.8f imports f68f_1c).

Metrics and criterion (card; frozen with it)
--------------------------------------------
Per eps and gamma in {0.004, 0.001, 0.00025, 6.25e-5}: Q, R = Q / Q_nf, Q / prediction; x = the local exponent between
gamma 0.00025 and 6.25e-5. At gamma = 6.25e-5: holds if |R - 1| <= 0.005 and |x - 11/7| <= 0.005; fails if |R - 1| >
0.02 or |x - 11/7| > 0.02; unclear otherwise. Part status: PASSED = holds, FAILED = fails, UNDECIDED (inconclusive) =
unclear; INSTRUMENT_FAILED if an instrument fails. The card's verdict: FAILED if any part FAILED, PASSED if all three
PASSED, UNDECIDED otherwise (no instrument failure).
Instruments:
  I1 the needle: with one window it equals f68f_1b_exact.phase_A (<= 1e-10 relative; N_V 4001, N_PSI 4001) and the
     per-decade needle agrees to <= 1e-7 with phase_A on the refined grid N_V 8001, N_PSI 16001 (revision of 1 Dec;
     the 4001 grid's own error is reported), at the two development phases (eps 8 p 2 theta 0.7; eps 12 p 2.4 theta 5.08) and at one phase of the
     part's eps (p = p_c / 2, theta = -p/2 + 1);
  I2 control without a cusp: eps 9, p = theta = 0 (one ray), local exponent of J between gamma 0.008 and 0.004 in
     [2.7, 3.3] (gamma^3, not 11/7);
  I3 symmetry J(theta_c + t) = J(theta_c - t) at three phases, <= 1e-6 relative;
  I4 the cusp count at p / p_c in {0.25, 0.5, 0.9, 0.98, 1.02, 1.1, 1.5, 2.5}: on the line theta = -p/2 the two
     lowest rays tie (gap <= 1e-8, B.N_V 6400) for p < p_c and do not for p > p_c; a theta scan (720 phases) finds no
     tie (a jump whose refined gap is <= 1e-8) off the line (|theta + p/2| > 1e-6); mirror S_min(-p, -theta) against
     S_min(p, theta) at p = p_c / 2 within 1e-10;
  I5 the node layout: Q_nf / prediction equal at the four gamma within 1e-3;
  every patch row computes (a failing row is an instrument failure of its part).
Level: mechanism (the age term of the expected BD action in the declared model: a static plane-wave optical index).
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import time
from pathlib import Path

import numpy as np

from core import provenance
from core.stats.parallel import parallel_map
from core.testing import Result
from diag import f68f_1b as B
from diag import f68f_1b_exact as EX
from diag import f68f_1c as SER
from diag import f68i_d2b_nf as NF
from diag.f68i_d2b_nf import g0

TEST = {
    "id": "F6.8j",
    "phase": "F6",
    "title": "The cusp term of the optical age term: C Psi(eps) gamma^(11/7) / (2 pi) on pi^2 < eps < 4 pi^2",
    "theory_part": "the optical age term of old fields (B6-full) beyond the first caustic; the form used by F8.1 and Q.4",
    "question": "On pi^2 < eps < 4 pi^2, is the leading small-gamma part of the optical age term around the cusp of "
                "the first arrival, computed from the exact needle, C Psi(eps) gamma^(11/7) / (2 pi) with exponent "
                "11/7 and C, Psi fixed before the run?",
    "method": "exact needle (f68f_1b_exact envelopes, per-decade windows) on the 30-row patch around the cusp, "
              "gamma = 0.004, 0.001, 0.00025, 6.25e-5; constants p_c*, N'_0 (f68i_d2d_pc), sig', tau' (f68i_d2c); "
              "judged eps 11, 16, 30 (not used in development)",
    "prediction": "R = Q / Q_nf -> 1 and the exponent -> 11/7 (development at eps 12 / 20: R 0.99945 / 1.00044, "
                  "x 1.5707 / 1.5714 at gamma 6.25e-5)",
    "criterion": "per eps at gamma 6.25e-5: PASSED if |R - 1| <= 0.005 and |x - 11/7| <= 0.005; FAILED if |R - 1| > "
                 "0.02 or |x - 11/7| > 0.02; else UNDECIDED (inconclusive); INSTRUMENT_FAILED if I1-I5 fails or a row "
                 "fails. Card verdict: FAILED if any part FAILED, PASSED if all three PASSED",
    "null_model": "the smooth age term gamma^3 (exponent 3; I2 shows the same code gives it where there is no cusp)",
    "level": "mechanism",
    "meters": ["K.18"],
    "depends_on": ["F6.8f"],
    "params": {
        "gammas": [0.004, 0.001, 0.00025, 6.25e-5],
        "ns": 3, "nt": 6,
        "r_ok": 0.005, "x_ok": 0.005, "r_bad": 0.02, "x_bad": 0.02,
        "i1_one": 1e-10, "i1_dec": 1e-7, "i2_lo": 2.7, "i2_hi": 3.3, "i3_tol": 1e-6,
        "i4_gap": 1e-8, "i4_theta": 1e-6, "i4_mirror": 1e-10, "i4_nth": 720, "i5_tol": 1e-3,
        "cache": True,
    },
    "parts": {"eps11": {"eps": 11.0}, "eps16": {"eps": 16.0}, "eps30": {"eps": 30.0}},
    "quick": {"gammas": [0.004, 0.001], "ns": 1, "nt": 2, "cache": False},
    "estimate": "per part about one development run: 5.4-5.9 h on the author's PC with 6 workers (eps 12 and 20, "
                "measured); an interrupted part continues from its cache",
}

C_CUSP = -8.8324e-3          # f68i_d2b_nf_20261125T101212Z (f68i_dev section 6.2)

# The card's cusp constants (fixed before the run; f68i_dev section 7.4 method):
#   p_c*, N'_0: diag/f68i_d2d_pc.py (N'(q) regular to q = 6.9e-4, limit q -> 0), records diag/out/
#     f68i_d2d_pc_20261130T142358Z (eps 11), _20261130T142637Z (eps 16), _20261130T142359Z (eps 30);
#   sig', tau': diag/f68i_d2c.py revision 2.2 (records 20261126T085437Z for eps 11, 20261126T111759Z for eps 16, 30).
# Psi = 1 / (sig' tau' N'_0^(9/7)) is computed from them.
CUSPS = {
    11.0: (1.841531345, 0.7266404621540139, 6.943237773598362, 1.173173),
    16.0: (3.725267499, 1.4992779661040594, 6.394223644694191, 1.259985),
    30.0: (5.202346198, 2.2020612018819463, 5.295576450940428, 1.472556),
}


def cusp(eps):
    pc, sp, tp, n0 = CUSPS[eps]
    return pc, sp, tp, n0, 1.0 / (sp * tp * n0 ** (9 / 7))


# =============================================================================
# the exact needle (copied from diag/f68i_d2d.py revision 4, unchanged)
# =============================================================================

S_CAP = 16.0                 # s range of the J integral; s^2 A must exceed V_END there
V_END = 45.0                 # g0(45) ~ 1e-15
N_GL = 60                    # Gauss-Legendre nodes per s panel (d2d revision 4)
GUIDE = 3.0                  # guide rays psi +- GUIDE W for a refused window (f68i_d2c revision 2.2)
NV_RAYS = 6400               # B.N_V for the ray search (the three rays near a cusp)
NPSI = 16001                 # points of the psi window per decade of c
MAX_WIDEN = 12               # doublings of the window (d2d revision 3)
NV_FAM = 8001                # rays per family


def s_panels(s_end, breaks=()):
    """Gauss-Legendre nodes on [0, s_end]: graded geometrically towards 0, then panels of 1; a panel edge (graded on
    both sides) at every s where c = gamma s reaches the action gap of a later ray."""
    pts = [0.0] + [4.0 ** (-j) for j in range(6, 0, -1)] + list(np.arange(1.0, math.ceil(s_end) + 1e-9, 1.0))
    end = pts[-1]
    for b in breaks:
        if 0.0 < b < end:
            pts += [b] + [b + sg * 0.5 * 4.0 ** (-j) for j in range(0, 6) for sg in (-1.0, 1.0)]
    pts = sorted(x for x in pts if 0.0 <= x <= end)
    pts = [x for i, x in enumerate(pts) if i == 0 or x - pts[i - 1] > 1e-12]
    x, w = np.polynomial.legendre.leggauss(N_GL)
    S, W = [], []
    for a, b in zip(pts[:-1], pts[1:]):
        S.append(0.5 * (b - a) * (x + 1) + a)
        W.append(0.5 * (b - a) * w)
    return np.concatenate(S), np.concatenate(W)


def rays_row(eps, p, ths, cmax):
    """For every theta of a row (fixed p): S_min, the rays within cmax of it at the nodes s_m, the ray count, the gaps."""
    B.N_V = NV_RAYS
    ths = np.atleast_1d(np.asarray(ths, float))
    roots = B.branches(eps, p, ths, 1000)
    v = np.concatenate(roots)
    tt = np.concatenate([np.full(r.size, t) for r, t in zip(roots, ths)])
    vv = B.newton(v, eps, p, tt, 4000)
    _, _, S = B.end_state(vv, eps, p, tt, 4000)
    xs, _ = np.polynomial.legendre.leggauss(EX.N_S)
    sn = 0.5 * (xs + 1.0)
    sg = np.linspace(0, 1, EX.N_RK + 1)
    out = []
    k = 0
    for r, t in zip(roots, ths):
        Sv, vr = S[k:k + r.size], vv[k:k + r.size]
        k += r.size
        Smin = float(Sv.min())
        near = vr[Sv - Smin < cmax]
        gaps = sorted(float(x) for x in Sv[Sv - Smin < cmax] - Smin)
        paths = B.integrate(near, eps, p, np.full(near.size, t), EX.N_RK)[:, 0, :]
        out.append((Smin, [np.interp(sn, sg, paths[:, j]) for j in range(paths.shape[1])], int(r.size), gaps))
    return out


class Needle:
    """The exact needle at one phase: rays and the two ray families once (for c up to cmax); A(c) per decade of c."""

    def __init__(self, eps, p, th, cmax, guide=0.0, pre=None, nv=NV_FAM):
        EX.N_V = nv
        self.eps, self.p, self.th, self.cmax, self.guide = eps, p, th, cmax, guide
        self.Smin, self.rays, self.nray, self.gaps = pre if pre is not None else rays_row(eps, p, [th], cmax)[0]
        xs, wsg = np.polynomial.legendre.leggauss(EX.N_S)
        self.sn = 0.5 * (xs + 1.0)
        self.ws = 0.5 * wsg
        sn = self.sn
        Wtop = (3.0 * math.sqrt(2 * cmax) + 0.1) * np.sqrt(sn * (1 - sn))
        allr = self.rays + ([r + k * guide * Wtop for r in self.rays for k in (-1.0, 1.0)] if guide > 0 else [])
        vmax = eps + 2.0 * math.sqrt(eps) + 2.0 + max((max(abs(r[m]) for r in allr) + 4.0 * Wtop[m])
                                                       / min(sn[m], 1 - sn[m]) for m in range(EX.N_S))
        self.fx = EX.family(eps, p, th, vmax, sn)
        self.fy = EX.family(eps, p, th, vmax, sn, backward=True)
        self.worst = 0.0
        self.widen = 0
        self.shift = 0.0

    def A(self, cs, decades=True, npsi=None, renorm=True, wfloor=0.0):
        """A(c) for every c in cs (c <= cmax). decades=False, npsi=EX.N_PSI, renorm=False, wfloor=0.1 is the window and
        the trapezoid of EX.phase_A (one window for all c)."""
        npsi = npsi or NPSI
        cs = np.asarray(cs, float)
        cref = self.cmax
        if decades:
            k = np.floor(np.log10(cref / cs) + 1e-12).astype(int)
        else:
            k = np.zeros(cs.size, int)
        sn, ws, fx, fy = self.sn, self.ws, self.fx, self.fy
        A = np.empty(cs.size)
        for kk in np.unique(k):
            idx = np.nonzero(k == kk)[0]
            cg = cref * 10.0 ** (-kk) if decades else float(cs.max())
            Wg = (3.0 * math.sqrt(2 * cg) + wfloor) * np.sqrt(sn * (1 - sn))
            tot = np.zeros(idx.size)
            cc = cs[idx]
            for m in range(EX.N_S):
                s = sn[m]
                lo = min(r[m] for r in self.rays) - self.guide * Wg[m]
                hi = max(r[m] for r in self.rays) + self.guide * Wg[m]
                W = Wg[m]
                for t in range(MAX_WIDEN + 1):
                    x = np.linspace(lo - W, hi + W, npsi)
                    G1 = EX.envelope(fx["psi"][m], fx["S"][m], fx["P"][m], fx["E"][m], fx["dP"][m], x)
                    G2 = EX.envelope(fy["psi"][m], fy["S"][m], fy["P"][m], fy["E"][m], fy["dP"][m], x)
                    Phi = G1 + G2 - self.Smin
                    if not (np.isfinite(Phi[0]) and np.isfinite(Phi[-1])):
                        raise RuntimeError("window outside the families (coverage)")
                    if Phi[0] > cg and Phi[-1] > cg:
                        break
                    W *= 2.0
                    self.widen += 1
                else:
                    raise RuntimeError(f"window: Phi <= c at the edge after widening {MAX_WIDEN} times")
                self.worst = min(self.worst, float(np.nanmin(Phi)))
                if renorm:
                    i = int(np.nanargmin(Phi))
                    if 0 < i < Phi.size - 1:
                        y0, y1, y2 = Phi[i - 1], Phi[i], Phi[i + 1]
                        den = y0 - 2 * y1 + y2
                        pmin = y1 - 0.125 * (y2 - y0) ** 2 / den if den > 0 else y1
                    else:
                        pmin = Phi[i]
                    Phi = Phi - pmin
                    self.shift = max(self.shift, abs(float(pmin)))
                dx = x[1] - x[0]
                g = np.maximum(cc[:, None] - Phi[None, :], 0.0) ** 1.5
                g[~np.isfinite(g)] = 0.0
                tot += ws[m] * math.sqrt(s * (1 - s)) * dx * (g.sum(1) - 0.5 * (g[:, 0] + g[:, -1]))
            A[idx] = 32 * math.sqrt(2) / (math.pi * 4.0 * cc ** 2) * tot
        return A


def J_phase(eps, p, th, gammas, guide=0.0, pre=None):
    """J(gamma) for every gamma; s_end per gamma where s^2 A(gamma s) = V_END (two probes), capped at S_CAP."""
    gmax = max(gammas)
    N = Needle(eps, p, th, gmax * S_CAP, guide, pre)
    ends = []
    for g in gammas:
        se = 6.0
        for _ in range(2):
            a = N.A([g * se])[0]
            se = min(S_CAP, 1.1 * math.sqrt(V_END / a))
        ends.append(se)
    nodes = [s_panels(se, [gp / g for gp in N.gaps if gp > 0.0]) for g, se in zip(gammas, ends)]
    cs = np.concatenate([g * sw[0] for g, sw in zip(gammas, nodes)])
    A = N.A(cs)
    J, k = [], 0
    for g, (s, w) in zip(gammas, nodes):
        a = A[k:k + s.size]
        k += s.size
        J.append(float(np.sum(w * g0(s * s * a))))
    return {"J": J, "nray": N.nray, "widen": N.widen}


# =============================================================================
# the patch
# =============================================================================

def patch_nodes(eps, gam, ns, nt):
    """The nodes of f68i_d2b_nf.plane (canonical sig, tau at gamma = 1; tau >= 0), scaled to gamma_nf = gamma / sqrt(N')
    and mapped to the physical plane: p = p_c + sig / sig', theta = -p/2 + tau / tau'."""
    pc, sp, tp, n0, _ = cusp(eps)
    gn = gam / math.sqrt(n0)
    a, b = gn ** (4 / 7), gn ** (6 / 7)
    brk = sorted(set([-x for x in NF.SIG_BRK] + NF.SIG_BRK))
    x, w = np.polynomial.legendre.leggauss(ns)
    rows = []
    for lo, hi in zip(brk[:-1], brk[1:]):
        for xi, wi in zip(0.5 * (hi - lo) * (x + 1) + lo, 0.5 * (hi - lo) * w):
            T, W, _ = NF.tau_nodes(float(xi), nt, 1.0)
            rows.append({"sig_hat": float(xi), "w_sig": float(wi), "w_tau": W.tolist(),
                         "p": pc + xi * a / sp, "sig": xi * a, "tau": (T * b).tolist(), "jac": a * b / (sp * tp)})
    return rows


def row_task(eps, gam, i, ns, nt):
    """J at the nodes of one row (fixed p): exact needle (guide rays if the plain window is refused) and the normal form
    at the same (sig, tau)."""
    pc, sp, tp, n0, _ = cusp(eps)
    row = patch_nodes(eps, gam, ns, nt)[i]
    p = row["p"]
    ths = [(-p / 2 + t / tp) % (2 * math.pi) for t in row["tau"]]
    t0 = time.time()
    pre = rays_row(eps, p, ths, gam * S_CAP)
    Jx, guides, nray = [], [], []
    for th, pr in zip(ths, pre):
        try:
            r = J_phase(eps, p, th, [gam], pre=pr)
            guides.append(0)
        except RuntimeError:
            r = J_phase(eps, p, th, [gam], guide=GUIDE, pre=pr)
            guides.append(1)
        Jx.append(r["J"][0])
        nray.append(r["nray"])
    gn = gam / math.sqrt(n0)
    Jn = [n0 ** -0.5 * NF.J(row["sig"], t, gn) for t in row["tau"]]
    return {"J": Jx, "J_nf": Jn, "guide": guides, "nray": nray, "seconds": time.time() - t0}


def symmetry_task(eps, gam, i, k, ns, nt):
    """J at theta_c + t and theta_c - t (the patch uses tau >= 0 only)."""
    _, _, tp, _, _ = cusp(eps)
    row = patch_nodes(eps, gam, ns, nt)[i]
    p = row["p"]
    t = row["tau"][min(k, len(row["tau"]) - 1)] / tp
    out = [J_phase(eps, p, th, [gam])["J"][0] for th in ((-p / 2 + t) % (2 * math.pi), (-p / 2 - t) % (2 * math.pi))]
    return {"gam": gam, "p": p, "dtheta": t, "J_plus": out[0], "J_minus": out[1],
            "rel": abs(out[0] - out[1]) / max(abs(out[0]), abs(out[1]), 1e-300)}


def patch_sum(rows, key, sig_max=16.0):
    """(1/2pi) int dp int dtheta J over the nodes (tau >= 0 doubled), plus the sig tails beyond |sig_hat| = sig_max from a
    power fit of the row integrals on |sig_hat| >= sig_max / 2 (as f68i_d2b_nf.plane)."""
    core = 0.0
    ints = []
    for r in rows:
        ri = 2.0 * float(np.dot(r["w_tau"], r[key]))
        ints.append((r["sig_hat"], ri))
        core += r["w_sig"] * ri * r["jac"]
    jac = rows[0]["jac"]
    tails = {}
    for side in (-1, 1):
        pts = [(abs(sh), v) for sh, v in ints if side * sh >= sig_max / 2]
        ys = np.array([v for _, v in pts])
        if len(pts) >= 2 and (np.all(ys > 0) or np.all(ys < 0)):
            fit = np.polyfit(np.log([q for q, _ in pts]), np.log(np.abs(ys)), 1)
            pw = -fit[0]
            Bc = np.sign(ys[0]) * math.exp(fit[1])
            tails[side] = float(Bc * sig_max ** (1 - pw) / (pw - 1) * jac)
        else:
            tails[side] = 0.0
    total = core + sum(tails.values())
    return {"core": core / (2 * math.pi), "tail_minus": tails[-1] / (2 * math.pi), "tail_plus": tails[1] / (2 * math.pi),
            "total": total / (2 * math.pi)}


# =============================================================================
# instruments
# =============================================================================

def check_task(eps, p, th):
    """I1: the needle of this file against f68f_1b_exact.phase_A (one window, the q of EX.QS). (a) Identity: the needle
    with one window and the reference's grid (N_V 4001, N_PSI 4001) equals phase_A. (b) Accuracy: the per-decade needle
    against phase_A on the refined grid I1_REF (N_V, N_PSI). Revision 1 Dec (author, 1 Dec): (b) compared with the
    4001 grid, whose own trapezoid error at small q exceeds the tolerance at eps 16 (1.0e-7) and 30 (7e-6); the
    per-decade needle is stable under NPSI x2, x4 (~1e-10) and the refined reference moves towards it."""
    qs = list(EX.QS)
    cmax = max(qs) ** 2 / 2
    pre = rays_row(eps, p, [th], cmax)[0]
    cs = np.array([q * q / 2 for q in qs])
    nv0, npsi0 = EX.N_V, EX.N_PSI
    try:
        EX.N_V, EX.N_PSI = 4001, 4001
        ref, _ = EX.phase_A(eps, p, th, pre[0], pre[1], qs=qs)
        one = Needle(eps, p, th, cmax, pre=pre, nv=4001).A(cs, decades=False, npsi=EX.N_PSI, renorm=False, wfloor=0.1)
        EX.N_V, EX.N_PSI = I1_REF
        ref2, _ = EX.phase_A(eps, p, th, pre[0], pre[1], qs=qs)
    finally:
        EX.N_V, EX.N_PSI = nv0, npsi0
    dec = Needle(eps, p, th, cmax, pre=pre).A(cs)
    r = np.array([ref[q] for q in qs])
    r2 = np.array([ref2[q] for q in qs])
    return {"eps": eps, "p": p, "th": th, "dev_one": float(np.max(np.abs(one / r - 1))),
            "dev_dec": float(np.max(np.abs(dec / r2 - 1))), "dev_dec_4001": float(np.max(np.abs(dec / r - 1)))}


I1_REF = (8001, 16001)       # (EX.N_V, EX.N_PSI) of the reference for I1 (b)


def control_task(eps, p, th, gammas):
    """I2: a phase without a cusp; J against gamma^3 (and the series coefficient of f68f_1c, reported)."""
    sr = SER.series_coefficients(eps, p, np.array([th]))
    A4 = sr["A"][0]
    r = J_phase(eps, p, th, gammas)
    J = np.array(r["J"])
    x = float(np.log(abs(J[1] / J[0])) / np.log(gammas[1] / gammas[0]))
    return {"eps": eps, "p": p, "th": th, "gammas": gammas, "J": J.tolist(), "nray": r["nray"], "x": x,
            "series_ratio": (J / np.array(gammas) ** 3 / (16.0 * SER.s4hat(A4) * A4[0] ** -2)).tolist()}


NV_COUNT = 800               # B.N_V for the scan (as d2d); the bisection of a jump and the gap at the refined point use
                             # NV_RAYS (6400): just below p_c the three rays fall into one cell of 800 (smoke run 30 Nov,
                             # eps 11, p/p_c 0.98: the refined point had one ray, 8.6e-4 from theta = -p/2)


def count_task(eps, p, n_th):
    """I4: the cut locus at one p. (a) The symmetric line theta = -p/2 with B.N_V = NV_RAYS: the gap of the two lowest
    rays (0 by the mirror symmetry where two rays tie, inf where there is one ray). (b) A scan of n_th phases (B.N_V =
    NV_COUNT) for jumps of the first-arrival ray; each jump is refined by bisection and its gap evaluated with NV_RAYS;
    a jump is a tie only if that gap vanishes (steep but continuous changes of one ray are not ties). Smoke run 30 Nov:
    with NV_COUNT alone the three rays just below p_c fall into one cell, and at 90 phases a tie inside a three-ray
    window narrower than the step is not flagged, so the line is tested directly."""
    ths = 2 * math.pi * np.arange(n_th) / n_th

    def lowest(thv, nv=NV_COUNT):
        B.N_V = nv
        roots = B.branches(eps, p, thv, 1000)
        v = np.concatenate(roots)
        tt = np.concatenate([np.full(r.size, t) for r, t in zip(roots, thv)])
        vv = B.newton(v, eps, p, tt, 4000)
        _, _, S = B.end_state(vv, eps, p, tt, 4000)
        out, k = [], 0
        for r in roots:
            Sv, vr = S[k:k + r.size], vv[k:k + r.size]
            k += r.size
            o = np.argsort(Sv)
            gap = float(Sv[o[1]] - Sv[o[0]]) if r.size > 1 else float("inf")
            out.append((float(vr[o[0]]), float(Sv[o[0]]), gap, int(r.size)))
        return out

    line = lowest(np.array([(-p / 2) % (2 * math.pi)]), NV_RAYS)[0]
    res = []
    for k in range(0, n_th, 90):
        res += lowest(ths[k:k + 90])
    v = np.array([r[0] for r in res])
    dv = np.abs(np.diff(np.r_[v, v[0]]))
    med = float(np.median(dv))
    jumps = np.nonzero(dv > max(20 * med, 1e-3))[0]
    ties = []
    for j in jumps:
        a, b = ths[j], ths[j] + 2 * math.pi / n_th
        va = res[j][0]
        for _ in range(30):
            m = 0.5 * (a + b)
            vm = lowest(np.array([m % (2 * math.pi)]))[0][0]
            if abs(vm - va) < 0.5 * dv[j]:
                a = m
            else:
                b = m
        r = lowest(np.array([0.5 * (a + b) % (2 * math.pi)]), NV_RAYS)[0]
        ties.append({"theta": 0.5 * (a + b) % (2 * math.pi), "gap": r[2], "nray": r[3],
                     "theta_plus_half_p": float(((0.5 * (a + b) + p / 2 + math.pi) % (2 * math.pi)) - math.pi)})
    return {"p": p, "line_gap": line[2], "line_nray": line[3], "ties": ties, "Smin": [r[1] for r in res],
            "max_rays": max(r[3] for r in res)}


COUNT_P = [0.25, 0.5, 0.9, 0.98, 1.02, 1.1, 1.5, 2.5]
I1_DEV = [(8.0, 2.0, 0.7), (12.0, 2.4, 5.08)]
I2_PHASE = (9.0, 0.0, 0.0, [0.008, 0.004])


# =============================================================================
# cache and dispatch
# =============================================================================

_FILE = Path(__file__).resolve()
_CACHE = _FILE.parents[2] / "results" / "F6_order_dynamics" / "F6.8j" / "cache"
_TASKS = {"row": row_task, "sym": symmetry_task, "check": check_task, "control": control_task, "count": count_task}


def _key(tag, args):
    code = {"file": provenance.sha256_file(_FILE), "B": provenance.sha256_file(B.__file__),
            "EX": provenance.sha256_file(EX.__file__), "NF": provenance.sha256_file(NF.__file__)}
    return hashlib.sha256(json.dumps({"tag": tag, "args": args, "code": code}, sort_keys=True).encode()).hexdigest()[:32]


def _dispatch(tag, args, use_cache):
    """One task; rows are cached; a RuntimeError is returned as {"error": ...} (an instrument failure, not cached)."""
    path = _CACHE / f"{_key(tag, list(args))}.json"
    if use_cache and path.exists():
        try:
            return json.loads(path.read_text())
        except (OSError, ValueError):
            pass
    try:
        out = _TASKS[tag](*args)
    except RuntimeError as err:
        return {"error": str(err), "tag": tag, "args": list(args)}
    if use_cache:
        try:
            _CACHE.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(out))
            os.replace(tmp, path)
        except OSError:
            pass
    return out


# =============================================================================
# run
# =============================================================================

def run(p, ctx):
    eps = float(p["eps"])
    gs, ns, nt = [float(g) for g in p["gammas"]], int(p["ns"]), int(p["nt"])
    use_cache = bool(p["cache"]) and not ctx.quick
    pc, sp, tp, n0, Psi = cusp(eps)
    nrow = len(patch_nodes(eps, gs[0], ns, nt))
    jobs = [("row", (eps, g, i, ns, nt), use_cache) for g in gs for i in range(nrow)]
    sym_args = [(eps, gs[0], nrow // 2 - 2, 3, ns, nt), (eps, gs[0], nrow // 2 - 2, 8, ns, nt),
                (eps, gs[-1], nrow // 2 + 1, 4, ns, nt)]            # the phases of d2d (k clamped to the row)
    jobs += [("sym", a, use_cache) for a in sym_args]
    i1_pts = I1_DEV + [(eps, 0.5 * pc, (-0.25 * pc + 1.0) % (2 * math.pi))]
    jobs += [("check", a, use_cache) for a in i1_pts]
    jobs += [("control", I2_PHASE, use_cache)]
    cps = [f * pc for f in COUNT_P] + [-0.5 * pc]
    jobs += [("count", (eps, q, int(p["i4_nth"])), use_cache) for q in cps]
    res = parallel_map(_dispatch, jobs, ctx.workers, ctx.progress, lambda i, r, d, n: f"  {d}/{n} tasks")
    k = 0
    rows_res = res[k:k + len(gs) * nrow]; k += len(gs) * nrow
    sym = res[k:k + 3]; k += 3
    chk = res[k:k + len(i1_pts)]; k += len(i1_pts)
    ctl = res[k]; k += 1
    cnt = res[k:k + len(cps)]

    L = [f"F6.8j: the cusp term at eps {eps:g} (card docs/F6_8j_card_draft.md; part eps{eps:g})",
         f"  constants (fixed before the run): p_c* {pc:.9f}, sig' {sp:.6f}, tau' {tp:.6f}, N'_0 {n0:.6f}, "
         f"Psi {Psi:.6f}; C {C_CUSP}; {nrow} rows (ns {ns}, nt {nt}), tau >= 0 doubled"]
    data = {"eps": eps, "cusp": {"p_c": pc, "sig_p": sp, "tau_p": tp, "N0": n0, "Psi": Psi}, "gammas": gs}
    failed = [r for r in res if isinstance(r, dict) and "error" in r]
    data["failed_tasks"] = failed
    for f in failed:
        L.append(f"  task failed: {f['tag']} {f['args']}: {f['error']}")

    # I1
    i1_ok = all("error" not in c and c["dev_one"] <= p["i1_one"] and c["dev_dec"] <= p["i1_dec"] for c in chk)
    for c in chk:
        if "error" not in c:
            L.append(f"  I1 needle eps {c['eps']:g} p {c['p']:.5f} theta {c['th']:.5f}: one window {c['dev_one']:.1e} "
                     f"(tol {p['i1_one']:g}), per decade {c['dev_dec']:.1e} against the grid {I1_REF[0]} x "
                     f"{I1_REF[1]} (tol {p['i1_dec']:g}; against 4001: {c['dev_dec_4001']:.1e}, reported)")
    L.append(f"  I1 {'OK' if i1_ok else 'FAILED'}")
    # I2
    i2_ok = "error" not in ctl and p["i2_lo"] <= ctl["x"] <= p["i2_hi"]
    if "error" not in ctl:
        L.append(f"  I2 control eps {ctl['eps']:g} p 0 theta 0 ({ctl['nray']} ray): exponent {ctl['x']:.4f} between gamma "
                 f"{ctl['gammas'][0]:g} and {ctl['gammas'][1]:g} (band [{p['i2_lo']}, {p['i2_hi']}]); ratio to the series "
                 + ", ".join(f"{x:.4f}" for x in ctl["series_ratio"]) + f" {'OK' if i2_ok else 'FAILED'}")
    else:
        L.append("  I2 FAILED (task error)")
    # I3
    i3_ok = all("error" not in s and s["rel"] <= p["i3_tol"] for s in sym)
    for s in sym:
        if "error" not in s:
            L.append(f"  I3 symmetry gamma {s['gam']:g} p {s['p']:.6f} dtheta {s['dtheta']:.3e}: J(+) {s['J_plus']:+.9e} "
                     f"J(-) {s['J_minus']:+.9e} rel {s['rel']:.1e}")
    L.append(f"  I3 {'OK' if i3_ok else 'FAILED'} (tol {p['i3_tol']:g})")
    # I4
    i4_ok = all("error" not in c for c in cnt)
    if i4_ok:
        for q, c in zip(cps[:-1], cnt[:-1]):
            real = [t for t in c["ties"] if math.isfinite(t["gap"]) and t["gap"] <= p["i4_gap"]]
            off = [t for t in real if abs(t["theta_plus_half_p"]) > p["i4_theta"]]
            on_line = math.isfinite(c["line_gap"]) and c["line_gap"] <= p["i4_gap"]
            ok = (on_line if q < pc else not on_line) and not off
            i4_ok &= ok
            L.append(f"  I4 count p/p_c {q / pc:.2f}: line theta = -p/2: {c['line_nray']} rays, gap {c['line_gap']:.1e} "
                     f"({'tie' if on_line else 'no tie'}); scan: {len(c['ties'])} jump(s), {len(real)} tie(s), "
                     f"{len(off)} off the line {'OK' if ok else 'FAILED'}")
        S1 = np.array(cnt[1]["Smin"]); S2 = np.array(cnt[-1]["Smin"])
        mirror = float(np.max(np.abs(S2[(-np.arange(S1.size)) % S1.size] - S1)))
        i4_ok &= mirror <= p["i4_mirror"]
        L.append(f"  I4 mirror S_min(-p, -theta) against S_min(p, theta) at p_c/2: {mirror:.1e} (tol {p['i4_mirror']:g})")
        data["i4_mirror"] = mirror
    L.append(f"  I4 {'OK' if i4_ok else 'FAILED'}")
    data["count"] = [{k2: v for k2, v in c.items() if k2 != "Smin"} for c in cnt]
    data["i1"], data["i2"], data["i3"] = chk, ctl, sym

    # the patch
    summary = []
    rows_ok = not any("error" in r for r in rows_res)
    if rows_ok:
        for gi, g in enumerate(gs):
            rows = patch_nodes(eps, g, ns, nt)
            for i, r in enumerate(rows):
                jr = rows_res[gi * nrow + i]
                r["J"], r["J_nf"] = jr["J"], jr["J_nf"]
            ex, nf = patch_sum(rows, "J"), patch_sum(rows, "J_nf")
            pred = C_CUSP * Psi * g ** (11 / 7) / (2 * math.pi)
            ng = sum(sum(jr["guide"]) for jr in rows_res[gi * nrow:(gi + 1) * nrow])
            summary.append({"gamma": g, "Q": ex["total"], "Q_core": ex["core"], "tails": [ex["tail_minus"], ex["tail_plus"]],
                            "Q_nf": nf["total"], "prediction": pred, "R": ex["total"] / nf["total"],
                            "Q_over_pred": ex["total"] / pred, "nf_over_pred": nf["total"] / pred, "guided": ng})
            s = summary[-1]
            L.append(f"  gamma {g:g}: Q {s['Q']:+.6e} (tails {s['tails'][0]:+.1e} / {s['tails'][1]:+.1e}; {ng} guided); "
                     f"prediction {pred:+.6e}; Q/pred {s['Q_over_pred']:.5f}; Q_nf/pred {s['nf_over_pred']:.5f}; "
                     f"R = Q/Q_nf {s['R']:.5f}")
        xs = [math.log(summary[i + 1]["Q"] / summary[i]["Q"]) / math.log(gs[i + 1] / gs[i]) for i in range(len(gs) - 1)]
        for i, x in enumerate(xs):
            L.append(f"  exponent between gamma {gs[i]:g} and {gs[i + 1]:g}: {x:.4f} (11/7 = {11 / 7:.4f}; smooth: 3)")
        nfp = [s["nf_over_pred"] for s in summary]
        i5_ok = (max(nfp) - min(nfp)) <= p["i5_tol"]
        L.append(f"  I5 node layout: Q_nf/pred {min(nfp):.5f} ... {max(nfp):.5f} (spread tol {p['i5_tol']:g}) "
                 f"{'OK' if i5_ok else 'FAILED'}")
        data["patch"] = summary
        data["exponents"] = xs
        data["rows"] = rows_res
    else:
        i5_ok = False
        L.append("  patch: a row failed; no sums")
    instr_ok = i1_ok and i2_ok and i3_ok and i4_ok and i5_ok and rows_ok and not failed
    if not instr_ok:
        status, sub = "INSTRUMENT_FAILED", ""
    else:
        R, x = summary[-1]["R"], xs[-1]
        dr, dx = abs(R - 1.0), abs(x - 11 / 7)
        L.append(f"  judged at gamma {gs[-1]:g}: |R - 1| {dr:.5f} (holds <= {p['r_ok']}, fails > {p['r_bad']}); "
                 f"|x - 11/7| {dx:.5f} (holds <= {p['x_ok']}, fails > {p['x_bad']})")
        if dr > p["r_bad"] or dx > p["x_bad"]:
            status, sub = "FAILED", ""
        elif dr <= p["r_ok"] and dx <= p["x_ok"]:
            status, sub = "PASSED", ""
        else:
            status, sub = "UNDECIDED", " (inconclusive)"
    data["sub_label"] = sub.strip(" ()") or None
    L.append(f"  verdict of part eps{eps:g}: {status}{sub}" + ("  [quick run: decides nothing]" if ctx.quick else ""))
    return Result(status, L, data)
