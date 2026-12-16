"""
F8.1b -- the age term of a point mass and its far field
=======================================================

Card docs/F8_1b_card_draft.md (draft 2, FROZEN 16 Dec 2026, author_decisions 71, 77, 78). Development:
docs/derivations/f81b_dev.md sections 8-23 and docs/derivations/age_T_review.md section 8; the computing code is the
development code, imported unchanged: diag/f81b_d2.py (polar-grid needle), f81b_d2b.py (axis grid, annulus, J),
f81b_d2c.py (ring model, K, C_r), f81b_d3a.py (gridless one-ray needle), f81b_d3b.py (closed-form order M^2), and for the
control diag/f68i_d7.py (the D7 cusp-patch machinery).

Geometry (f81b_dev section 9): transverse units l_E = sqrt(R_s L), Phi in units of R_s, gamma = l_k^2/(2 l2 L R_s); the
mass at s_l on the axis, the pair endpoint offset Y. The needle A(c) = (6/pi) c^-2 int ds int d^2X [c - Phi]_+ (flat:
1); the age term of one pair J(gamma) = int ds g0(s^2 A(gamma s)) with g0 and the moments G of the kernel table of F6.8a.

Parts
-----
A        (judged; kernel BD, as in development) the six results A1-A6 and the instruments I1, I3:
  A1 exact alignment: the axis grid (one azimuth, 40 000 radial nodes) at 31 c in [1e-7, 1e-1]; a = median of
     A c^(1/2) over c <= 1e-4; J(gamma) against (2/3) a^(-2/3) G(2/3) gamma^(1/3) at gamma 1e-2, 1e-3, 3e-4 (M2).
  A2 near alignment: the annulus (600 x 16 000 nodes, 24 slices, 25 values per decade of c from 1e-4 gamma to
     3 gamma); j = J/gamma^(1/3) at x = |Y|/gamma^(4/3) = 0.3, 1, 3 for gamma 1e-3, 1e-4, 1e-5 (M3 at x 0.3, 1).
  A3 ring model: a_ring = 16 sqrt2 I_s (M1); j_ring(x) (M3); K from the large-z series and the moments; K s_l^2 at
     s_l 0.1, 0.25, 0.5, 0.75, 0.9 (M7b: the pairs s_l, 1 - s_l); j_ring(3000) (M7a).
  A4 order M off the caustic: the gridless needle at Y 4, c 0.01, 0.1, 1, 4, M 1e-2, 2e-2, 4e-2 (M4).
  A5 order M^2 closed form: a_k(Y 4) and A2_closed against the Richardson value (8 d(M) - d(2M))/(4 M^2), M 1e-2,
     at c 0.01, 1, 4 (M5); the BD integral of the series (k <= 5) against -a_3 gamma^3 at gamma 3e-3 (M6).
  A6 pair integral: K and C_r of the strong part (ring model), a_3 Y^10 of the weak tail; reported.
  I1 M = 0 gives A = 1: gridless needle to 1e-12 (Y 4 at c 0.01, 0.1, 1, 4; Y 1 at c 1e-3, 1e-2, 0.1), axis grid to
     1e-7 (c 1e-7, 1e-5, 1e-3, 0.1), annulus to 5e-4 (the A2 layout at gamma 1e-3, x 1 and gamma 1e-5, x 0.3; the
     annulus centred on the straight ray |X| = |Y| s).
  I3 doubling the nodes changes the annulus needle by <= 5e-4 (relative) at c 1e-5 ... 3e-3 (gamma 1e-3, x 1, i.e.
     Y = 1e-4 as in f81b_dev section 11; the A2 layout, one annulus per decade, every needle node with c >= 1e-5), and the gridless needle by <= 1e-12 (Y 1, c 1e-3; Y 4, c 0.01). The nodes
     of the annulus are its 600 x 16 000 nodes per slice (card A2; f81b_dev section 11: "doubling both node
     counts"); the same rows with the 24 slices doubled as well are reported, not judged. The gridless needle
     doubles its slices, angles and radial nodes.
control  (instrument I2) the D7 machinery at eps 30, gamma 1e-3 on the F6.8j layout (30 rows) reproduces the F6.8j
         record Q = -1.4060198332553175e-09 (results/F6_order_dynamics/F6.8j/20261202T015023Z_eps30_seed0_952f4107)
         to 1e-5 relative (card draft 2: the needle window). Rows cached (results/F8_data/F8.1b/cache, keyed with the
         code md5); an interrupted part continues.
B        (RECORDED; variant B-C5, kernel C5) G(2/3), G(2), G(5/2) of C5; j_ring(x) and x^3 j at x 0, 3, 10, 30, 100;
         off the caustic the series integral against -(5/4) G(5/2) a_4 gamma^4 at gamma 3e-2, 1e-2; the ratio
         J_C5/J_BD = (5/4) G_C5(5/2) (F4/F3) (l_k/b)^2/(2 l2); outside R_E and in the laboratory the BD estimates of
         f81b_dev sections 18 and 23 times that ratio at b = r (order of magnitude only).

Metrics (card section 4)
------------------------
M1 |a_grid/a_ring - 1| <= 1e-4.   M2 the three ratios within 1 +- 1e-3.
M3 at x 0.3 and 1: spread (max - min)/|mean| of j over the three gamma <= 0.02, and |j_ring/mean - 1| <= 0.02.
M4 (A(2M) - 1)/(A(M) - 1) within 4 +- 0.05 at M 1e-2 for all c.   M5 |closed/Richardson - 1| <= 1e-4 at the three c.
M6 J2/(-a_3 gamma^3) within 1 +- 0.01 at gamma 3e-3.
M7 |x^2 j_ring(3000)/K - 1| <= 0.01 and |K(s)s^2 / (K(1-s)(1-s)^2) - 1| <= 1e-6 for s 0.1, 0.25.

Verdict
-------
Part A: INSTRUMENT_FAILED if I1 or I3 fails; PASSED if M1-M7 hold; FAILED if M2, M3, M4 or M6 is outside twice its band
(a different power of gamma or a linear part in M); UNDECIDED otherwise. Part control: PASSED if I2 holds, else
INSTRUMENT_FAILED. F8.1b PASSED needs part A PASSED and part control PASSED; part B is reported only.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np

from core.stats.parallel import parallel_map
from core.testing import Result
from phases.F6_order_dynamics import F6_08a_bd_action_conformal as F68A

BD = (-1.0, 9.0, -16.0, 8.0)
C5 = (-2.0, 28.0, -82.0, 88.0, -32.0)
_ROOT = Path(__file__).resolve().parents[2]
_CACHE = _ROOT / "results" / "F8_data" / "F8.1b" / "cache"

TEST = {
    "id": "F8.1b",
    "phase": "F8",
    "title": "The age term of a point mass and its far field",
    "theory_part": "the action of the order for a point mass: the needle of a point lens under the kernel moments",
    "question": "Which powers of gamma survive the BD moments for the needle of a point lens, is the age term analytic "
                "in M off the caustic, and what is the resulting far-field correction of a point mass?",
    "method": "the F8.1b development tools imported unchanged (grids, annulus, ring model, gridless needle, closed "
              "form at order M^2) with the BD kernel (part A), the D7 cusp-patch machinery at eps 30 (control), and "
              "the same tools with the C5 kernel of H6 (part B, reported)",
    "prediction": "H: no fractional power of gamma from a point lens: off the caustic the first survivor is gamma^3 at "
                  "order M^2 (no order-M part); near alignment J = gamma^(1/3) j(Y/gamma^(4/3)) with a pair integral "
                  "gamma^3 [(4/3) K ln(1/gamma) + finite], K finite (f81b_dev sections 11-20)",
    "criterion": "part A: INSTRUMENT_FAILED if I1 or I3 fails; PASSED if M1-M7 hold; FAILED if M2, M3, M4 or M6 is "
                 "outside twice its band; else UNDECIDED. Control (I2): Q(eps 30, gamma 1e-3) within 1e-5 of F6.8j. "
                 "F8.1b PASSED needs A and control PASSED",
    "null_model": "the flat needle (M = 0, A = 1) and the plane-wave control of F6.8j (I2)",
    "level": "chain",
    "meters": [],
    "depends_on": ["F6.8j", "F6.13"],
    "params": {
        # A1
        "axis_c": [1e-7, 1e-1, 31], "axis_nrho": 40000, "amp_cmax": 1e-4, "gam_M2": [1e-2, 1e-3, 3e-4], "tol_M2": 1e-3,
        # A2
        "gam_A2": [1e-3, 1e-4, 1e-5], "x_A2": [0.3, 1.0, 3.0], "x_M3": [0.3, 1.0], "tol_M3": 0.02,
        # A3
        "tol_M1": 1e-4, "sl_K": [0.1, 0.25, 0.5, 0.75, 0.9], "sl_sym": [0.1, 0.25], "x_M7": 3000.0,
        "tol_M7": 0.01, "tol_sym": 1e-6,
        # A4, A5
        "Y_off": 4.0, "c_A4": [0.01, 0.1, 1.0, 4.0], "M_A4": [1e-2, 2e-2, 4e-2], "tol_M4": 0.05,
        "c_M5": [0.01, 1.0, 4.0], "tol_M5": 1e-4, "gam_M6": 3e-3, "tol_M6": 0.01,
        # instruments
        "flat_axis_c": [1e-7, 1e-5, 1e-3, 1e-1], "tol_I1_axis": 1e-7,
        "flat_ann": [[1e-3, 1.0], [1e-5, 0.3]], "tol_I1_ann": 5e-4,
        "flat_gridless": [[4.0, [0.01, 0.1, 1.0, 4.0]], [1.0, [1e-3, 1e-2, 0.1]]], "tol_I1_gridless": 1e-12,
        "I3_ann": [1e-3, 1.0, 1e-5], "tol_I3_ann": 5e-4,
        "I3_gridless": [[1.0, 1e-3], [4.0, 0.01]], "tol_I3_gridless": 1e-12,
        # control
        "eps_ctrl": 30.0, "gam_ctrl": 1e-3, "Q_f68j": -1.4060198332553175e-09, "tol_I2": 1e-5, "cache": True,
        # B-C5 (estimates of f81b_dev sections 18, 22-23; constants as there)
        "x_B": [0.0, 3.0, 10.0, 30.0, 100.0], "gam_B": [3e-2, 1e-2], "c5_F68e3": 3.05e-7, "l_planck": 1.616e-35,
        "D_earth": 9.2e15, "Teff_over_D": 1.117, "r_lab": 1.0,
    },
    "parts": {"A": {}, "control": {}, "B": {}},
    "quick": {"axis_c": [1e-5, 1e-1, 9], "gam_M2": [1e-2], "gam_A2": [1e-2], "x_A2": [1.0], "x_M3": [1.0],
              "flat_ann": [[1e-2, 1.0]], "I3_ann": [1e-2, 1.0, 2e-3], "c_A4": [0.1], "c_M5": [0.1],
              "x_M7": 300.0, "cache": False, "quick_rows": [0, 15], "x_B": [3.0]},
    "estimate": "A ~1 h with 2 processes (11 annulus tables of ~5 min, the rest minutes); control ~2 CPU-h (30 D7 "
                "rows, cached); B ~1 min",
}


# ============================================================================ helpers

def set_kernel(C):
    """In place: F6.8a and diag/f68i_d2b_nf hold the same dict object."""
    F68A.BD_COEFFS[4] = tuple(float(c) for c in C)


def _rel(a, b):
    return abs(a / b - 1.0)


def _status(inst_ok, passed, failed):
    if not inst_ok:
        return "INSTRUMENT_FAILED"
    if passed:
        return "PASSED"
    if failed:
        return "FAILED"
    return "UNDECIDED"


# ============================================================================ part A tasks (kernel BD in every task)

def _t_axis(c, n_rho, M):
    from diag import f81b_d2 as D2
    set_kernel(BD)
    return float(D2.A([c], [0.0, 0.0], sl=0.5, M=M, n_rho=n_rho, n_phi=1)[0])


def _ann_table(gam, x, flat):
    """The A2 layout (f81b_d2b.table_off); flat: M = 0 with the annulus on the straight ray (I1)."""
    from diag import f81b_d2 as D2
    from diag import f81b_d2b as B
    set_kernel(BD)
    y = x * gam ** (4.0 / 3.0)
    c_hi = 6.0 * gam if gam >= 1e-2 else 3.0 * gam
    c_lo = 1e-4 * gam
    if not flat:
        cs, As = B.table_off(y, c_lo, c_hi)
        return {"cs": cs.tolist(), "A": As.tolist()}
    orig_phi, orig_rad = D2.phi_field, B.image_radii
    D2.phi_field = lambda s, X, Y, sl, M=1.0: orig_phi(s, X, Y, sl, 0.0)
    B.image_radii = lambda s, sl, yy: (yy * s, yy * s)
    try:
        cs, As = B.table_off(y, c_lo, c_hi)
    finally:
        D2.phi_field, B.image_radii = orig_phi, orig_rad
    return {"cs": cs.tolist(), "A": As.tolist()}


def _A_ann_chunked(cs, y, sl=0.5, n_rho=600, n_phi=16000, n_s=24, chunk=2000):
    """f81b_d2b.A_ann with the azimuth processed in chunks (same nodes and sums; memory for the doubled grid)."""
    from diag import f81b_d2 as D2
    from diag import f81b_d2b as B
    cs = np.atleast_1d(np.asarray(cs, float))
    xs, ws = np.polynomial.legendre.leggauss(n_s)
    sn, wn = 0.5 * (xs + 1), 0.5 * ws
    tot = np.zeros(cs.size)
    phis = (np.arange(n_phi) + 0.5) * 2 * math.pi / n_phi
    Y = np.array([y, 0.0])
    for s, w in zip(sn, wn):
        r1, r2 = B.image_radii(s, sl, y)
        mg = 6 * math.sqrt(2 * cs.max() * s * (1 - s)) + 1e-9
        r0, r3 = max(0.0, r1 - mg), r2 + mg
        dr = (r3 - r0) / n_rho
        rho = r0 + (np.arange(n_rho) + 0.5) * dr
        for j0 in range(0, n_phi, chunk):
            R, P = np.meshgrid(rho, phis[j0:j0 + chunk], indexing="ij")
            X = np.stack([R * np.cos(P), R * np.sin(P)], axis=-1)
            Ph = D2.phi_field(s, X, Y, sl)
            dA = R * dr * (2 * math.pi / n_phi)
            for i, c in enumerate(cs):
                tot[i] += w * np.sum(np.maximum(c - Ph, 0.0) * dA)
    return 6 / math.pi * tot / cs ** 2


def _t_ann_double(gam, x, c_min):
    """I3: the annulus of the A2 layout (f81b_d2b.table_off: one annulus per decade, the margin set by that decade)
    with its nodes as in A2 and doubled, at every needle node with c >= c_min."""
    from diag import f81b_d2b as B
    set_kernel(BD)
    y = x * gam ** (4.0 / 3.0)
    c_hi = 6.0 * gam if gam >= 1e-2 else 3.0 * gam
    c_lo = 1e-4 * gam
    edges = np.geomspace(c_lo, c_hi, int(round(math.log10(c_hi / c_lo))) + 1)
    out = {"c": [], "A1": [], "A2": [], "A3": []}
    for a, b in zip(edges[:-1], edges[1:]):
        cc = np.geomspace(a, b, B.N_DEC + 1)[:-1] if b < edges[-1] else np.geomspace(a, b, B.N_DEC + 1)
        sel = cc >= c_min
        if not sel.any():
            continue
        a1 = _A_ann_chunked(cc, y)
        a2 = _A_ann_chunked(cc, y, n_rho=2 * 600, n_phi=2 * 16000)
        a3 = _A_ann_chunked(cc, y, n_rho=2 * 600, n_phi=2 * 16000, n_s=2 * 24)
        out["c"] += cc[sel].tolist()
        out["A1"] += a1[sel].tolist()
        out["A2"] += a2[sel].tolist()
        out["A3"] += a3[sel].tolist()
    return out


def _t_gridless(y, cs, M, double):
    from diag import f81b_d3a as D3A
    set_kernel(BD)
    kw = {"n_sl": 2 * D3A.N_SL, "n_th": 2 * D3A.N_TH, "n_rad": 2 * D3A.N_RAD} if double else {}
    return [float(v) for v in D3A.A_one(list(cs), y, 0.5, M=M, **kw)]


def _t_ring(xs, sls, x7):
    from scipy.integrate import quad
    from diag import f81b_d2c as RING
    from diag.f68i_d2b_nf import g0
    from diag.f81b_d3a import moment_J3
    set_kernel(BD)
    XE, g, Is, H, rho = RING.ring(0.5)
    hfun = lambda z: 8 * math.sqrt(2) / math.pi * Is * RING.psi(g * z)

    def j(x):
        f = lambda t: float(g0(t ** 1.5 * hfun(x / t))) if t > 0 else -1.0
        tmax = max((90 / hfun(x / 50.0)) ** (2 / 3) * 2 if x > 0 else 50.0, 50.0)
        edges = np.concatenate([[0.0], np.geomspace(1e-6, tmax, 120)])
        return sum(quad(f, edges[i], edges[i + 1], epsabs=0, epsrel=1e-12, limit=200)[0]
                   for i in range(len(edges) - 1))

    def K_at(sl):
        _, g2, Is2, _, _ = RING.ring(sl)
        hi2 = 8 * math.sqrt(2) / math.pi * Is2 * math.sqrt(2 / g2) * RING.C(0)
        b2 = [RING.C(n) / RING.C(0) * (2 * g2) ** -n for n in range(4)]
        return moment_J3([hi2, hi2 * b2[1], hi2 * b2[2], hi2 * b2[3]])

    return {"a_ring": 16 * math.sqrt(2) * Is, "I_s": Is, "j": {str(x): j(x) for x in xs},
            "K": {str(s): K_at(s) for s in sls}, "j7": j(x7)}


def _t_strong():
    from diag import f81b_d2c as RING
    set_kernel(BD)
    K, Cr, wl, d = RING.strong_integral()
    return {"K": K, "C_r": Cr, "last_x2j": [float(v) for v in wl], "d": d}


def _t_closed(y, cs, gam6):
    from scipy.integrate import quad
    from diag import f81b_d3b as W
    from diag.f68i_d2b_nf import kernel_derivs
    set_kernel(BD)
    aks = [W.a_k(k, y) for k in range(6)]
    closed = [W.A2_closed(c, y) for c in cs]
    A = lambda c: sum(a * c ** k for k, a in enumerate(aks))
    f = lambda s: float(kernel_derivs(s * s)[1]) * A(gam6 * s) if s > 0 else 0.0
    e = np.linspace(0, 12, 25)
    J2 = sum(quad(f, a, b, epsabs=0, epsrel=1e-12, limit=200)[0] for a, b in zip(e[:-1], e[1:]))
    return {"a_k": aks, "closed": closed, "J2": J2, "a3Y10": W.a_k(3, 2.0) * 2.0 ** 10}


def _dispatch(kind, args):
    return {"axis": _t_axis, "ann": _ann_table, "ann2": _t_ann_double, "gl": _t_gridless, "ring": _t_ring,
            "strong": _t_strong, "closed": _t_closed}[kind](*args)


def part_A(p, ctx):
    from diag import f81b_d2b as B
    from diag.f68i_d2b_nf import G_mellin
    t0 = time.time()
    set_kernel(BD)
    lo, hi, n = p["axis_c"]
    cs_axis = np.geomspace(float(lo), float(hi), int(n))
    gA2 = [float(g) for g in p["gam_A2"]]
    xA2 = [float(x) for x in p["x_A2"]]
    Y = float(p["Y_off"])
    jobs = []
    jobs += [("axis", (float(c), int(p["axis_nrho"]), 1.0)) for c in cs_axis]
    jobs += [("axis", (float(c), int(p["axis_nrho"]), 0.0)) for c in p["flat_axis_c"]]
    jobs += [("ann", (g, x, False)) for g in gA2 for x in xA2]
    jobs += [("ann", (float(g), float(x), True)) for g, x in p["flat_ann"]]
    g3, x3, c3 = p["I3_ann"]
    jobs += [("ann2", (float(g3), float(x3), float(c3)))]
    jobs += [("gl", (float(y), [float(c) for c in cs], 0.0, False)) for y, cs in p["flat_gridless"]]
    jobs += [("gl", (float(y), [float(c)], 1.0, d)) for y, c in p["I3_gridless"] for d in (False, True)]
    jobs += [("gl", (Y, [float(c) for c in p["c_A4"]], float(M), False)) for M in p["M_A4"]]
    jobs += [("ring", ([float(x) for x in p["x_M3"]], [float(s) for s in p["sl_K"]], float(p["x_M7"])))]
    jobs += [("strong", ())] if not ctx.quick else []
    jobs += [("closed", (Y, [float(c) for c in p["c_M5"]], float(p["gam_M6"])))]
    # heaviest first
    order = sorted(range(len(jobs)), key=lambda i: {"ann2": 0, "ann": 1, "strong": 2}.get(jobs[i][0], 3))
    res_o = parallel_map(_dispatch, [jobs[i] for i in order], ctx.workers, ctx.progress,
                         lambda i, r_, d, n_: f"[F8.1b A] task {d}/{n_} ({time.time() - t0:.0f} s)")
    res = [None] * len(jobs)
    for k, i in enumerate(order):
        res[i] = res_o[k]
    it = iter(res)
    A_axis = np.array([next(it) for _ in cs_axis])
    flat_axis = [next(it) for _ in p["flat_axis_c"]]
    ann = {(g, x): next(it) for g in gA2 for x in xA2}
    flat_ann = [next(it) for _ in p["flat_ann"]]
    dbl = next(it)
    flat_gl = [next(it) for _ in p["flat_gridless"]]
    gl3 = [(next(it), next(it)) for _ in p["I3_gridless"]]
    offM = {float(M): np.array(next(it)) for M in p["M_A4"]}
    ring = next(it)
    strong = next(it) if not ctx.quick else None
    cl = next(it)

    lines = ["F8.1b part A (kernel BD): the structure of the point-lens age term; f81b_dev geometry, s_l 1/2"]
    # ---------------- instruments
    i1_gl = max(abs(v - 1.0) for r_ in flat_gl for v in r_)
    i1_ax = max(abs(v - 1.0) for v in flat_axis)
    i1_an = max(max(abs(v - 1.0) for v in r_["A"]) for r_ in flat_ann)
    ok1 = (i1_gl <= float(p["tol_I1_gridless"]) and i1_ax <= float(p["tol_I1_axis"])
           and i1_an <= float(p["tol_I1_ann"]))
    lines.append(f"  I1 M = 0: gridless max |A - 1| {i1_gl:.1e} (tol {p['tol_I1_gridless']:g}); axis grid {i1_ax:.1e} "
                 f"(tol {p['tol_I1_axis']:g}); annulus {i1_an:.1e} (tol {p['tol_I1_ann']:g}): "
                 + ("OK" if ok1 else "FAILS"))
    d_ann = max(abs(b / a - 1.0) for a, b in zip(dbl["A1"], dbl["A2"]))
    d_gl = max(abs(b[0] - a[0]) for a, b in gl3)
    ok3 = d_ann <= float(p["tol_I3_ann"]) and d_gl <= float(p["tol_I3_gridless"])
    lines.append(f"  I3 doubled nodes: annulus (gamma {g3:g}, x {x3:g}, {len(dbl['c'])} nodes c >= {c3:g}) max rel {d_ann:.1e} "
                 f"(tol {p['tol_I3_ann']:g}); gridless max |dA| {d_gl:.1e} (tol {p['tol_I3_gridless']:g}): "
                 + ("OK" if ok3 else "FAILS"))
    d_ann3 = max(abs(e / a - 1.0) for a, e in zip(dbl["A1"], dbl["A3"]))
    lines.append(f"  I3 reported: nodes and slices doubled, max rel {d_ann3:.1e}; per c (every 5th node), "
                 "nodes doubled | nodes and slices doubled: "
                 + ", ".join(f"{c:g}: {abs(b / a - 1):.1e} | {abs(e / a - 1):.1e}"
                             for c, a, b, e in list(zip(dbl["c"], dbl["A1"], dbl["A2"], dbl["A3"]))[::5]))
    inst = ok1 and ok3
    # ---------------- A1, A3: M1, M2
    small = cs_axis <= float(p["amp_cmax"])
    a_grid = float(np.median((A_axis * np.sqrt(cs_axis))[small]))
    a_ring = ring["a_ring"]
    m1v = _rel(a_grid, a_ring)
    m1 = m1v <= float(p["tol_M1"])
    lines.append(f"  A1/A3 M1: a (axis grid) {a_grid:.6f}, a (ring) 16 sqrt2 I_s {a_ring:.6f}: |ratio - 1| {m1v:.1e} "
                 f"(tol {p['tol_M1']:g})")
    G23 = G_mellin(2.0 / 3.0)
    m2r = []
    for gm in p["gam_M2"]:
        J = B.J_of(float(gm), np.log(cs_axis), np.log(A_axis), -0.5)
        pred = (2.0 / 3.0) * a_grid ** (-2.0 / 3.0) * G23 * float(gm) ** (1.0 / 3.0)
        m2r.append(J / pred)
        lines.append(f"  A1 M2: gamma {float(gm):7.0e}  J {J:+.8e}  (2/3) a^-2/3 G(2/3) gamma^1/3 {pred:+.8e}  "
                     f"ratio {J / pred:.6f}")
    m2d = max(abs(r_ - 1.0) for r_ in m2r)
    m2 = m2d <= float(p["tol_M2"])
    lines.append(f"  M2 max |ratio - 1| {m2d:.1e} (band {p['tol_M2']:g}); G(2/3) {G23:.8f}")
    # ---------------- A2, A3: M3
    jx = {}
    for (g, x), tab in ann.items():
        J = B.J_of(g, np.log(tab["cs"]), np.log(tab["A"]), 0.0)
        jx[(g, x)] = J / g ** (1.0 / 3.0)
    lines.append("  A2 j = J/gamma^1/3:  x  " + "  ".join(f"gamma {g:.0e}" for g in gA2) + "  ring")
    m3d, m3 = 0.0, True
    for x in xA2:
        vals = [jx[(g, x)] for g in gA2]
        jr = ring["j"].get(str(x))
        row = f"    x {x:4.1f}  " + "  ".join(f"{v:+.4e}" for v in vals)
        if jr is not None:
            row += f"  {jr:+.4e}"
        if x in [float(v) for v in p["x_M3"]]:
            mean = float(np.mean(vals))
            spread = (max(vals) - min(vals)) / abs(mean)
            rr = abs(jr / mean - 1.0)
            m3d = max(m3d, spread, rr)
            m3 &= spread <= float(p["tol_M3"]) and rr <= float(p["tol_M3"])
            row += f"   spread {spread:.4f}, ring/mean - 1 {jr / mean - 1:+.4f} (M3)"
        else:
            row += "   (reported)"
        lines.append(row)
    lines.append(f"  M3 max {m3d:.4f} (band {p['tol_M3']:g})")
    # ---------------- A4: M4
    M1_, M2_, M4_ = [float(M) for M in p["M_A4"]]
    d1, d2, d4 = offM[M1_] - 1.0, offM[M2_] - 1.0, offM[M4_] - 1.0
    r4 = d2 / d1
    m4d = float(np.max(np.abs(r4 - 4.0)))
    m4 = m4d <= float(p["tol_M4"])
    lines.append("  A4 M4 (Y {:g}): c ".format(Y) + ", ".join(f"{c:g}" for c in p["c_A4"]) + ": (A(2M)-1)/(A(M)-1) "
                 + ", ".join(f"{v:.5f}" for v in r4) + f" (band 4 +- {p['tol_M4']:g}); reported (A(4M)-1)/(A(2M)-1) "
                 + ", ".join(f"{v:.5f}" for v in d4 / d2))
    # ---------------- A5: M5, M6
    cA4 = [float(c) for c in p["c_A4"]]
    m5d = 0.0
    for c, clv in zip(p["c_M5"], cl["closed"]):
        k = cA4.index(float(c))
        num = (8.0 * d1[k] - d2[k]) / (4.0 * M1_ * M1_)
        m5d = max(m5d, _rel(clv, num))
        lines.append(f"  A5 M5: c {float(c):5.2f}  A2 closed {clv:.10e}  Richardson {num:.10e}  |rel| {_rel(clv, num):.1e}")
    m5 = m5d <= float(p["tol_M5"])
    gm6 = float(p["gam_M6"])
    pred6 = -cl["a_k"][3] * gm6 ** 3
    r6 = cl["J2"] / pred6
    m6 = abs(r6 - 1.0) <= float(p["tol_M6"])
    lines.append(f"  A5 M6: gamma {gm6:g}  J2 {cl['J2']:+.8e}  -a_3 gamma^3 {pred6:+.8e}  ratio {r6:.6f} "
                 f"(band 1 +- {p['tol_M6']:g}); a_k(Y {Y:g}) " + " ".join(f"{a:.6e}" for a in cl["a_k"]))
    # ---------------- A3, A6: M7
    K = ring["K"]["0.5"]
    x7 = float(p["x_M7"])
    m7a_v = abs(x7 * x7 * ring["j7"] / K - 1.0)
    syms = []
    for s in p["sl_sym"]:
        a_, b_ = ring["K"][str(float(s))] * float(s) ** 2, ring["K"][str(1.0 - float(s))] * (1.0 - float(s)) ** 2
        syms.append(abs(a_ / b_ - 1.0))
    m7 = m7a_v <= float(p["tol_M7"]) and max(syms) <= float(p["tol_sym"])
    lines.append(f"  A3 M7: K (s_l 1/2) {K:+.8e}; x^2 j({x7:g}) {x7 * x7 * ring['j7']:+.6e}: |ratio - 1| {m7a_v:.1e} "
                 f"(tol {p['tol_M7']:g}); K s_l^2 symmetry " + ", ".join(f"{v:.1e}" for v in syms)
                 + f" (tol {p['tol_sym']:g})")
    lines.append("  A3 K(s_l): " + ", ".join(f"{s} {v:+.6e}" for s, v in ring["K"].items()))
    if strong is not None:
        lines.append(f"  A6 (reported): strong part K {strong['K']:+.8e}, C_r {strong['C_r']:+.8e}; weak tail "
                     f"a_3 Y^10 = {cl['a3Y10']:.12f} (b^-10)")
    passed = m1 and m2 and m3 and m4 and m5 and m6 and m7
    failed = (m2d > 2 * float(p["tol_M2"]) or m3d > 2 * float(p["tol_M3"]) or m4d > 2 * float(p["tol_M4"])
              or abs(r6 - 1.0) > 2 * float(p["tol_M6"]))
    status = _status(inst, passed, failed)
    lines.append(f"  metrics: M1 {m1} M2 {m2} M3 {m3} M4 {m4} M5 {m5} M6 {m6} M7 {m7}")
    lines.append(f"cost: {time.time() - t0:.0f} s")
    data = {"a_grid": a_grid, "a_ring": a_ring, "axis": {"c": cs_axis.tolist(), "A": A_axis.tolist()},
            "M2": m2r, "j": {f"{g:g}_{x:g}": v for (g, x), v in jx.items()}, "ring": ring, "strong": strong,
            "offM": {str(M): v.tolist() for M, v in offM.items()}, "closed": cl, "M6": r6,
            "instrument": {"I1": [i1_gl, i1_ax, i1_an], "I3": [d_ann, d_gl]},
            "metrics": {"M1": m1v, "M2": m2d, "M3": m3d, "M4": m4d, "M5": m5d, "M6": abs(r6 - 1.0),
                        "M7": [m7a_v] + syms}}
    return Result(status, lines, data)


# ============================================================================ part control (I2)

def _ctrl_code():
    from diag import f68i_d7 as D7
    return D7.CODE


def _ctrl_row(eps, gam, i, ns, nt, key, use_cache):
    from diag import f68i_d7 as D7
    set_kernel(BD)
    path = _CACHE / f"{key}_{i}.json" if use_cache else None
    if path is not None and path.exists():
        return json.loads(path.read_text())
    out = D7.row_job(eps, gam, i, ns, nt)
    if path is not None:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(out))
        tmp.replace(path)
    return out


def part_control(p, ctx):
    from diag import f68i_d2d as D2D
    from diag import f68i_d7 as D7
    t0 = time.time()
    set_kernel(BD)
    eps, gam = float(p["eps_ctrl"]), float(p["gam_ctrl"])
    ns, nt = D2D.NS, D2D.NT
    D7._with_const(eps)
    nrow = len(D2D.patch_nodes(eps, gam, ns, nt))
    use_cache = bool(p.get("cache", True)) and not ctx.quick
    key = hashlib.sha256(json.dumps([eps, gam, ns, nt, json.dumps(_ctrl_code(), sort_keys=True)]).encode()).hexdigest()[:16]
    rows = list(range(nrow)) if not ctx.quick else [int(i) for i in p["quick_rows"]]
    vals = parallel_map(_ctrl_row, [(eps, gam, i, ns, nt, key, use_cache) for i in rows], ctx.workers, ctx.progress,
                        lambda i, r_, d, n_: f"[F8.1b control] row {d}/{n_} ({time.time() - t0:.0f} s)")
    lines = [f"F8.1b control (instrument I2): the D7 machinery at eps {eps:g}, gamma {gam:g}, F6.8j layout "
             f"(ns {ns}, nt {nt}, {nrow} rows)"]
    if ctx.quick:
        lines.append(f"  quick: rows {rows} only: " + "; ".join(f"row {i} sum J {sum(v['J']):+.8e}" for i, v in zip(rows, vals)))
        lines.append(f"cost: {time.time() - t0:.0f} s")
        return Result("UNDECIDED", lines, {"rows": rows, "vals": vals})
    s = D7.summarise(eps, gam, vals, ns, nt)
    if "error" in s:
        lines.append("  " + s["error"])
        return Result("INSTRUMENT_FAILED", lines, {"summary": s})
    rel = _rel(s["Q"], float(p["Q_f68j"]))
    ok = rel <= float(p["tol_I2"])
    lines.append(f"  Q {s['Q']:+.10e} vs F6.8j {float(p['Q_f68j']):+.10e}: rel {rel:.1e} (tol {p['tol_I2']:g}); "
                 f"Q/Q_nf {s['R_q']:.6f}; max guide check {s['max_check']:.1e}; max rays {s['max_nray']}")
    lines.append(f"cost: {time.time() - t0:.0f} s")
    return Result("PASSED" if ok else "INSTRUMENT_FAILED", lines, {"summary": s, "rel": rel})


# ============================================================================ part B (B-C5, reported)

def _b_ring(xs):
    from scipy.integrate import quad
    from diag import f81b_d2c as RING
    from diag import f68i_d2b_nf as NF
    set_kernel(C5)
    XE, g, Is, H, rho = RING.ring(0.5)
    hfun = lambda z: 8 * math.sqrt(2) / math.pi * Is * RING.psi(g * z)
    out = {}
    for x in xs:
        f = lambda t: float(NF.g0(t ** 1.5 * hfun(x / t))) if t > 0 else float(NF.g0(0.0))
        tmax = max((90 / hfun(x / 50.0)) ** (2 / 3) * 2 if x > 0 else 50.0, 50.0)
        edges = np.concatenate([[0.0], np.geomspace(1e-6, tmax, 120)])
        out[str(x)] = sum(quad(f, edges[i], edges[i + 1], epsabs=0, epsrel=1e-12, limit=200)[0]
                          for i in range(len(edges) - 1))
    return out


def _b_off(Y, gams):
    from scipy.integrate import quad
    from diag import f81b_d3b as W
    from diag import f68i_d2b_nf as NF
    set_kernel(C5)
    aks = [W.a_k(k, Y) for k in range(6)]
    A = lambda c: sum(a * c ** k for k, a in enumerate(aks))
    out = []
    for gm in gams:
        f = lambda s: float(F68A.kernel_derivs(s * s)[1]) * A(gm * s) if s > 0 else 0.0
        e = np.linspace(0, 12, 25)
        J2 = sum(quad(f, a, b, epsabs=0, epsrel=1e-13, limit=200)[0] for a, b in zip(e[:-1], e[1:]))
        pred = -(5.0 / 4.0) * NF.G_mellin(2.5) * aks[4] * gm ** 4
        out.append({"gamma": gm, "J2": J2, "pred": pred})
    G = {"2/3": NF.G_mellin(2.0 / 3.0), "2": NF.G_mellin(2.0), "5/2": NF.G_mellin(2.5)}
    F3 = W.a_k(3, 1.0) * 0.5 ** 10
    F4 = W.a_k(4, 1.0) * 0.5 ** 12
    return {"off": out, "G": G, "F3": F3, "F4": F4}


def _b_dispatch(kind, args):
    return {"ring": _b_ring, "off": _b_off}[kind](*args)


def part_B(p, ctx):
    t0 = time.time()
    xs = [float(x) for x in p["x_B"]]
    rj, off = parallel_map(_b_dispatch, [("ring", (xs,)), ("off", (float(p["Y_off"]), [float(g) for g in p["gam_B"]]))],
                           ctx.workers, ctx.progress, lambda i, r_, d, n_: f"[F8.1b B] task {d}/{n_}")
    set_kernel(BD)
    G = off["G"]
    lines = ["F8.1b part B-C5 (reported, kernel C5 = (-2, 28, -82, 88, -32)); decision 77"]
    lines.append(f"  G(2/3) {G['2/3']:+.6e}  G(2) {G['2']:+.1e}  G(5/2) {G['5/2']:+.6e}")
    lines.append("  near alignment, ring model (s_l 1/2): " + "; ".join(
        f"x {x:g}: j {rj[str(x)]:+.4e}, x^3 j {x ** 3 * rj[str(x)]:+.3e}" for x in xs))
    for o in off["off"]:
        lines.append(f"  off the caustic (Y {p['Y_off']:g}), gamma {o['gamma']:g}: J2 {o['J2']:+.8e} vs "
                     f"-(5/4) G(5/2) a_4 gamma^4 {o['pred']:+.8e}: ratio {o['J2'] / o['pred']:.5f}")
    l2 = math.sqrt(math.pi / 24.0)
    coef = (5.0 / 4.0) * G["5/2"] * off["F4"] / off["F3"] / (2.0 * l2)
    lines.append(f"  J_C5/J_BD off the caustic = (5/4) G_C5(5/2) (F4/F3) (l_k/b)^2/(2 l2) = {coef:+.4f} (l_k/b)^2 "
                 f"(F3 {off['F3']:.4e}, F4 {off['F4']:.4e}, s_l 1/2)")
    lp, r = float(p["l_planck"]), float(p["r_lab"])
    Teff = float(p["Teff_over_D"]) * float(p["D_earth"])
    bd_lab = 458.4 * float(p["c5_F68e3"]) * lp ** 2 * Teff ** 5 / r ** 7
    c5_lab = bd_lab * abs(coef) * (lp / r) ** 2
    lines.append(f"  laboratory at {r:g} m, Planck l_k, Earth's cap T_eff {Teff:.3e} m (f81b_dev sections 22-23): "
                 f"BD estimate 458.4 c5 l_k^2 T_eff^5/r^7 = {bd_lab:.2e}; times |J_C5/J_BD| at b = r: {c5_lab:.1e} "
                 "(order of magnitude; the C5 age dependence is not re-derived here)")
    lines.append(f"cost: {time.time() - t0:.0f} s")
    return Result("RECORDED", lines, {"ring": rj, **off, "coef": coef, "lab_bd": bd_lab, "lab_c5": c5_lab})


# ============================================================================ run

def run(p, ctx):
    fn = {"A": part_A, "control": part_control, "B": part_B}[ctx.part]
    try:
        return fn(p, ctx)
    finally:
        set_kernel(BD)
