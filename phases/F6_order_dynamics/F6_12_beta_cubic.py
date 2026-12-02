"""
F6.12 -- beta of the order: the cubic static action along the exponential metric at n = kT = 4
================================================================================================

NOT FROZEN. Card docs/F6_12_card_draft.md (draft 1, 2 Dec 2026). Development code: diag/ov3_beta2.py (optics and
volumes to third order), diag/ov3_beta3.py (the action to third order, order of integration swapped). Derivation:
docs/derivations/order_variation_OV3.md, sections 10.1-10.7.

What is computed
----------------
The expected smeared BD action (3+1, eps rho = 1, l_k = 1) of the static planar metric
    g = -e^{-2u} dt^2 + e^{2u} dx^2,  u = (b/2) h,  h(z) = 2 Re(c1 e^{ikz} + c2 e^{2ikz}),
read at the age cut T = n/k (the young field of F6.8g), as a power series in b to third order, phase-averaged over 8
phases (c1 = (A/2) e^{i th}, c2 = (C/2) e^{2i th}). D_j(A, C) is the b^j coefficient of the action density.
- D20 = the A^2 coefficient (amplitudes (1, 0), second order); K_hat_dir = -8 D20 / k^2.
- D21 = the A^2 C coefficient (amplitudes (1, 1), third order).
- beta(k) - 1 = D21 / (3 D20) = -kappa3 / (8 K_hat_dir),  kappa3 = 64 D21 / (3 k^2).

Method (OV3 10.7): for each s (Gauss panels of the kernel, geometric panels down to 1e-6, n_s nodes each) the past at
the age cut is the optical ball T_xy(b; r) <= R(s) = sqrt(T^2 - s/l2); its radius is inverted to third order along each
direction and the radial integral gains boundary terms at R. Pair integrand m P_x P_y g_k(w0 (1 + v)) as a series in b,
the interval volumes to third order (T3 of the stratified medium; bulk, surface and delta' terms). Directions: the
angle nodes of F6.8a, cos > 0 doubled (z -> -z symmetry). One task = one direction of one row.

Numerics notes (development, 1-2 Dec):
- n_s = 16 (8 is not enough at small k);
- the node counts of the volume quadrature are fixed per row (adv = 2kT);
- S - 1 = em1 x is passed directly to the point construction (the "sliver digits" of F6.8c): S = 1 + em1 x loses ~4
  digits for long near-null pairs, and the cancelling optical bulk and surface terms amplified that to ~1e-3 in K_hat_dir
  at k 0.06.

Reading (stated before the run): at n = 4, kappa3(k) = kappa30 - k^2 (d1 ln(1/k) + d0) over the five k; beta0 =
1 - kappa30 / 8 (K_hat_dir -> 1).

Instruments (INSTRUMENT_FAILED if any fails)
--------------------------------------------
I1 the conformal cubic (index fixed, density e^{4bh}): K3_c = D3(1, 1) / (4.5 k^2) at the five k, n = 4; fit intercept
   within tol_I1 of 1;
I2 the geometry: T3 against the exact ray (check_t3) and the series volumes of vols_v against vol123 (independent code,
   itself checked against brute-force volumes in development);
I3 the uniform null (k = 0, density e^{3bh}): D1/D0, D2/D0, D3/D0 = 3, 4.5, 4.5 exactly;
I4 the level: rows (0.045, n 4) and (0.12, n 4) at mult 2 (radial and angular nodes): |diff kappa3| <= tol_level;
I5 the quadratic part: K_hat_dir against the F6.8g combination (16 K_ab - 6 K_c - 8 K_bb)/2 at n = 4.

Criterion (proposal): PASSED if |beta0 - 1| <= 0.01; FAILED if > 0.03; UNDECIDED otherwise.
"""

from __future__ import annotations

import math
import time

import numpy as np

from core.stats.parallel import parallel_map
from core.testing import Result
from diag import ov3_beta3 as B3
from diag.ov3_beta2 import Diamond, Medium, check_t3, vol123
from phases.F6_order_dynamics.F6_08a_bd_action_conformal import _A4, angle_nodes

# F6.8g, frozen record results/F6_order_dynamics/F6.8g/20261121T183904Z_main_seed0_86ec1e05 (n = 4): K_bb, K_c, K_ab
F68G_N4 = {0.045: (0.961275, 0.970949, 0.970934), 0.06: (0.936968, 0.952450, 0.952413),
           0.08: (0.897659, 0.922752, 0.922682), 0.10: (0.851748, 0.888100, 0.887991),
           0.12: (0.800174, 0.849175, 0.849022)}

TEST = {
    "id": "F6.12",
    "phase": "F6",
    "title": "beta of the order: the cubic static action along the exponential metric at n = kT = 4",
    "theory_part": "the field equation of the order at second order in the field (OV3 10)",
    "question": "Does the cubic static part of the expected BD action vanish along the exponential metric "
                "(omega, nu) = (-U, 2U) at fixed n = kT = 4 as k l_k -> 0, so that beta = 1 - kappa3/8 = 1?",
    "method": "perturbative third order (OV3 10.7): optical ball at the age cut, radius inverted to third order, "
              "interval volumes with T3; one task per direction; fixed-n fit kappa30 - k^2 (d1 ln(1/k) + d0)",
    "prediction": "beta0 = 1 (BD continuum theorem plus covariance, young field)",
    "criterion": "PASSED if |beta0 - 1| <= 0.01; FAILED if > 0.03; else UNDECIDED; INSTRUMENT_FAILED if I1-I5 fails",
    "null_model": "uniform index (k = 0): the action density is exactly e^{3b h} times the flat one",
    "level": "chain",
    "meters": [],
    "depends_on": ["F6.8a", "F6.8g"],
    "params": {"ks": [0.045, 0.06, 0.08, 0.10, 0.12], "n_judge": 4.0, "n_report": [3.0, 6.0],
               "check": [0.045, 0.12], "conformal": True, "n_s": 16, "s_top": 12.0, "quad": [4, 12, 0.5, 8],
               "hfd": 0.05, "nth": 8, "null_T": 8.0,
               "tol_I1": 2e-3, "tol_t3": 1e-4, "tol_vol": 1e-6, "tol_null": 1e-5, "tol_level": 2e-3,
               "tol_I5": 1e-4, "tol_pass": 0.01, "tol_fail": 0.03},
    "parts": {"main": {}},
    "quick": {"ks": [0.5], "n_report": [], "check": [], "conformal": False, "n_s": 4},
    "estimate": "not stated (author: estimates are not needed)",
}


# ============================================================================ tasks

def _row_dirs(k, T, mult):
    cos, wa = angle_nodes(2.0 * k, T, mult)
    sel = cos > 0
    return cos[sel], 2.0 * wa[sel]


def _dir_task(k, T, CO, amps, order, oind, pdens, mult, nth, n_s, s_top, quad, hfd):
    cs = B3.combos_of(amps, nth)
    return B3.dir_contrib((k, T, CO, cs, order, oind, pdens, mult, n_s, s_top, tuple(quad), hfd, 12, 2.0 * k * T))


def _assemble(row, parts):
    """D (per amplitude pair, orders 0..order) of one row from its direction parts (row_par of ov3_beta3)."""
    cs = B3.combos_of(row["amps"], row["nth"])
    tot = np.zeros((cs.shape[0], row["order"] + 1))
    for i, cc in enumerate(cs):
        hx = 2.0 * float(np.real(cc[0] + cc[1]))
        tot[i] += [(row["pdens"] * hx) ** j / math.factorial(j) for j in range(row["order"] + 1)]
    for w, part in zip(row["wa"], parts):
        tot += w * np.asarray(part)
    D = _A4 * tot.reshape(len(row["amps"]), row["nth"], row["order"] + 1).mean(1)
    return {amp: D[i] for i, amp in enumerate(row["amps"])}


def check_vols(cases=None):
    """vols_v (the volumes of the action code) against vol123 (independent prolate code, brute-force checked):
    max relative difference of V1, V2, V3 over the cases (one phase, x at the origin, y = -L n)."""
    if cases is None:
        cases = [(0.7, 1.0, 0.6, 0.4, (0.6, 0.0, 0.8), 2.0, 1.2), (0.4, -0.8, 1.0, 0.0, (0.0, 0.6, 0.8), 5.0, 0.5),
                 (0.12, 1.0, 1.0, 0.9, (0.8, 0.0, 0.6), 20.0, 1.0)]
    worst = 0.0
    rows = []
    for k, A, C, th, nv, L, tau in cases:
        nv = np.asarray(nv, float) / np.linalg.norm(nv)
        Y = (-L * nv)[None, :]
        cs = np.array([(0.5 * A * np.exp(1j * th), 0.5 * C * np.exp(2j * th))])
        vo = B3.vols_v(k, Y, np.array([tau * tau]), cs, 3, 1.0, 1.0, (8, 24, 1.0, 16))
        med = Medium(k, A, C, th, (0.0, 0.0, 1.0))
        an = vol123(med, Diamond(Y[0], np.zeros(3)), tau * tau, 1.0, nsig=24, nte=96, nph=48, nl=48)
        V0 = float(vo["V0"][0])
        rel = []
        for j in (1, 2, 3):
            a = float(vo["v"][0, j, 0]) * V0
            b = float(an[f"V{j}"])
            rel.append(abs(a - b) / max(abs(b), 1e-300))
        worst = max(worst, max(rel))
        rows.append({"case": (k, A, C, th, L, tau), "rel": rel})
    return worst, rows


def _dispatch(kind, args):
    if kind == "dir":
        return _dir_task(*args)
    if kind == "t3":
        return check_t3()
    if kind == "vol":
        return check_vols()
    raise ValueError(kind)


def _kfit(ks, K):
    """K = K0 - k^2 (c1 ln(1/k) + c0); returns (K0, c1, c0, max |res|)."""
    ks = np.asarray(ks, float)
    A = np.c_[np.ones_like(ks), -ks ** 2 * np.log(1 / ks), -ks ** 2]
    c, *_ = np.linalg.lstsq(A, np.asarray(K, float), rcond=None)
    return float(c[0]), float(c[1]), float(c[2]), float(np.max(np.abs(A @ c - K)))


# ============================================================================ run

def run(p, ctx):
    t0 = time.time()
    ks = [float(k) for k in p["ks"]]
    nj = float(p["n_judge"])
    common = dict(nth=int(p["nth"]), n_s=int(p["n_s"]), s_top=float(p["s_top"]), quad=tuple(p["quad"]),
                  hfd=float(p["hfd"]))
    rows = []

    def add(tag, k, n, amps, order, oind, pdens, mult=1.0, T=None, nth=None):
        T = n / k if T is None else T
        cos, wa = _row_dirs(k, T, mult)
        rows.append({"tag": tag, "k": k, "n": n, "T": T, "amps": amps, "order": order, "oind": oind, "pdens": pdens,
                     "mult": mult, "cos": cos, "wa": wa, "nth": common["nth"] if nth is None else nth})

    for n in [nj] + [float(x) for x in p["n_report"]]:
        for k in ks:
            add(("d2", k, n), k, n, ((1.0, 0.0),), 2, 1.0, 1.0)
            add(("d3", k, n), k, n, ((1.0, 1.0),), 3, 1.0, 1.0)
    for k in [float(x) for x in p["check"]]:
        add(("d2L2", k, nj), k, nj, ((1.0, 0.0),), 2, 1.0, 1.0, mult=2.0)
        add(("d3L2", k, nj), k, nj, ((1.0, 1.0),), 3, 1.0, 1.0, mult=2.0)
    if p["conformal"]:
        for k in ks:
            add(("conf", k, nj), k, nj, ((1.0, 1.0),), 3, 0.0, 4.0)
    add(("null", 0.0, 0.0), 0.0, 0.0, ((1.0, 0.0),), 3, 1.0, 3.0, T=float(p["null_T"]), nth=1)

    jobs, owner = [], []
    for ir, r in enumerate(rows):
        for CO in r["cos"]:
            jobs.append(("dir", (r["k"], r["T"], float(CO), r["amps"], r["order"], r["oind"], r["pdens"], r["mult"],
                                 r["nth"], common["n_s"], common["s_top"], common["quad"], common["hfd"])))
            owner.append(ir)
    # the longest rows first (small k, high n, level 2): better packing on many workers
    order_idx = sorted(range(len(jobs)), key=lambda i: -(rows[owner[i]]["T"] * rows[owner[i]]["mult"]
                                                          * (1.6 if rows[owner[i]]["order"] == 3 else 1.0)))
    jobs_sorted = [jobs[i] for i in order_idx] + [("t3", ()), ("vol", ())]
    res_sorted = parallel_map(_dispatch, jobs_sorted, ctx.workers, ctx.progress,
                              lambda i, r_, d, n: f"[F6.12] task {d}/{n} ({time.time() - t0:.0f}s)")
    res = [None] * len(jobs)
    for pos, i in enumerate(order_idx):
        res[i] = res_sorted[pos]
    t3c, (vol_worst, vol_rows) = res_sorted[-2], res_sorted[-1]
    parts = {ir: [] for ir in range(len(rows))}
    for i, ir in enumerate(owner):
        parts[ir].append(res[i])
    D = {r["tag"]: _assemble(r, parts[ir]) for ir, r in enumerate(rows)}

    lines = ["3+1, eps rho = 1 (l_k = 1); metric -e^{-2u}dt^2 + e^{2u}dx^2, u = (b/2) h, h = A cos kz + C cos 2kz "
             f"(8 phases); age cut T = n/k, judged n = {nj:g}; n_s {common['n_s']}, quad {list(common['quad'])}"]

    # ---------------- readings per row
    tab = {}
    for n in [nj] + [float(x) for x in p["n_report"]]:
        for k in ks:
            d20 = float(D[("d2", k, n)][(1.0, 0.0)][2])
            d21 = float(D[("d3", k, n)][(1.0, 1.0)][3])
            tab[(k, n)] = {"k": k, "n": n, "T": n / k, "D20": d20, "D21": d21, "K_dir": -8.0 * d20 / k ** 2,
                           "beta_m1": d21 / (3.0 * d20), "kappa3": 64.0 * d21 / (3.0 * k ** 2),
                           "D1_A": float(D[("d2", k, n)][(1.0, 0.0)][1])}

    # ---------------- instruments
    inst = {}
    # I1
    if p["conformal"] and len(ks) >= 4:
        K3c = {k: float(D[("conf", k, nj)][(1.0, 1.0)][3]) / (4.5 * k * k) for k in ks}
        f1 = _kfit(ks, [K3c[k] for k in ks])
        inst["I1"] = abs(f1[0] - 1.0) <= float(p["tol_I1"])
        lines.append("  I1 conformal cubic K3_c at n = 4: " + ", ".join(f"{k:g}: {K3c[k]:.6f}" for k in ks)
                     + f"; intercept {f1[0]:.5f} (max res {f1[3]:.1e}; tol {p['tol_I1']:g}) -> "
                     + ("OK" if inst["I1"] else "FAILS"))
    else:
        K3c, inst["I1"] = {}, True
        lines.append("  I1 not evaluated (quick run)")
    # I2
    w3 = max(c_["rel3"] for c_ in t3c)
    inst["I2"] = w3 <= float(p["tol_t3"]) and vol_worst <= float(p["tol_vol"])
    lines.append(f"  I2 T3 against the exact ray: max rel {w3:.1e} (tol {p['tol_t3']:g}); vols_v against vol123: "
                 f"max rel {vol_worst:.1e} (tol {p['tol_vol']:g}) -> {'OK' if inst['I2'] else 'FAILS'}")
    # I3
    Dn = D[("null", 0.0, 0.0)][(1.0, 0.0)]
    rat = [float(Dn[1] / Dn[0]), float(Dn[2] / Dn[0]), float(Dn[3] / Dn[0])]
    dev = max(abs(rat[0] - 3.0) / 3.0, abs(rat[1] - 4.5) / 4.5, abs(rat[2] - 4.5) / 4.5)
    inst["I3"] = dev <= float(p["tol_null"])
    lines.append(f"  I3 uniform null (k = 0, T {p['null_T']:g}): D1/D0 {rat[0]:.7f}, D2/D0 {rat[1]:.7f}, D3/D0 "
                 f"{rat[2]:.7f} (3, 4.5, 4.5); max rel dev {dev:.1e} (tol {p['tol_null']:g}) -> "
                 + ("OK" if inst["I3"] else "FAILS"))
    # I4
    ok4 = True
    for k in [float(x) for x in p["check"]]:
        d20 = float(D[("d2L2", k, nj)][(1.0, 0.0)][2])
        d21 = float(D[("d3L2", k, nj)][(1.0, 1.0)][3])
        k3 = 64.0 * d21 / (3.0 * k ** 2)
        dd = abs(k3 - tab[(k, nj)]["kappa3"])
        ok4 &= dd <= float(p["tol_level"])
        lines.append(f"  I4 k {k:g} n {nj:g}: kappa3 level 1 {tab[(k, nj)]['kappa3']:+.6f}, level 2 {k3:+.6f}, |diff| "
                     f"{dd:.1e}; K_dir level 2 {-8.0 * d20 / k ** 2:.6f} -> {'OK' if dd <= float(p['tol_level']) else 'FAILS'}")
    inst["I4"] = ok4
    # I5
    ok5 = True
    i5 = []
    for k in ks:
        if k in F68G_N4:
            bb, cc, ab = F68G_N4[k]
            ref = (16.0 * ab - 6.0 * cc - 8.0 * bb) / 2.0
            dd = abs(tab[(k, nj)]["K_dir"] - ref)
            ok5 &= dd <= float(p["tol_I5"])
            i5.append(f"{k:g}: {tab[(k, nj)]['K_dir']:.6f} vs {ref:.6f} ({dd:.1e})")
    inst["I5"] = ok5
    lines.append("  I5 K_hat_dir against F6.8g: " + "; ".join(i5) + f" (tol {p['tol_I5']:g}) -> "
                 + ("OK" if ok5 else "FAILS"))

    # ---------------- table and fits
    lines.append("  k       n   T        K_hat_dir   beta - 1     kappa3      D20             D21")
    for (k, n) in sorted(tab, key=lambda kn: (kn[1], kn[0])):
        r_ = tab[(k, n)]
        lines.append(f"  {k:<7g} {n:<3g} {r_['T']:<8.4g} {r_['K_dir']:.6f}    {r_['beta_m1']:+.6f}    "
                     f"{r_['kappa3']:+.6f}   {r_['D20']:+.6e}   {r_['D21']:+.6e}")
    fits = {}
    for n in [nj] + [float(x) for x in p["n_report"]]:
        kk = [k for k in ks if (k, n) in tab]
        if len(kk) >= 4:
            fits[n] = _kfit(kk, [tab[(k, n)]["kappa3"] for k in kk])
            lines.append(f"  fit kappa3 at n = {n:g}: kappa30 {fits[n][0]:+.5f}, d1 {fits[n][1]:.4f}, d0 {fits[n][2]:.4f}, "
                         f"max res {fits[n][3]:.1e}; beta0 = {1.0 - fits[n][0] / 8.0:.5f}")
    beta0 = 1.0 - fits[nj][0] / 8.0 if nj in fits else float("nan")
    if not all(inst.values()):
        status = "INSTRUMENT_FAILED"
    elif math.isnan(beta0):
        status = "UNDECIDED"
    elif abs(beta0 - 1.0) <= float(p["tol_pass"]):
        status = "PASSED"
    elif abs(beta0 - 1.0) > float(p["tol_fail"]):
        status = "FAILED"
    else:
        status = "UNDECIDED"
    lines.append(f"  beta0 at n = {nj:g}: {beta0:.5f} (PASSED |beta0 - 1| <= {p['tol_pass']:g}, FAILED > "
                 f"{p['tol_fail']:g})")
    lines.append(f"cost: {time.time() - t0:.0f} s")
    return Result(status, lines, {
        "rows": [tab[kn] for kn in sorted(tab)], "conformal_K3c": K3c,
        "fits": {f"{n:g}": f for n, f in fits.items()}, "beta0": beta0, "instrument": inst,
        "t3": t3c, "vols": vol_rows, "null_ratios": rat,
        "D": {str(tag): {str(a): list(map(float, v)) for a, v in d.items()} for tag, d in D.items()}})
