"""
F6.13 -- hypothesis H6: a kernel with G(2) = 0 keeps Einstein-Hilbert and removes the tau^6 age terms
=======================================================================================================

Card docs/H6_card_draft.md (draft 2, FROZEN 13 Dec 2026, author_decisions 72-75). Development:
docs/derivations/age_T_review.md sections 4-10; diag/kern_c5.py, kern_c5_mo.py, kern_c5_lens.py, kern_c5_beta.py,
kern_c5_ct.py, h6_s4.py.

The kernel
----------
g(w) = e^{-w} sum_i C_i w^i/i!, G(z) = sum_i C_i Gamma(i+z)/i!. BD in 3+1: C = (-1, 9, -16, 8), G(1/2) = G(1) =
G(3/2) = 0, G(2) = 1. C5 = (-2, 28, -82, 88, -32): G(1/2) = G(1) = G(3/2) = G(2) = 0, scale fixed by annihilating a
constant field (J0 = 0 of F6.8a). In the BD operator normalisation a_4 the Einstein-Hilbert value of every K with C5 is
1/2; all K readings below are therefore judged as 2K (card section 1); beta and the age ratios are free of it.

How the kernel is set (no frozen file changes)
----------------------------------------------
The frozen codes read the kernel from the dict F6_08a.BD_COEFFS (diag/f68i_d2b_nf imports the same dict object). This
file sets BD_COEFFS[4] IN PLACE:
- parts kernel, conformal, beta, lens: in every task of their own (works under any process start method);
- parts mixed and optical: they call the frozen run() of F6.8b2 / F6.8c2 with the module-level name parallel_map of
  that module routed (for the duration of the call) through _kernel_map, which sets the kernel inside every task
  (fork and spawn alike; the frozen files are not changed). A probe task sent the same way, with BD set in the main
  process, checks that the tasks see C5, otherwise the part is INSTRUMENT_FAILED.

Parts (card section 2; one verdict per part, the verdict of H6 is assembled from all six, card section 4)
--------------------------------------------------------------------------------------------------------
kernel     K1: the four moments of C5 vanish to tol_mom; the solution of the four moment conditions with C0 = -2 is
              integer to tol_int. K2: the null row J0/J of F6.8a at k 0.1, T 80 with C5, |J0/J| <= tol_null.
              PASSED if K1 and K2 hold, else INSTRUMENT_FAILED (part K is the instrument I1 of the card).
conformal  S1: F6.8a rows at k 0.2, 0.1, 0.05, 0.025, T = n/k, n = 8 and 16; M1: fit K = K0 - k^2 (c1 ln(1/k) + c0)
              at n = 8, |2 K0 - 1| <= tol_M1; M2: c_T(0.1) of age_coefficient_asymptotic <= tol_M2.
              I2: with BD, the row k 0.1, T 80 against the F6.8a record (0.8912782460317205) to 1e-6.
mixed      S2: the F6.8b2 run with C5 (its own params); M1 on K0_ab; I3: the instruments of F6.8b2 (its status is not
              INSTRUMENT_FAILED); I2: with BD, mixed_row(0.1, 80) K_hat_ab against its record (0.8887727875872902).
optical    S3: the F6.8c2 run with C5; M1 on K0_bb at n = 8; I3: the instruments I1a, I1b, I2, I3, I4 of F6.8c2 from
              its data with its tolerances, I5 read in the C5 normalisation |2 K0_conf - 1| <= tol_method (card
              section 1); I2: with BD, optical_row(0.12, 8/0.12) K_hat_bb against its record (0.7955065700088385) to
              tol_I2_opt = 1e-5 (card draft 2: the optical row carries 3-5e-6 rounding noise).
beta       S4: the five F6.12 rows (k 0.045 ... 0.12, n 4), beta(k) = 1 + D21/(3 D20), F6.12 fit beta0; M3:
              |beta0 - 1| <= tol_M3; I2: with BD, D20 and D21 at k 0.12 against the F6.12 main record to 1e-6;
              I3: the rows at k 0.12 with mult 2, |d beta| <= tol_level_beta. Every direction cached under a key with
              the kernel (results/F6_order_dynamics/F6.13/cache); an interrupted part continues. Runs on the author's
              PC (~70 CPU-h + level + control).
lens       S5: F8.1b point-lens tools with C5; M4: the ring-model tail |x^2 j(3000)| <= 1e-2 |K_BD| (no x^-2 tail),
              and off the caustic the BD integral of the order-M^2 series at gamma 1e-2 against
              -(5/4) G(5/2) a_4 gamma^4 within 1 +- tol_M4. I2: with BD, the development record of kern_c5_lens
              (ring j at x 0.3, 1, 10; the off-caustic J2 at gamma 3e-3) and F(1/2) = a_3 Y^10/1024 with
              a_3 Y^10 = 0.792580284198, to 1e-6.

Per part: INSTRUMENT_FAILED if an instrument fails; PASSED if its metrics hold; FAILED if M1 or M3 is outside twice
its band or M2 exceeds ten times its bound; UNDECIDED otherwise (M4 has no FAILED clause in the card).
H6 PASSED needs all six parts PASSED.
"""

from __future__ import annotations

import functools
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np

from core import provenance
from core.stats.parallel import parallel_map
from core.testing import Result
from phases.F6_order_dynamics import F6_08a_bd_action_conformal as F68A

BD = (-1.0, 9.0, -16.0, 8.0)
C5 = (-2.0, 28.0, -82.0, 88.0, -32.0)

TEST = {
    "id": "F6.13",
    "phase": "F6",
    "title": "H6: a kernel with G(2) = 0 keeps Einstein-Hilbert and removes the tau^6 age terms",
    "theory_part": "the smeared BD kernel of the action of the order (number of layers); age terms of all sectors",
    "question": "Does the minimal five-layer kernel C5 (G(1/2) = G(1) = G(3/2) = G(2) = 0) give the Einstein-Hilbert "
                "stiffness in the conformal, mixed and optical sectors, beta -> 1 in F6.12, and no tau^6 age term in "
                "the conformal sector or for a point mass?",
    "method": "the frozen codes of F6.8a, F6.8b2, F6.8c2, F6.12 and the F8.1b development tools, with the kernel "
              "table set to C5 in place (no frozen file changed); one part per sector (card H6 draft 2)",
    "prediction": "H6: 2K0 -> 1 in every sector, beta0 = 1, no tau^6 age term (c_T at the G(5/2) level, k^5 law; point "
                  "lens with no x^-2 tail and a gamma^4 first survivor off the caustic)",
    "criterion": "per part: INSTRUMENT_FAILED if an instrument fails; PASSED if M1 |2K0 - 1| <= 0.01 (S1-S3), M2 "
                 "c_T(0.1) <= 1e-3 (S1), M3 |beta0 - 1| <= 0.01 (S4), M4 (S5) hold; FAILED if M1 or M3 > twice the "
                 "band or M2 > 1e-2; else UNDECIDED. H6 PASSED if all six parts PASSED",
    "null_model": "the BD kernel itself (I2 rows): the same code with C = BD reproduces the BD records",
    "level": "chain",
    "meters": [],
    "depends_on": ["F6.8a", "F6.8b2", "F6.8c2", "F6.12"],
    "params": {
        "C": list(C5), "C_bd": list(BD), "tol_I2": 1e-6,
        # kernel
        "tol_mom": 1e-12, "tol_int": 1e-8, "k_null": 0.1, "T_null": 80.0, "tol_null": 1e-5,
        # conformal
        "ks_conf": [0.2, 0.1, 0.05, 0.025], "n_conf": [8.0, 16.0], "n_fit": 8.0, "k_cT": 0.1,
        "ref_conf": [0.1, 80.0, 0.8912782460317205],
        "tol_M1": 0.01, "tol_M2": 1e-3,
        # mixed / optical
        "ref_mixed": [0.1, 80.0, 0.8887727875872902],
        "ref_opt": [0.12, 8.0, 0.7955065700088385], "tol_I2_opt": 1e-5,
        "i5_scale": 2.0,
        # beta
        "ks_beta": [0.045, 0.06, 0.08, 0.10, 0.12], "n_beta": 4.0, "k_level": 0.12, "mult_level": 2.0,
        "ref_beta": [0.12, -1.879107e-03, 4.564577e-04], "tol_level_beta": 2.5e-4, "tol_M3": 0.01,
        "n_s": 16, "s_top": 12.0, "quad": [4, 12, 0.5, 8], "hfd": 0.05, "nth": 8, "cache": True,
        # lens
        "x_tail": 3000.0, "K_bd": -4.870e-4, "tail_frac": 1e-2, "gamma_M4": 1e-2, "Y": 4.0, "tol_M4": 0.03,
        "ref_ring_bd": [[0.3, 8.311866e-03], [1.0, -2.776958e-03], [10.0, -6.228024e-06]],
        "ref_J2_bd": [3e-3, -2.04349039e-14], "a3Y10": 0.792580284198,
    },
    "parts": {"kernel": {}, "conformal": {}, "mixed": {}, "optical": {}, "beta": {}, "lens": {}},
    "quick": {"ks_conf": [0.2, 0.1], "n_conf": [8.0], "ks_beta": [0.5], "n_s": 2, "cache": False,
              "k_level": 0.5, "ref_beta": [0.5, -1.0, 1.0], "x_tail": 100.0},
    "estimate": "kernel ~2 min; conformal ~0.5 h; lens ~0.3 h; mixed, optical ~1-2 h wall each with 4-10 processes "
                "(the F6.8b2/F6.8c2 runs plus one BD row); beta ~70 CPU-h + level 2 at k 0.12 + BD control row "
                "(author's PC; cached)",
}


# ============================================================================ kernel helpers

def set_kernel(C):
    """In place: F6.8a and f68i_d2b_nf hold the same dict object."""
    F68A.BD_COEFFS[4] = tuple(float(c) for c in C)


def G(C, z):
    return sum(c / math.factorial(i) * math.gamma(i + z) for i, c in enumerate(C))


def _probe_inherited():
    return list(F68A.BD_COEFFS[4])


def _with_kernel(C, fn, args):
    """Worker task: set the kernel table, then run the source task (no reliance on inherited state)."""
    set_kernel(C)
    return fn(*args)


def _kernel_map(C, fn, arg_list, workers, progress, label):
    """parallel_map of the frozen source runs with the kernel C set inside every task (fork and spawn alike)."""
    return parallel_map(_with_kernel, [(list(C), fn, tuple(a)) for a in arg_list], workers, progress, label)


def _run_source(S, sp, ctx, C):
    """S.run with its module-level parallel_map routed through _kernel_map; the frozen file is not changed."""
    orig = S.parallel_map
    S.parallel_map = functools.partial(_kernel_map, list(C))
    try:
        set_kernel(C)
        return S.run(sp, ctx)
    finally:
        S.parallel_map = orig


def _status(inst_ok, passed, failed):
    if not inst_ok:
        return "INSTRUMENT_FAILED"
    if passed:
        return "PASSED"
    if failed:
        return "FAILED"
    return "UNDECIDED"


def _rel(a, b):
    return abs(a - b) / abs(b)


# ============================================================================ part kernel

def part_kernel(p, ctx):
    C = [float(c) for c in p["C"]]
    lines = [f"kernel C = {tuple(C)}"]
    moms = {z: G(C, z) for z in (0.5, 1.0, 1.5, 2.0)}
    k1a = all(abs(v) <= float(p["tol_mom"]) for v in moms.values())
    A = np.array([[math.gamma(i + z) / math.factorial(i) for i in range(1, 5)] for z in (0.5, 1, 1.5, 2)])
    b = -C[0] * np.array([math.gamma(z) for z in (0.5, 1, 1.5, 2)])
    sol = [C[0]] + list(np.linalg.solve(A, b))
    dev = max(abs(s - round(s)) for s in sol)
    k1b = dev <= float(p["tol_int"]) and all(round(s) == c for s, c in zip(sol, C))
    lines.append("  K1 moments G(1/2), G(1), G(3/2), G(2): " + ", ".join(f"{v:+.1e}" for v in moms.values())
                 + f" (tol {p['tol_mom']:g}); G(5/2) {G(C, 2.5):+.6f}, G(2/3) {G(C, 2 / 3):+.6f}")
    lines.append(f"  K1 solution of the moment conditions with C0 = {C[0]:g}: "
                 + ", ".join(f"{s:+.10f}" for s in sol) + f"; max distance to integers {dev:.1e} (tol {p['tol_int']:g})")
    r = _conf_row(C, float(p["k_null"]), float(p["T_null"]))
    ratio = r["J0"] / r["J"]
    k2 = abs(ratio) <= float(p["tol_null"])
    lines.append(f"  K2 null row of F6.8a at k {p['k_null']:g}, T {p['T_null']:g}: J0 {r['J0']:+.3e}, J {r['J']:+.6e}, "
                 f"J0/J {ratio:+.1e} (tol {p['tol_null']:g})")
    ok = k1a and k1b and k2
    lines.append("  part kernel is the instrument I1 of the card: " + ("OK" if ok else "FAILS"))
    return Result("PASSED" if ok else "INSTRUMENT_FAILED", lines,
                  {"moments": {str(z): v for z, v in moms.items()}, "solution": sol, "K2": {**r, "ratio": ratio},
                   "G52": G(C, 2.5), "G23": G(C, 2 / 3)})


# ============================================================================ part conformal

def _conf_row(C, k, T):
    set_kernel(C)
    r = F68A.plane_wave_row(k, T)
    return {"k": k, "T": T, "Khat": float(r["Khat"]), "J": float(r["J"]), "J0": float(r["J0"])}


def _conf_cT(C, k):
    set_kernel(C)
    return float(F68A.age_coefficient_asymptotic(k))


def _kfit(ks, K):
    k = np.asarray(ks, float)
    A = np.c_[np.ones_like(k), -k ** 2 * np.log(1.0 / k), -k ** 2]
    c, *_ = np.linalg.lstsq(A, np.asarray(K, float), rcond=None)
    res = float(np.max(np.abs(np.asarray(K, float) - A @ c))) if len(k) > 3 else 0.0
    return float(c[0]), float(c[1]), float(c[2]), res


def part_conformal(p, ctx):
    t0 = time.time()
    C, Cb = [float(c) for c in p["C"]], [float(c) for c in p["C_bd"]]
    ks, ns = [float(k) for k in p["ks_conf"]], [float(n) for n in p["n_conf"]]
    kr, Tr, Kr = p["ref_conf"]
    jobs = [(C, k, n / k) for n in ns for k in ks] + [(Cb, float(kr), float(Tr))]
    res = parallel_map(_conf_row, jobs, ctx.workers, ctx.progress,
                       lambda i, r_, d, n: f"[F6.13 conformal] row {d}/{n} ({time.time() - t0:.0f} s)")
    cT = _conf_cT(C, float(p["k_cT"]))
    rows, bd = res[:-1], res[-1]
    lines = ["conformal sector (F6.8a rows), kernel C5; K in the a_4 normalisation (Einstein-Hilbert 1/2)"]
    d2 = _rel(bd["Khat"], float(Kr))
    ok2 = d2 <= float(p["tol_I2"])
    lines.append(f"  I2 BD row k {kr:g}, T {Tr:g}: K_hat {bd['Khat']:.16f} vs record {Kr:.16f}, rel {d2:.1e} "
                 f"(tol {p['tol_I2']:g})")
    tab = {(r_["k"], round(r_["k"] * r_["T"], 9)): r_ for r_ in rows}
    lines.append("  k       n    T        K_hat        2 K_hat     null J0/J")
    for (k, n), r_ in sorted(tab.items(), key=lambda kv: (kv[0][1], -kv[0][0])):
        lines.append(f"  {k:<7g} {n:<4g} {r_['T']:<8g} {r_['Khat']:.8f}   {2 * r_['Khat']:.6f}    "
                     f"{r_['J0'] / r_['J']:+.1e}")
    nf = float(p["n_fit"])
    kk = [k for k in ks if (k, nf) in tab]
    fit = _kfit(kk, [tab[(k, nf)]["Khat"] for k in kk]) if len(kk) >= 3 else None
    m1 = m1f = None
    if fit is not None:
        dev = abs(2 * fit[0] - 1.0)
        m1, m1f = dev <= float(p["tol_M1"]), dev > 2 * float(p["tol_M1"])
        lines.append(f"  M1 fit at n = {nf:g} over k {kk}: K0 {fit[0]:.6f}, 2 K0 {2 * fit[0]:.6f} (|2K0 - 1| "
                     f"{dev:.1e}, band {p['tol_M1']:g}); c1 {fit[1]:+.4f}, c0 {fit[2]:+.4f}, max res {fit[3]:.1e}")
    else:
        lines.append("  M1 not evaluated (fewer than three wavenumbers: quick run)")
    m2, m2f = abs(cT) <= float(p["tol_M2"]), abs(cT) > 10 * float(p["tol_M2"])
    lines.append(f"  M2 c_T(k {p['k_cT']:g}) = {cT:+.4e} (bound {p['tol_M2']:g}; BD 0.1017)")
    ages = []
    for k in ks:
        if len(ns) >= 2 and (k, ns[0]) in tab and (k, ns[1]) in tab:
            dK = tab[(k, ns[1])]["Khat"] - tab[(k, ns[0])]["Khat"]
            ages.append({"k": k, "dK": dK})
            lines.append(f"  reported: k {k:g}: K(n {ns[1]:g}) - K(n {ns[0]:g}) = {dK:+.3e}")
    passed = bool(m1) and m2
    failed = bool(m1f) or m2f
    status = _status(ok2, passed, failed) if fit is not None else ("INSTRUMENT_FAILED" if not ok2 else "UNDECIDED")
    lines.append(f"cost: {time.time() - t0:.0f} s")
    return Result(status, lines, {"rows": rows, "bd_row": bd, "fit": fit, "cT": cT, "ages": ages,
                                  "instrument": {"I2": ok2}})


# ============================================================================ parts mixed and optical

def _probe_workers(C, ctx):
    """The tasks of the source runs see C through _kernel_map even with BD set in the main process."""
    set_kernel(BD)
    got = _kernel_map(C, _probe_inherited, [()] * max(2, min(ctx.workers, 4)), ctx.workers, lambda m: None,
                      lambda i, r_, d, n: "")
    set_kernel(C)
    return all([float(x) for x in g] == [float(c) for c in C] for g in got)


def _source_params(test):
    p = dict(test["params"])
    for part in (test.get("parts") or {}).values():
        p.update(part)
    return p


def part_mixed(p, ctx):
    from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S
    t0 = time.time()
    C, Cb = [float(c) for c in p["C"]], [float(c) for c in p["C_bd"]]
    kr, Tr, Kr = p["ref_mixed"]
    set_kernel(Cb)
    rb = S.mixed_row(float(kr), float(Tr))
    d2 = _rel(float(rb["Kab"]), float(Kr))
    ok2 = d2 <= float(p["tol_I2"])
    lines = ["mixed sector: the frozen F6.8b2 run with C5; K in the a_4 normalisation (Einstein-Hilbert 1/2)",
             f"  I2 BD mixed_row k {kr:g}, T {Tr:g}: K_hat_ab {float(rb['Kab']):.16f} vs record {Kr:.16f}, rel {d2:.1e} "
             f"(tol {p['tol_I2']:g})"]
    okp = _probe_workers(C, ctx)
    lines.append(f"  worker probe: the tasks of the source run see C5 (kernel set in each task): {okp}")
    if not okp:
        return Result("INSTRUMENT_FAILED", lines + ["  the tasks of the frozen run do not see C5"],
                      {"instrument": {"I2": ok2, "probe": False}})
    sp = _source_params(S.TEST)
    if ctx.quick:
        sp.update(S.TEST["quick"])
    res = _run_source(S, sp, ctx, C)
    set_kernel(C)
    lines += ["  --- F6.8b2 run with C5 (its own criterion on Delta is not used here) ---"] + \
             ["  | " + ln for ln in res.lines] + ["  ---"]
    ok3 = res.status != "INSTRUMENT_FAILED"
    lines.append(f"  I3 instruments of F6.8b2 with C5: {'OK' if ok3 else 'FAIL'} (its status {res.status})")
    fit = res.data.get("fit") or {}
    m1 = m1f = None
    if "K0_ab" in fit:
        dev = abs(2 * fit["K0_ab"] - 1.0)
        m1, m1f = dev <= float(p["tol_M1"]), dev > 2 * float(p["tol_M1"])
        lines.append(f"  M1 K0_ab {fit['K0_ab']:.6f}, 2 K0_ab {2 * fit['K0_ab']:.6f} (|2K0 - 1| {dev:.1e}, band "
                     f"{p['tol_M1']:g})")
    else:
        lines.append("  M1 not evaluated (no fit: quick run)")
    for k, v in sorted(res.data.get("per_k", {}).items(), key=lambda kv: float(kv[0])):
        lines.append(f"  reported: k {float(k):g}: age slope c_T,ab {v['cT_ab']:+.3e}, c_T {v['cT']:+.3e}")
    status = _status(ok2 and ok3, bool(m1), bool(m1f)) if m1 is not None else (
        "INSTRUMENT_FAILED" if not (ok2 and ok3) else "UNDECIDED")
    lines.append(f"cost: {time.time() - t0:.0f} s")
    return Result(status, lines, {"bd_row": {k: (float(v) if isinstance(v, (int, float, np.floating)) else None)
                                             for k, v in rb.items() if k in ("k", "T", "Kab", "Kc")},
                                  "source_status": res.status, "source": res.data, "instrument": {"I2": ok2, "I3": ok3}})


def _c2_instruments(sp, data, i5_scale):
    """The instruments of F6.8c2 recomputed from its data with its tolerances; I5 in the C5 normalisation."""
    from phases.F6_order_dynamics.F6_08a_bd_action_conformal import _A4
    ks = [float(k) for k in sp["ks"]]
    ns = [float(n) for n in sp["n_kT"]]
    out = {"I1a": all(c_["rel"] <= float(sp["tol_t2"]) for c_ in data["t2"])}
    g = data["geom"]
    out["I1b"] = g["rel_gam"] <= float(sp["tol_geom"]) and g["unif"] <= float(sp["tol_unif"])
    rows = data["rows"]

    def k_ref(Tn):
        cand = [k for k in ks if min(n / k for n in ns) <= Tn * (1 + 1e-9)]
        return min(cand) if cand else max(ks)
    out["I3"] = max(abs(n_["J_bb"]) * _A4 / k_ref(n_["T"]) ** 2 for n_ in data["nulls"]) <= float(sp["tol_null"])
    ok4 = True
    for r2 in data["level2"]:
        r1 = next((r_ for r_ in rows if abs(r_["k"] - r2["k"]) < 1e-12 and abs(r_["T"] - r2["T"]) < 1e-9), None)
        if r1 is not None:
            ok4 &= abs(r2["Kbb"] - r1["Kbb"]) <= float(sp["tol_level"])
    out["I4"] = ok4
    jn = f"{float(sp['judge_n'])}"
    fits = data["fits"]
    if jn in fits and len(ks) >= 4:
        out["I5"] = abs(i5_scale * fits[jn]["conf"][0] - 1.0) <= float(sp["tol_method"])
        out["K0_conf"] = fits[jn]["conf"][0]
    else:
        out["I5"] = True
    return out


def part_optical(p, ctx):
    from phases.F6_order_dynamics import F6_08c2_bd_action_optical_fixed_kT as S
    from phases.F6_order_dynamics.F6_08c_bd_action_optical import optical_row
    t0 = time.time()
    C, Cb = [float(c) for c in p["C"]], [float(c) for c in p["C_bd"]]
    kr, nr, Kr = p["ref_opt"]
    set_kernel(Cb)
    rb = optical_row(float(kr), float(nr) / float(kr))
    d2 = _rel(float(rb["Kbb"]), float(Kr))
    ok2 = d2 <= float(p["tol_I2_opt"])
    lines = ["optical sector: the frozen F6.8c2 run with C5; K in the a_4 normalisation (Einstein-Hilbert 1/2)",
             f"  I2 BD optical_row k {kr:g}, n {nr:g}: K_hat_bb {float(rb['Kbb']):.16f} vs record {Kr:.16f}, "
             f"rel {d2:.1e} (tol {p['tol_I2_opt']:g})"]
    okp = _probe_workers(C, ctx)
    lines.append(f"  worker probe: the tasks of the source run see C5 (kernel set in each task): {okp}")
    if not okp:
        return Result("INSTRUMENT_FAILED", lines + ["  the tasks of the frozen run do not see C5"],
                      {"instrument": {"I2": ok2, "probe": False}})
    sp = _source_params(S.TEST)
    if ctx.quick:
        sp.update(S.TEST["quick"])
    res = _run_source(S, sp, ctx, C)
    set_kernel(C)
    lines += ["  --- F6.8c2 run with C5 (its status and its I5 assume Einstein-Hilbert 1; not used here) ---"] + \
             ["  | " + ln for ln in res.lines] + ["  ---"]
    inst = _c2_instruments(sp, res.data, float(p["i5_scale"]))
    ok3 = all(v for k, v in inst.items() if k.startswith("I"))
    lines.append("  I3 instruments of F6.8c2 with C5: " + ", ".join(f"{k} {'OK' if v else 'FAIL'}" for k, v in inst.items()
                                                                if k.startswith("I"))
                 + (f" (I5: {p['i5_scale']:g} K0_conf = {float(p['i5_scale']) * inst['K0_conf']:.5f})"
                    if "K0_conf" in inst else ""))
    jn = f"{float(sp['judge_n'])}"
    m1 = m1f = None
    fits = res.data.get("fits", {})
    if jn in fits and len(sp["ks"]) >= 4:
        k0 = fits[jn]["bb"][0]
        dev = abs(2 * k0 - 1.0)
        m1, m1f = dev <= float(p["tol_M1"]), dev > 2 * float(p["tol_M1"])
        lines.append(f"  M1 K0_bb (n = {float(sp['judge_n']):g}) {k0:.6f}, 2 K0_bb {2 * k0:.6f} (|2K0 - 1| {dev:.1e}, "
                     f"band {p['tol_M1']:g})")
    else:
        lines.append("  M1 not evaluated (fewer than four wavenumbers: quick run)")
    status = _status(ok2 and ok3, bool(m1), bool(m1f)) if m1 is not None else (
        "INSTRUMENT_FAILED" if not (ok2 and ok3) else "UNDECIDED")
    lines.append(f"cost: {time.time() - t0:.0f} s")
    return Result(status, lines, {"bd_row": {k: float(rb[k]) for k in ("k", "T", "Kbb", "Kc") if k in rb},
                                  "source_status": res.status, "source": res.data,
                                  "instrument": {"I2": ok2, **{k: v for k, v in inst.items() if k.startswith("I")}}})


# ============================================================================ part beta

_FILE = Path(__file__).resolve()
_CACHE = _FILE.parents[2] / "results" / "F6_order_dynamics" / "F6.13" / "cache"


def _beta_key(args):
    from phases.F6_order_dynamics import F6_12_beta_cubic as B
    code = {"B": provenance.sha256_file(Path(B.__file__)), "B3": provenance.sha256_file(Path(B.B3.__file__)),
            "B2": provenance.sha256_file(Path(B.B2.__file__)), "F68A": provenance.sha256_file(Path(F68A.__file__))}
    return hashlib.sha256(json.dumps({"args": args, "code": code}, sort_keys=True, default=str).encode()).hexdigest()[:32]


def _beta_task(C, use_cache, *args):
    """One direction of one F6.12 row with kernel C; cached under a key that holds C and the hashes of the code."""
    from phases.F6_order_dynamics import F6_12_beta_cubic as B
    path = _CACHE / f"{_beta_key([list(C)] + list(args))}.json" if use_cache else None
    if path is not None and path.exists():
        try:
            return np.asarray(json.loads(path.read_text()))
        except (OSError, ValueError):
            pass
    set_kernel(C)
    out = np.asarray(B._dir_task(*args))
    if path is not None:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(out.tolist()))
        tmp.replace(path)
    return out


def part_beta(p, ctx):
    from phases.F6_order_dynamics import F6_12_beta_cubic as B
    t0 = time.time()
    C, Cb = [float(c) for c in p["C"]], [float(c) for c in p["C_bd"]]
    use_cache = bool(p.get("cache", True)) and not ctx.quick
    nb = float(p["n_beta"])
    common = (int(p["nth"]), int(p["n_s"]), float(p["s_top"]), tuple(p["quad"]), float(p["hfd"]))
    tmin = (float(p["s_top"]) / F68A._L2) ** 0.5
    rows = []

    def add_pair(tag, Ck, k, mult):
        T = nb / k
        if T < tmin:
            raise ValueError(f"k {k}: T = {T:.3g} below tau(s_top) = {tmin:.3g}")
        cos, wa = B._row_dirs(k, T, mult)
        for order, amps in ((2, ((1.0, 0.0),)), (3, ((1.0, 1.0),))):
            rows.append({"tag": (tag, k, order), "C": Ck, "k": k, "T": T, "mult": mult, "amps": amps,
                         "order": order, "nth": common[0], "pdens": 1.0, "cos": cos, "wa": wa})

    ks = [float(k) for k in p["ks_beta"]]
    kl = float(p["k_level"])
    kref = float(p["ref_beta"][0])
    for k in ks:
        add_pair("C5", C, k, 1.0)
    add_pair("C5L2", C, kl, float(p["mult_level"]))
    add_pair("BD", Cb, kref, 1.0)
    jobs, owner = [], []
    for ir, r in enumerate(rows):
        for CO in r["cos"]:
            jobs.append((r["C"], use_cache, r["k"], r["T"], float(CO), r["amps"], r["order"], 1.0, r["pdens"],
                         r["mult"], r["nth"]) + common[1:])
            owner.append(ir)
    order_idx = sorted(range(len(jobs)), key=lambda i: -(rows[owner[i]]["T"] * rows[owner[i]]["mult"]
                                                          * (1.6 if rows[owner[i]]["order"] == 3 else 1.0)))
    res_sorted = parallel_map(_beta_task, [jobs[i] for i in order_idx], ctx.workers, ctx.progress,
                              lambda i, r_, d, n: f"[F6.13 beta] task {d}/{n} ({time.time() - t0:.0f} s)")
    res = [None] * len(jobs)
    for pos, i in enumerate(order_idx):
        res[i] = res_sorted[pos]
    parts = {ir: [] for ir in range(len(rows))}
    for i, ir in enumerate(owner):
        parts[ir].append(res[i])
    Dv = {}
    for ir, r in enumerate(rows):
        D = B._assemble(r, parts[ir])
        Dv[r["tag"]] = float(D[(1.0, 0.0)][2]) if r["order"] == 2 else float(D[(1.0, 1.0)][3])

    def reading(tag, k):
        d20, d21 = Dv[(tag, k, 2)], Dv[(tag, k, 3)]
        return {"k": k, "D20": d20, "D21": d21, "K_dir": -8.0 * d20 / k ** 2, "beta": 1.0 + d21 / (3.0 * d20)}

    lines = [f"F6.12 rows (n = {nb:g}) with C5; beta(k) = 1 + D21/(3 D20); K_hat_dir = -8 D20/k^2 in the a_4 "
             f"normalisation (Einstein-Hilbert 1/2); n_s {common[1]}, quad {list(common[3])}"]
    bd = reading("BD", kref)
    r20, r21 = _rel(bd["D20"], float(p["ref_beta"][1])), _rel(bd["D21"], float(p["ref_beta"][2]))
    ok2 = max(r20, r21) <= float(p["tol_I2"])
    lines.append(f"  I2 BD row k {kref:g}: D20 {bd['D20']:+.9e} (record {p['ref_beta'][1]:+.6e}, rel {r20:.1e}), "
                 f"D21 {bd['D21']:+.9e} (record {p['ref_beta'][2]:+.6e}, rel {r21:.1e}); tol {p['tol_I2']:g}")
    tab = {k: reading("C5", k) for k in ks}
    l2 = reading("C5L2", kl)
    l1 = tab.get(kl) or reading("C5", kl)
    db = abs(l2["beta"] - l1["beta"])
    ok3 = db <= float(p["tol_level_beta"])
    lines.append(f"  I3 level 2 (mult {p['mult_level']:g}) at k {kl:g}: beta - 1 {l1['beta'] - 1:+.6f} / "
                 f"{l2['beta'] - 1:+.6f}, |d beta| {db:.1e} (tol {p['tol_level_beta']:g}); K_dir {l1['K_dir']:.6f} / "
                 f"{l2['K_dir']:.6f}")
    lines.append("  k       T        D20              D21              K_hat_dir   2 K_hat_dir   beta - 1")
    for k in ks:
        r_ = tab[k]
        lines.append(f"  {k:<7g} {nb / k:<8.4g} {r_['D20']:+.9e}  {r_['D21']:+.9e}  {r_['K_dir']:.6f}    "
                     f"{2 * r_['K_dir']:.6f}      {r_['beta'] - 1:+.6f}")
    m3 = m3f = None
    fit = None
    if len(ks) >= 4:
        fit = B._kfit(ks, [tab[k]["beta"] for k in ks])
        dev = abs(fit[0] - 1.0)
        m3, m3f = dev <= float(p["tol_M3"]), dev > 2 * float(p["tol_M3"])
        lines.append(f"  M3 fit beta(k) = beta0 - k^2 (c1 ln(1/k) + c0): beta0 {fit[0]:.6f} (|beta0 - 1| {dev:.1e}, band "
                     f"{p['tol_M3']:g}); c1 {fit[1]:+.4f}, c0 {fit[2]:+.4f}, max res {fit[3]:.1e}")
    else:
        lines.append("  M3 not evaluated (fewer than four wavenumbers: quick run)")
    status = _status(ok2 and ok3, bool(m3), bool(m3f)) if m3 is not None else (
        "INSTRUMENT_FAILED" if not (ok2 and ok3) else "UNDECIDED")
    lines.append(f"cost: {time.time() - t0:.0f} s")
    return Result(status, lines, {"rows": [tab[k] for k in ks], "level": {"L1": l1, "L2": l2}, "bd_row": bd,
                                  "fit": fit, "instrument": {"I2": ok2, "I3": ok3}})


# ============================================================================ part lens

def _j_ring(x, hfun):
    from scipy.integrate import quad
    from diag import f68i_d2b_nf as NF
    f = lambda t: float(NF.g0(t ** 1.5 * hfun(x / t))) if t > 0 else float(NF.g0(0.0))
    tmax = max((90 / hfun(x / 50.0)) ** (2 / 3) * 2 if x > 0 else 50.0, 50.0)
    edges = np.concatenate([[0.0], np.geomspace(1e-6, tmax, 120)])
    return sum(quad(f, edges[i], edges[i + 1], epsabs=0, epsrel=1e-12, limit=200)[0] for i in range(len(edges) - 1))


def _lens_ring(C, xs):
    from diag import f81b_d2c as RING
    set_kernel(C)
    XE, g, Is, H, rho = RING.ring(0.5)
    hfun = lambda z: 8 * math.sqrt(2) / math.pi * Is * RING.psi(g * z)
    return [_j_ring(float(x), hfun) for x in xs]


def _lens_J2(C, kk, gm, Y):
    from scipy.integrate import quad
    from diag import f68i_d2b_nf as NF
    from diag import f81b_d3b as W
    set_kernel(C)
    aks = [W.a_k(k, Y) for k in range(6)]
    A = lambda c: sum(a * c ** k for k, a in enumerate(aks))
    f = lambda s: float(F68A.kernel_derivs(s * s)[1]) * A(gm * s) if s > 0 else 0.0
    e = np.linspace(0, 12, 25)
    J2 = sum(quad(f, a, b, epsabs=0, epsrel=1e-13, limit=200)[0] for a, b in zip(e[:-1], e[1:]))
    pred = -((kk + 1) / 4) * NF.G_mellin((kk + 1) / 2) * aks[kk] * gm ** kk
    return {"J2": J2, "pred": pred}


def part_lens(p, ctx):
    from diag import f81b_d3b as W
    t0 = time.time()
    C, Cb = [float(c) for c in p["C"]], [float(c) for c in p["C_bd"]]
    xs_bd = [float(x) for x, _ in p["ref_ring_bd"]]
    xt = float(p["x_tail"])
    jobs = [("ring", Cb, xs_bd), ("ring", C, [xt / 10, xt]), ("J2", Cb, 3, float(p["ref_J2_bd"][0])),
            ("J2", C, 4, float(p["gamma_M4"]))]
    res = parallel_map(_lens_dispatch, [(j, float(p["Y"])) for j in jobs], ctx.workers, ctx.progress,
                       lambda i, r_, d, n: f"[F6.13 lens] task {d}/{n} ({time.time() - t0:.0f} s)")
    jbd, jc5, J2bd, J2c5 = res
    lines = ["point lens (F8.1b tools: ring model near alignment, order-M^2 series off the caustic), kernel C5"]
    ok2 = True
    for (x, ref), v in zip(p["ref_ring_bd"], jbd):
        r_ = _rel(v, float(ref))
        ok2 &= r_ <= float(p["tol_I2"])
        lines.append(f"  I2 BD ring j({x:g}) {v:+.9e} vs record {ref:+.6e}: rel {r_:.1e}")
    rj = _rel(J2bd["J2"], float(p["ref_J2_bd"][1]))
    ok2 &= rj <= float(p["tol_I2"])
    lines.append(f"  I2 BD off-caustic J2 (gamma {p['ref_J2_bd'][0]:g}) {J2bd['J2']:+.10e} vs record "
                 f"{p['ref_J2_bd'][1]:+.8e}: rel {rj:.1e}")
    F3 = W.a_k(3, 1.0) * 0.5 ** 10
    rF = _rel(F3, float(p["a3Y10"]) / 1024.0)
    ok2 &= rF <= float(p["tol_I2"])
    lines.append(f"  I2 F(1/2) = a_3 (Y = 1) / 2^10 = {F3:.12e} vs a_3 Y^10 / 1024 = {float(p['a3Y10']) / 1024:.12e}: "
                 f"rel {rF:.1e} (tol {p['tol_I2']:g})")
    x2j = xt * xt * jc5[1]
    tail_bound = float(p["tail_frac"]) * abs(float(p["K_bd"]))
    m4a = abs(x2j) <= tail_bound
    lines.append(f"  M4a ring tail with C5: j({xt / 10:g}) {jc5[0]:+.4e} (x^3 j {(xt / 10) ** 3 * jc5[0]:+.3e}), "
                 f"j({xt:g}) {jc5[1]:+.4e} (x^3 j {xt ** 3 * jc5[1]:+.3e}); |x^2 j({xt:g})| {abs(x2j):.2e} vs "
                 f"{p['tail_frac']:g} |K_BD| = {tail_bound:.2e}")
    ratio = J2c5["J2"] / J2c5["pred"]
    m4b = abs(ratio - 1.0) <= float(p["tol_M4"])
    lines.append(f"  M4b off the caustic, C5, gamma {p['gamma_M4']:g}: J2 {J2c5['J2']:+.8e} vs -(5/4) G(5/2) a_4 gamma^4 "
                 f"{J2c5['pred']:+.8e}: ratio {ratio:.5f} (band 1 +- {p['tol_M4']:g})")
    status = _status(ok2, m4a and m4b, False)
    lines.append(f"cost: {time.time() - t0:.0f} s")
    return Result(status, lines, {"ring_bd": jbd, "ring_c5": {str(xt / 10): jc5[0], str(xt): jc5[1]},
                                  "J2_bd": J2bd, "J2_c5": J2c5, "F3": F3, "instrument": {"I2": ok2}})


def _lens_dispatch(job, Y):
    if job[0] == "ring":
        return _lens_ring(job[1], job[2])
    return _lens_J2(job[1], job[2], job[3], Y)


# ============================================================================ run

def run(p, ctx):
    fn = {"kernel": part_kernel, "conformal": part_conformal, "mixed": part_mixed, "optical": part_optical,
          "beta": part_beta, "lens": part_lens}[ctx.part]
    try:
        return fn(p, ctx)
    finally:
        set_kernel(BD)
