"""
F6.13b -- the mixed sector of H6 with an instrument that resolves the largest age
==================================================================================

Card docs/F6_13b_card_draft.md (draft 0, FROZEN 16 Dec 2026, author_decisions 79). Follows F6.13 (decisions 76, 77):
its mixed part S2 failed the instrument I3 because the null of F6.8b2 at T 320 is rounding noise. The source is the
cancellation in the spheroid average Dm = mean[(L/dt) D_xy - broken] (and Qm) near the light cone: float64 gives Dm an
absolute error ~1e-16 L, which AV = 4 dt/tau^2 multiplies (docs/derivations/age_T_review.md sections 11-12;
development diag/h6_mixed_ld.py, diag/out/h6_mixed_ld_20261216.txt).

What is computed (card section 1)
---------------------------------
The frozen run() of F6.8b2 with its own params (k 0.05 ... 0.3, three ages, nulls at T 40 / 160 / 320, level-2 rows),
with the kernel C5 and with the module function _pair_terms of F6.8b2 replaced by _pair_terms_ld (below: the delay
dt = sqrt(RS^2 + s/l2), the spheroid pieces Dm and Qm, AV, beta and gamma in numpy long double; every other formula as
frozen). Both are set INSIDE every task: the module-level name parallel_map of F6.8b2 is routed, for the duration of
the call, through _ld_map, which sets the kernel table and the long-double _pair_terms in the task and then runs the
frozen task (fork and spawn alike; no frozen file is changed). Every task result is cached under a key holding the
kind, the arguments, the kernel and the precision (results/F6_order_dynamics/F6.13b/cache), so an interrupted run
continues. Inside a task, every call of the long-double _pair_terms is cached as well (key: a hash of its arguments,
the kernel and the cache version; cache/calls), so a row longer than one compute slice also continues; a cached call
returns the identical arrays, so the numbers do not depend on where a run was interrupted. long double is 80-bit on
x86-64 Linux; on Windows it is float64, which I1 catches.

Instruments (card section 2; INSTRUMENT_FAILED if any fails)
------------------------------------------------------------
I1  numpy finfo(longdouble).eps <= tol_eps (1e-18); otherwise the run stops before any row.
I2  with BD (and long double) the row k 0.1, T 80 reproduces K_hat_ab 0.8887727875872902 (F6.8b2 record) to tol_I2.
I3  the instruments I1-I4 of F6.8b2 with C5, with their own tolerances (its status is not INSTRUMENT_FAILED).
I4  the null at T 320 changes by at most tol_I4 (30 %) under T -> T (1 + 1e-13): |J(T') - J(T)| <= tol_I4 |J(T)|.
    A worker probe (the tasks see C5 and _pair_terms_ld with BD and float64 set in the main process) belongs to I3's
    premise: if it fails, the run is INSTRUMENT_FAILED.

Metric (card section 3)
-----------------------
M1  |2 K0_ab - 1| <= 0.01 (the F6.8b2 fit K_loc_ab = K0_ab - k^2 (c1 ln(1/k) + c0) over k <= 0.14; K in the a_4
    normalisation, Einstein-Hilbert 1/2). PASSED: instruments pass and M1 holds. FAILED: instruments pass and
    |2K0_ab - 1| > 0.02. UNDECIDED otherwise. Reported: the age slopes c_T,ab, K_ab - K_conf per row, the float64 values
    of the same rows (the F6.13 mixed record).
"""

from __future__ import annotations

import functools
import hashlib
import json
import math
import pickle
import time
from pathlib import Path

import numpy as np

from core.stats.parallel import parallel_map
from core.testing import Result
from phases.F6_order_dynamics import F6_08a_bd_action_conformal as F68A

BD = (-1.0, 9.0, -16.0, 8.0)
C5 = (-2.0, 28.0, -82.0, 88.0, -32.0)
LD = np.longdouble
PI = LD("3.14159265358979323846264338327950288")
CACHE_VERSION = "F6.13b-ld-1"
ROOT = Path(__file__).resolve().parents[2]

TEST = {
    "id": "F6.13b",
    "phase": "F6",
    "title": "the mixed sector of H6 with an instrument that resolves the largest age (long double)",
    "theory_part": "the smeared kernel of the action of the order with five layers (C5); mixed static sector",
    "question": "With the five-layer kernel C5, does the mixed sector carry the Einstein-Hilbert stiffness, "
                "|2K0_ab - 1| <= 0.01, when the spheroid pieces are computed without the rounding loss?",
    "method": "the frozen run of F6.8b2 with C5 and its _pair_terms replaced inside every task by a long-double "
              "version (dt, spheroid pieces Dm and Qm, AV, beta, gamma in 80-bit); rows cached; Linux only",
    "prediction": "H6: 2K0_ab -> 1 (development: 0.99929 on refit, age_T_review section 12)",
    "criterion": "INSTRUMENT_FAILED if I1 (long double eps <= 1e-18), I2 (BD row k 0.1, T 80 vs 0.8887727875872902 "
                 "to 1e-6), I3 (F6.8b2 I1-I4 with C5) or I4 (null at T 320 stable to 30 % under T(1 + 1e-13)) fails; "
                 "PASSED if M1 |2K0_ab - 1| <= 0.01; FAILED if > 0.02; else UNDECIDED",
    "null_model": "the BD kernel (I2 row) and k = 0 (the nulls of F6.8b2, I3 and I4)",
    "level": "chain",
    "meters": [],
    "depends_on": ["F6.13", "F6.8b2"],
    "params": {
        "C": list(C5), "C_bd": list(BD),
        "tol_eps": 1e-18,
        "ref_mixed": [0.1, 80.0, 0.8887727875872902], "tol_I2": 1e-6,
        "T_I4": 320.0, "dT_I4": 1e-13, "tol_I4": 0.30,
        "tol_M1": 0.01,
        "f64_record": "results/F6_order_dynamics/F6.13/20261215T003249Z_mixed_seed0_1954e179.json",
        "cache": True,
    },
    "parts": {"main": {}},
    "quick": {"ref_mixed": [0.2, 20.0, None], "T_I4": 20.0, "cache": False},
    "estimate": "30-55 CPU-hours (the F6.8b2 run took ~11 CPU-hours in float64; long double costs 3-5 times as "
                "much); Linux only; cached per task, so it can run in slices",
}


# ============================================================================ long-double pieces (from diag/h6_mixed_ld.py)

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
    from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S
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


# ============================================================================ task routing and cache

_CALL_CACHE = None          # directory for the per-call cache of _pair_terms_ld inside a task (None: no cache)


def _pair_terms_cached(k, CO, RS, s, dt, quad):
    """_pair_terms_ld with its result cached on disk by a hash of the arguments and the kernel."""
    if _CALL_CACHE is None:
        return _pair_terms_ld(k, CO, RS, s, dt, quad)
    h = hashlib.sha256()
    h.update(repr((CACHE_VERSION, float(k), float(CO), tuple(quad),
                   tuple(float(c) for c in F68A.BD_COEFFS[4]))).encode())
    for a in (RS, s, dt):
        a = np.ascontiguousarray(a, dtype=float)
        h.update(repr(a.shape).encode())
        h.update(a.tobytes())
    key = h.hexdigest()[:24]
    path = Path(_CALL_CACHE) / key[:2] / f"{key}.npz"
    if path.exists():
        with np.load(path) as z:
            return z["mixed"], z["conf"], int(z["n_te"])
    mixed, conf, n_te = _pair_terms_ld(k, CO, RS, s, dt, quad)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.stem + ".tmp.npz")
    np.savez(tmp, mixed=mixed, conf=conf, n_te=np.array(n_te))
    tmp.replace(path)
    return mixed, conf, n_te


def set_state(C, ld=True):
    """In the calling process: the kernel table (in place; F6.8a's dict) and F6.8b2's _pair_terms."""
    from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S
    F68A.BD_COEFFS[4] = tuple(float(c) for c in C)
    if not hasattr(S, "_pair_terms_f64"):
        S._pair_terms_f64 = S._pair_terms
    S._pair_terms = _pair_terms_cached if ld else S._pair_terms_f64


def _cache_key(C, fn, args):
    blob = json.dumps([CACHE_VERSION, getattr(fn, "__module__", ""), getattr(fn, "__name__", repr(fn)),
                       [float(c) for c in C], "ld", repr(args)], sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest()[:20]


def _ld_task(C, fn, args, cache_dir):
    """Worker task: set C5/BD and the long-double _pair_terms, then run the frozen task (cached by key)."""
    path = None
    if cache_dir:
        path = Path(cache_dir) / f"{_cache_key(C, fn, args)}.pkl"
        if path.exists():
            with open(path, "rb") as fh:
                return pickle.load(fh)
    global _CALL_CACHE
    _CALL_CACHE = str(Path(cache_dir) / "calls") if cache_dir else None
    set_state(C, True)
    r = fn(*args)
    if path is not None:
        tmp = path.with_suffix(".tmp")
        with open(tmp, "wb") as fh:
            pickle.dump(r, fh)
        tmp.replace(path)
    return r


def _ld_map(C, cache_dir, fn, arg_list, workers, progress, label):
    return parallel_map(_ld_task, [(list(C), fn, tuple(a), cache_dir) for a in arg_list], workers, progress, label)


def _probe():
    from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S
    return [float(x) for x in F68A.BD_COEFFS[4]], S._pair_terms is _pair_terms_cached


def _probe_workers(C, ctx):
    set_state(BD, False)
    got = _ld_map(C, None, _probe, [()] * max(2, min(ctx.workers, 4)), ctx.workers, lambda m: None,
                  lambda i, r_, d, n: "")
    return all(g[0] == [float(c) for c in C] and g[1] for g in got)


def _row_args(S, sp, k, T):
    return ("row", (float(k), float(T), 1.0, tuple(sp["quad"]), int(sp["bnd_nodes"])))


def _source_params(S):
    sp = dict(S.TEST["params"])
    for part in (S.TEST.get("parts") or {}).values():
        sp.update(part)
    return sp


def _f64_rows(path):
    try:
        d = json.load(open(ROOT / path))
        return {(float(r["k"]), float(r["T"])): r for r in d["data"]["source"]["rows"]}
    except Exception:
        return {}


# ============================================================================ run

def run(p, ctx):
    from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S
    t0 = time.time()
    C, Cb = [float(c) for c in p["C"]], [float(c) for c in p["C_bd"]]
    lines = ["mixed sector of H6 with C5, spheroid pieces in long double; K in the a_4 normalisation "
             "(Einstein-Hilbert 1/2)"]

    eps = float(np.finfo(np.longdouble).eps)
    ok1 = eps <= float(p["tol_eps"])
    lines.append(f"  I1 numpy finfo(longdouble).eps {eps:.3e} (tol {p['tol_eps']:g}): {'OK' if ok1 else 'FAIL'}")
    if not ok1:
        return Result("INSTRUMENT_FAILED", lines + ["  long double is not wider than float64 here: no row computed"],
                      {"instrument": {"I1": False}})

    cache_dir = None
    if p.get("cache") and not ctx.quick:
        cache_dir = ROOT / "results" / "F6_order_dynamics" / "F6.13b" / "cache"
        cache_dir.mkdir(parents=True, exist_ok=True)
        cache_dir = str(cache_dir)

    okp = _probe_workers(C, ctx)
    lines.append(f"  worker probe: the tasks see C5 and the long-double _pair_terms: {okp}")
    if not okp:
        return Result("INSTRUMENT_FAILED", lines + ["  the tasks of the frozen run do not see C5 / long double"],
                      {"instrument": {"I1": True, "probe": False}})

    sp = _source_params(S)
    if ctx.quick:
        sp.update(S.TEST["quick"])
    kr, Tr, Kr = p["ref_mixed"]
    TI4 = float(p["T_I4"])
    TI4p = TI4 * (1.0 + float(p["dT_I4"]))
    # the BD row (I2) and the perturbed null (I4); the null at T_I4 itself is a task of the source run (same cache key)
    extra = _ld_map(Cb, cache_dir, S._dispatch, [_row_args(S, sp, kr, Tr)], ctx.workers, ctx.progress,
                    lambda i, r_, d, n: f"[F6.13b] BD row ({time.time() - t0:.0f} s)")
    rb = extra[0]
    ex2 = _ld_map(C, cache_dir, S._dispatch, [_row_args(S, sp, 0.0, TI4), _row_args(S, sp, 0.0, TI4p)],
                  ctx.workers, ctx.progress, lambda i, r_, d, n: f"[F6.13b] I4 nulls {d}/{n} ({time.time() - t0:.0f} s)")
    n0, n1 = ex2
    if Kr is not None:
        d2 = abs(float(rb["Kab"]) - float(Kr)) / abs(float(Kr))
        ok2 = d2 <= float(p["tol_I2"])
        lines.append(f"  I2 BD row k {kr:g}, T {Tr:g} (long double): K_hat_ab {float(rb['Kab']):.16f} vs record "
                     f"{float(Kr):.16f}, rel {d2:.1e} (tol {p['tol_I2']:g})")
    else:
        ok2 = True
        lines.append(f"  I2 (quick) BD row k {kr:g}, T {Tr:g}: K_hat_ab {float(rb['Kab']):.10f} (no record)")
    J0, J1 = float(n0["J_ab"]), float(n1["J_ab"])
    dI4 = abs(J1 - J0) / abs(J0) if J0 != 0 else float("inf")
    ok4 = dI4 <= float(p["tol_I4"])
    lines.append(f"  I4 null at T {TI4:g}: J_ab {J0:+.6e}; at T(1 + {p['dT_I4']:g}): {J1:+.6e}; relative change "
                 f"{dI4:.2e} (tol {p['tol_I4']:g})")

    set_state(C, True)
    orig = S.parallel_map
    S.parallel_map = functools.partial(_ld_map, list(C), cache_dir)
    try:
        res = S.run(sp, ctx)
    finally:
        S.parallel_map = orig
        set_state(BD, False)
    lines += ["  --- F6.8b2 run with C5 in long double (its own criterion on Delta is not used here) ---"] + \
             ["  | " + ln for ln in res.lines] + ["  ---"]
    ok3 = res.status != "INSTRUMENT_FAILED"
    lines.append(f"  I3 instruments of F6.8b2 with C5: {'OK' if ok3 else 'FAIL'} (its status {res.status})")

    fit = res.data.get("fit") or {}
    m1 = m1f = None
    dev = None
    if "K0_ab" in fit:
        dev = abs(2 * fit["K0_ab"] - 1.0)
        m1, m1f = dev <= float(p["tol_M1"]), dev > 2 * float(p["tol_M1"])
        lines.append(f"  M1 K0_ab {fit['K0_ab']:.6f}, 2 K0_ab {2 * fit['K0_ab']:.6f} (|2K0 - 1| {dev:.1e}, band "
                     f"{p['tol_M1']:g}; FAILED above {2 * float(p['tol_M1']):g})")
    else:
        lines.append("  M1 not evaluated (no fit: quick run)")

    f64 = _f64_rows(p["f64_record"]) if not ctx.quick else {}
    for r_ in sorted(res.data.get("rows", []), key=lambda r_: (r_["k"], r_["T"])):
        old = f64.get((float(r_["k"]), float(r_["T"])))
        o = f"; float64 (F6.13) K_ab {old['Kab']:+.6f}, K_c {old['Kc']:+.6f}" if old else ""
        lines.append(f"  reported: k {r_['k']:g}, T {r_['T']:g}: K_ab {r_['Kab']:+.6f}, K_c {r_['Kc']:+.6f}, "
                     f"K_ab - K_c {r_['Kab'] - r_['Kc']:+.2e}{o}")
    for k, v in sorted(res.data.get("per_k", {}).items(), key=lambda kv: float(kv[0])):
        lines.append(f"  reported: k {float(k):g}: age slope c_T,ab {v['cT_ab']:+.3e}, c_T {v['cT']:+.3e}")

    inst = ok1 and okp and ok2 and ok3 and ok4
    if not inst:
        status = "INSTRUMENT_FAILED"
    elif m1 is None:
        status = "UNDECIDED"
    elif m1:
        status = "PASSED"
    elif m1f:
        status = "FAILED"
    else:
        status = "UNDECIDED"
    lines.append(f"cost: {time.time() - t0:.0f} s")
    return Result(status, lines, {"bd_row": {k: float(v) for k, v in rb.items() if k in ("k", "T", "Kab", "Kc")},
                                  "I4": {"T": TI4, "J": J0, "T_pert": TI4p, "J_pert": J1, "rel": dI4},
                                  "eps_ld": eps, "source_status": res.status, "source": res.data,
                                  "instrument": {"I1": ok1, "probe": okp, "I2": ok2, "I3": ok3, "I4": ok4},
                                  "M1": {"K0_ab": fit.get("K0_ab"), "dev": dev}})
