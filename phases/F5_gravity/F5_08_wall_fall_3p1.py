"""
F5.8 (C2) -- does a wall of the C0 field fall on a curved 3+1 order as the exact mean of its rule predicts?
==========================================================================================================

NOT FROZEN. Card docs/C2_card_draft.md (draft 0, 2 Dec 2026; the author's decisions of 3 Dec: the reference is the
C1 mean field (judged), the local continuum is reported; window L 7, T 3.3, rho 30, 256 + 256 seeds; bands below).
Engine diag/c2_dev.py (unchanged), mean field diag/c2_meanfield.py (unchanged). numba required.

Model
-----
Order: Poisson sprinkling (coordinate intensity rho Pi^-2) of -Pi^2 dt^2 + Pi^-2 (dx^2 + dy^2 + dz^2),
Pi^2 = (x + ell)/ell, ell = 24 (curved) or ell = inf (flat); y, z periodic with L > 2T (asserted). Field: the C0 rule
(MV8 + counterterm, order-only retarded Green function) with mu sin phi. Arms on one sprinkling per seed: the kink at rest
(rest), launched with v = +0.3 (launch) and v = -0.3 (launchm). Readout: the kink centre x_c by the profile fit of
field1d.fit_kink in slabs |t - b| < 0.25, b = 0.5 ... 3.0.

The same fit is applied, on the same events, to
- the C1 mean field (the exact mean of the rule, Mecke; diag/c2_meanfield) -> x_mf, the judged reference;
- the local continuum phi_tt = Pi^4 phi_xx - Pi^2 mu sin phi (c2_dev.Continuum) -> x_ex, reported.

Measured quantity
-----------------
Per arm, geometry and t: e = x_c - x_mf per seed (the residual beyond the mean field, read on the seed's own events).
R(t) = [mean_curved(e) - mean_flat(e)] / D_mf(t),  D_mf(t) = mean_curved(x_mf) - mean_flat(x_mf)  (the gravity part
of the reference), with its standard error from the seed spread (curved and flat seeds independent). For the launch
arms R is formed for each and their mean is judged (the discrete kink runs ahead also in flat; curved - flat removes it).

Criterion (card, the author's decision of 3 Dec)
------------------------------------------------
For the rest arm and for the mean of the two launch arms, at the judged times t = 1, 2, 3:
- PASSED if |R(t)| <= 0.05 at t = 2 and 3, and |R(1)| - 2 SE <= 0.05;
- FAILED if |R(t)| - 2 SE > 0.10 at any judged t;
- UNDECIDED otherwise.
INSTRUMENT_FAILED if any of I1-I4 fails:
I1 mirror: one flat sprinkling with x -> -x and phi0 -> 2 pi - phi0 gives phi -> 2 pi - phi within 1e-10;
I2 flat control: the flat rest arm, mean x_c(t) within 3 SE of 0 at every readout (the theorem gives 0);
I3 reference: the mean field with DX, DT halved moves the centre by <= 1e-4 at t = 1, 2, 3 (curved rest), and the mean
   fitted width of the discrete kink at t = 0.5 agrees with the mean-field width within 1 % (curved and flat rest);
I4 cut: two curved seeds with the candidate cut at safety 1.4 against 1.15: the same x_c(3) within 1e-4.

Cost (development, one core of Claude's workspace): ~610 s per curved and ~155 s per flat seed at rho 30, L 7, T 3.3
(rest arm; the launch arms share the sprinkling). Every seed is cached (diag/out/F5_8_cache, keyed by the hashes of
this file and of the engine); an interrupted run continues from its cache.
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
from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from core.testing import Result
from diag import c2_dev as C
from diag import c2_meanfield as MF
from diag.c0_apex import delta
from diag.c0_minvar import minvar
from phases.F3_structure import field1d as F

TEST = {
    "id": "F5.8",
    "phase": "F5",
    "title": "C2: a wall of the C0 field on a curved 3+1 order falls as the exact mean of its rule",
    "theory_part": "F5 gravity, C2: the weak equivalence principle for an extended field defect in 3+1 (passive)",
    "question": "In a prescribed curved 3+1 order, does the C0 kink move as the C1 mean field (the exact mean of the "
                "rule) predicts, within a few per cent of the gravity part, up to t = 3?",
    "method": "paired flat/curved sprinklings at rho 30 (256 + 256 seeds), L 7, T 3.3, three arms on one sprinkling; "
              "kink centre by profile fit on the events; residual beyond the mean field read on the same events",
    "prediction": "R(t) = 0 within the noise (the kink follows the exact mean; development: +1.3 +- 1.1 % at t 1, rho 60)",
    "criterion": "rest and the launch mean at t = 1, 2, 3: PASSED if |R| <= 0.05 at t 2, 3 and |R(1)| - 2 SE <= 0.05; "
                 "FAILED if |R| - 2 SE > 0.10 at any judged t; else UNDECIDED; INSTRUMENT_FAILED if I1-I4 fails",
    "null_model": "the flat order (ell = inf): R's denominator is the gravity part; the flat rest arm is 0 by symmetry",
    "level": "mechanism",
    "meters": [],
    "depends_on": ["F5.3", "F5.2c2"],
    "params": {"rho": 30.0, "ell": 24.0, "L": 7.0, "T": 3.3, "xl_c": 13.0, "xr_c": 18.0, "xl_f": 12.0, "xr_f": 12.0,
               "n_c": 256, "n_f": 256, "arms": ["rest", "launch", "launchm"], "bs": [0.5, 1.0, 1.5, 2.0, 2.5, 3.0],
               "judged": [1.0, 2.0, 3.0], "mf_X": [-9.0, 10.0], "mf_DX": 0.05, "mf_DT": 0.025, "mf_ns": 12,
               "mf_nfine": 64, "mf_lam_cut": 22.0, "i1_seed": 777, "i4_seeds": [0, 1], "i4_safety": 1.4,
               "base": 58000, "cache": True,
               "tol_mirror": 1e-10, "ctrl_se": 3.0, "tol_mf": 1e-4, "tol_width": 0.01, "tol_cut": 1e-4,
               "pass": 0.05, "fail": 0.10},
    "quick": {"rho": 12.0, "L": 4.2, "T": 2.05, "xl_c": 9.0, "xr_c": 11.0, "xl_f": 9.0, "xr_f": 9.0, "n_c": 2,
              "n_f": 2, "bs": [0.5, 1.0, 1.5], "judged": [1.0, 1.5], "mf_DX": 0.1, "mf_DT": 0.05, "mf_ns": 8,
              "mf_nfine": 32, "i4_seeds": [0], "cache": False},
    "estimate": "~55 CPU-h in Claude's workspace (cores of the author's PC: F6.12 ran ~3x slower per task there); every "
                "seed cached in diag/out/F5_8_cache",
}

ARMS = {"rest": 0.0, "launch": 0.3, "launchm": -0.3}
_FILE = Path(__file__).resolve()
_CACHE = _FILE.parents[2] / "diag" / "out" / "F5_8_cache"


def _code():
    return {"file": provenance.sha256_file(_FILE), "C": provenance.sha256_file(Path(C.__file__)),
            "MF": provenance.sha256_file(Path(MF.__file__)), "F": provenance.sha256_file(Path(F.__file__))}


def _cached(kind, args, fn, use_cache):
    if not use_cache:
        return fn()
    key = hashlib.sha256(json.dumps({"kind": kind, "args": args, "code": _code()}, sort_keys=True,
                                    default=str).encode()).hexdigest()[:32]
    path = _CACHE / f"{key}.json"
    if path.exists():
        try:
            return json.loads(path.read_text())
        except (OSError, ValueError):
            pass
    out = fn()
    try:
        _CACHE.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(f".{os.getpid()}.tmp")
        tmp.write_text(json.dumps(out))
        os.replace(tmp, path)
    except OSError:
        pass
    return out


# ============================================================================ the mean field

def mean_field(rho, ell, v, T, X, DX, DT, ns, nfine, lam_cut):
    """The C1 mean field on a grid (diag/c2_meanfield.fit_readout, without the readout): (xs, ts, f)."""
    xs = np.arange(X[0], X[1] + 1e-9, DX)
    ts = np.arange(0.0, T + 1e-9, DT)
    grow = math.exp(ts[-1] / ell) if np.isfinite(ell) else 1.0
    J = int(math.ceil((ts[-1] * grow + 1.0) / DX)) + 1
    w = np.asarray(minvar(8), float)
    ct = delta(w, rho)
    c = 1.0 / (2.0 * math.pi * math.sqrt(6.0 * rho))
    gs, gws = np.polynomial.legendre.leggauss(ns)
    gx, gwx = np.polynomial.legendre.leggauss(nfine)
    W = MF.table(xs, ts, J, DX, ell if np.isfinite(ell) else -1.0, rho, lam_cut, w, c, 1.0, gs, gws, gx, gwx)
    free = C.Continuum(ell, 1.0, v, 0.0, T + 0.1, X[0], X[1], mu_dyn=0.0)
    TT, XX = np.meshgrid(ts, xs, indexing="ij")
    phi0 = free.at(TT.ravel(), XX.ravel()).reshape(TT.shape)
    f = MF.solve(W, phi0, xs.size, ts.size, J, DT, ct, 1.0, 0.0, 2.0 * math.pi)
    return xs, ts, f


def mf_task(rho, ell, arm, T, X, DX, DT, ns, nfine, lam_cut):
    xs, ts, f = mean_field(rho, ell, ARMS[arm], T, X, DX, DT, ns, nfine, lam_cut)
    return {"xs": xs.tolist(), "ts": ts.tolist(), "f": f.tolist()}


def _interp(mf, t, x):
    xs, ts, f = np.asarray(mf["xs"]), np.asarray(mf["ts"]), np.asarray(mf["f"])
    DX, DT = xs[1] - xs[0], ts[1] - ts[0]
    ft = np.clip(t / DT, 0, ts.size - 1.000001)
    it = ft.astype(int)
    at = ft - it
    fx = np.clip((x - xs[0]) / DX, 0, xs.size - 1.000001)
    ix = fx.astype(int)
    ax = fx - ix
    return ((1 - at) * ((1 - ax) * f[it, ix] + ax * f[it, ix + 1])
            + at * ((1 - ax) * f[it + 1, ix] + ax * f[it + 1, ix + 1]))


# ============================================================================ one seed

def _evolve(rho, ell, t, x, y, z, L, phi0, safety=1.15):
    w = np.asarray(minvar(C.KMAX), float)
    assert np.all(w[C.KMAX + 1:] == 0.0)
    W = np.ascontiguousarray(w[:C.KMAX + 1])
    ctd = delta(w, rho)
    c = 1.0 / (2.0 * math.pi * math.sqrt(6.0 * rho))
    return C.evolve(t, x, y, z, ell if np.isfinite(ell) else -1.0, L, C.tc2_of(rho, safety), W, ctd,
                    np.ascontiguousarray(phi0), c, 1.0)


def seed_task(geo, seed, p, mfs, safety=1.15):
    """One sprinkling, all arms: per arm and readout b the fits of the discrete field, the mean field, the continuum."""
    rho, L, T = float(p["rho"]), float(p["L"]), float(p["T"])
    assert L > 2.0 * T, "y, z periodic need L > 2T"
    ell = float(p["ell"]) if geo == "curved" else float("inf")
    xl, xr = (float(p["xl_c"]), float(p["xr_c"])) if geo == "curved" else (float(p["xl_f"]), float(p["xr_f"]))
    s = int(derive_seed(int(p["base"]), "F5.8", geo, int(seed)))
    t, x, y, z = C.sprinkle(rho, ell, xl, xr, L, T, s)
    arms = list(p["arms"])
    full = {a: C.Continuum(ell, 1.0, ARMS[a], 0.0, T, -xl, xr) for a in arms}
    phi0 = np.array([C.Continuum(ell, 1.0, ARMS[a], 0.0, T, -xl, xr, mu_dyn=0.0).at(t, x) for a in arms])
    a0 = time.time()
    phi, cnt = _evolve(rho, ell, t, x, y, z, L, phi0, safety)
    sec = time.time() - a0
    out = {"geo": geo, "seed": int(seed), "N": int(t.size), "sec": sec, "cnt": cnt.tolist(), "arms": {}}
    for i, a in enumerate(arms):
        fm = _interp(mfs[(geo, a)], t, x)
        ex = full[a].at(t, x)
        rows = []
        for b in p["bs"]:
            g = round(full[a].centre(b), 3) + 0.0       # a guess of ~1e-17 freezes least_squares (development)
            r = F.fit_kink(t, x, phi[i], b - 0.25, b + 0.25, g)
            rm = F.fit_kink(t, x, fm, b - 0.25, b + 0.25, g)
            re = F.fit_kink(t, x, ex, b - 0.25, b + 0.25, g)
            rows.append({"b": float(b), "xc": r["xc"] if r else None, "w": r["w"] if r else None,
                         "xmf": rm["xc"] if rm else None, "wmf": rm["w"] if rm else None,
                         "xex": re["xc"] if re else None})
        out["arms"][a] = rows
    return out


def mirror_task(p):
    """I1: flat, symmetric box; x -> -x and phi0 -> 2 pi - phi0 must give phi -> 2 pi - phi (rest arm)."""
    rho, L, T = float(p["rho"]), float(p["L"]), float(p["T"])
    xl = float(p["xl_f"])
    t, x, y, z = C.sprinkle(rho, float("inf"), xl, xl, L, T, int(p["i1_seed"]))
    p0 = C.Continuum(float("inf"), 1.0, 0.0, 0.0, T, -xl, xl, mu_dyn=0.0).at(t, x)
    a, _ = _evolve(rho, float("inf"), t, x, y, z, L, p0[None, :])
    b, _ = _evolve(rho, float("inf"), t, -x, y, z, L, (2.0 * math.pi - p0)[None, :])
    return {"N": int(t.size), "max": float(np.max(np.abs(b[0] - (2.0 * math.pi - a[0]))))}


def _dispatch(kind, args, p, use_cache, mfs=None):
    if kind == "mf":
        return _cached("mf", list(args), lambda: mf_task(*args), use_cache)
    if kind == "seed":
        geo, seed, safety = args
        phys = ("rho", "ell", "L", "T", "xl_c", "xr_c", "xl_f", "xr_f", "arms", "bs", "mf_X", "mf_DX", "mf_DT", "mf_ns",
                "mf_nfine", "mf_lam_cut", "base")
        return _cached("seed", [geo, seed, safety, {k: p[k] for k in phys}],
                       lambda: seed_task(geo, seed, p, mfs, safety), use_cache)
    if kind == "mirror":
        return mirror_task(p)
    raise ValueError(kind)


# ============================================================================ run

def _mean_se(v):
    v = np.asarray([a for a in v if a is not None and np.isfinite(a)], float)
    if v.size < 2:
        return float("nan"), float("nan"), int(v.size)
    return float(v.mean()), float(v.std(ddof=1) / math.sqrt(v.size)), int(v.size)


def run(p, ctx):
    t0 = time.time()
    use_cache = bool(p["cache"]) and not ctx.quick
    rho, ell, T = float(p["rho"]), float(p["ell"]), float(p["T"])
    X = tuple(float(v) for v in p["mf_X"])
    mfa = lambda e, a, DX, DT: (rho, e, a, T, X, DX, DT, int(p["mf_ns"]), int(p["mf_nfine"]), float(p["mf_lam_cut"]))
    geos = {"curved": ell, "flat": float("inf")}
    mf_jobs = [(("mf", mfa(e, a, float(p["mf_DX"]), float(p["mf_DT"])), p, use_cache), (g, a))
               for g, e in geos.items() for a in p["arms"]]
    mf_jobs.append((("mf", mfa(ell, "rest", 0.5 * float(p["mf_DX"]), 0.5 * float(p["mf_DT"])), p, use_cache),
                    ("curved", "rest-fine")))
    res = parallel_map(_dispatch, [j for j, _ in mf_jobs], ctx.workers, ctx.progress,
                       lambda i, r, d, n: f"[F5.8] mean field {d}/{n} ({time.time() - t0:.0f}s)")
    mfs = {tag: {k: np.asarray(v) for k, v in r.items()} for (_, tag), r in zip(mf_jobs, res)}
    by_geo = {g: {(g, a): mfs[(g, a)] for a in p["arms"]} for g in geos}

    jobs = [("mirror", (), p, False, None)]
    jobs += [("seed", ("curved", s, 1.15), p, use_cache, by_geo["curved"]) for s in range(int(p["n_c"]))]
    jobs += [("seed", ("flat", s, 1.15), p, use_cache, by_geo["flat"]) for s in range(int(p["n_f"]))]
    jobs += [("seed", ("curved", int(s), float(p["i4_safety"])), p, use_cache, by_geo["curved"]) for s in p["i4_seeds"]]
    res = parallel_map(_dispatch, jobs, ctx.workers, ctx.progress,
                       lambda i, r, d, n: f"[F5.8] task {d}/{n} ({time.time() - t0:.0f}s)")
    mir = res[0]
    seeds = {"curved": [], "flat": []}
    cut = {}
    for (kind, args, *_), r in zip(jobs[1:], res[1:]):
        geo, s, safety = args
        if safety == 1.15:
            seeds[geo].append(r)
        else:
            cut[s] = r
    lines = [f"rho {rho:g}, ell {ell:g} (flat: inf), L {p['L']:g}, T {T:g}; seeds curved {len(seeds['curved'])}, "
             f"flat {len(seeds['flat'])}; arms {list(p['arms'])}"]

    def col(geo, arm, b, key):
        vals = []
        for r in seeds[geo]:
            row = next(q for q in r["arms"][arm] if abs(q["b"] - b) < 1e-9)
            vals.append(row[key])
        return vals

    def resid(geo, arm, b):
        vals = []
        for r in seeds[geo]:
            row = next(q for q in r["arms"][arm] if abs(q["b"] - b) < 1e-9)
            vals.append(None if row["xc"] is None or row["xmf"] is None else row["xc"] - row["xmf"])
        return vals

    # ---------------- instruments
    inst = {}
    inst["I1"] = mir["max"] <= float(p["tol_mirror"])
    lines.append(f"  I1 mirror (flat, N {mir['N']}): max |phi_m - (2 pi - phi)| {mir['max']:.1e} (tol "
                 f"{p['tol_mirror']:g}) -> {'OK' if inst['I1'] else 'FAILS'}")
    ok2, bits = True, []
    for b in p["bs"]:
        m, se, n = _mean_se(col("flat", "rest", b, "xc"))
        ok = abs(m) <= float(p["ctrl_se"]) * se
        ok2 &= ok
        bits.append(f"t {b:g}: {m:+.5f} +- {se:.5f}")
    inst["I2"] = ok2
    lines.append(f"  I2 flat control (rest): " + "; ".join(bits) + f" (within {p['ctrl_se']:g} SE) -> "
                 + ("OK" if ok2 else "FAILS"))
    fine = mfs[("curved", "rest-fine")]
    coarse = mfs[("curved", "rest")]
    dmf = []
    for b in p["judged"]:
        cf = MF.centre(fine["xs"], fine["f"][int(round(b / (fine["ts"][1] - fine["ts"][0])))], 0.0)
        cc = MF.centre(coarse["xs"], coarse["f"][int(round(b / (coarse["ts"][1] - coarse["ts"][0])))], 0.0)
        dmf.append(abs(cf - cc))
    wbits, okw = [], True
    for geo in ("curved", "flat"):
        wd, _, _ = _mean_se(col(geo, "rest", p["bs"][0], "w"))
        wm, _, _ = _mean_se(col(geo, "rest", p["bs"][0], "wmf"))
        rel = abs(wd / wm - 1.0)
        okw &= rel <= float(p["tol_width"])
        wbits.append(f"{geo} w {wd:.4f} / mf {wm:.4f} ({rel:.1e})")
    inst["I3"] = max(dmf) <= float(p["tol_mf"]) and okw
    lines.append(f"  I3 mean field DX, DT halved: max centre change {max(dmf):.1e} (tol {p['tol_mf']:g}); width at t "
                 f"{p['bs'][0]:g}: " + "; ".join(wbits) + f" (tol {p['tol_width']:g}) -> {'OK' if inst['I3'] else 'FAILS'}")
    ok4, bits = True, []
    last = p["bs"][-1]
    for s, r in cut.items():
        base_r = next(q for q in seeds["curved"] if q["seed"] == s)
        a = next(q for q in base_r["arms"]["rest"] if abs(q["b"] - last) < 1e-9)["xc"]
        b = next(q for q in r["arms"]["rest"] if abs(q["b"] - last) < 1e-9)["xc"]
        d = abs(a - b)
        ok4 &= d <= float(p["tol_cut"])
        bits.append(f"seed {s}: {d:.1e}")
    inst["I4"] = ok4
    lines.append(f"  I4 cut safety {p['i4_safety']:g} vs 1.15, x_c({last:g}): " + "; ".join(bits) + f" (tol "
                 f"{p['tol_cut']:g}) -> {'OK' if ok4 else 'FAILS'}")

    # ---------------- the measured quantity
    table, R = {}, {}
    lines.append("  arm      t     R (mean field)       R (local, reported)  D_mf       D_ex       resid c / f")
    for arm in p["arms"]:
        for b in p["bs"]:
            ec, sc, nc = _mean_se(resid("curved", arm, b))
            ef, sf, nf = _mean_se(resid("flat", arm, b))
            Dmf = _mean_se(col("curved", arm, b, "xmf"))[0] - _mean_se(col("flat", arm, b, "xmf"))[0]
            Dex = _mean_se(col("curved", arm, b, "xex"))[0] - _mean_se(col("flat", arm, b, "xex"))[0]
            Dsim = _mean_se(col("curved", arm, b, "xc"))[0] - _mean_se(col("flat", arm, b, "xc"))[0]
            r = (ec - ef) / Dmf
            se = math.hypot(sc, sf) / abs(Dmf)
            rl = (Dsim - Dex) / Dex
            R[(arm, b)] = (r, se)
            table[f"{arm}|{b:g}"] = {"R": r, "se": se, "R_local": rl, "D_mf": Dmf, "D_ex": Dex, "D_sim": Dsim,
                                     "resid_c": ec, "resid_f": ef, "n": [nc, nf]}
            lines.append(f"  {arm:<8} {b:<5g} {r:+.4f} +- {se:.4f}     {rl:+.4f}              {Dmf:+.5f}  {Dex:+.5f}  "
                         f"{ec:+.5f} / {ef:+.5f}")
    # judged: rest and the mean of the launch arms
    judged = {}
    for b in p["judged"]:
        judged[("rest", b)] = R[("rest", b)]
        if "launch" in p["arms"] and "launchm" in p["arms"]:
            (r1, s1), (r2, s2) = R[("launch", b)], R[("launchm", b)]
            judged[("launch mean", b)] = (0.5 * (r1 + r2), 0.5 * math.hypot(s1, s2))
    passed, failed = True, False
    for (who, b), (r, se) in judged.items():
        if abs(r) - 2.0 * se > float(p["fail"]):
            failed = True
        if b == p["judged"][0]:
            passed &= abs(r) - 2.0 * se <= float(p["pass"])
        else:
            passed &= abs(r) <= float(p["pass"])
        lines.append(f"  judged {who:<12} t {b:g}: R {r:+.4f} +- {se:.4f}")
    if not all(inst.values()):
        status = "INSTRUMENT_FAILED"
    elif failed:
        status = "FAILED"
    elif passed:
        status = "PASSED"
    else:
        status = "UNDECIDED"
    secs = [r["sec"] for g in seeds for r in seeds[g]]
    lines.append(f"cost: {time.time() - t0:.0f} s (evolve per seed: median {np.median(secs):.0f} s)")
    return Result(status, lines, {"table": table, "instrument": inst, "mirror": mir,
                                  "judged": {f"{w}|{b:g}": v for (w, b), v in judged.items()},
                                  "seeds": {g: [{"seed": r["seed"], "N": r["N"], "sec": r["sec"], "arms": r["arms"]}
                                                for r in seeds[g]] for g in seeds}})
