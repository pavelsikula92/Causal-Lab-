"""
Q.2 -- two-route interference of the chain propagator on a 1+1 sprinkling (crossing classes)
===========================================================================================

Card docs/quantum/Q2_card_draft.md, draft 1, FROZEN 4 Dec 2026 (decision 62: proposals 1-5 accepted; the family-wise
z thresholds and the sign rule fixed).  Engine diag/q2_dev.py (numba), exact means
diag/q2_mean.py.

Geometry (t, x): source x0 = (0, 0); screen line t_s = 1; detectors y_j = (2, x_j), x_j = -0.6 ... 0.6 (25); openings
A = [-0.25, -0.15], B = [0.15, 0.25]. Every chain x0 -> y crosses t_s by exactly one relation; its crossing point is
the class (A, B, or outside = absorbed). K = aC(1 - abC)^-1 (a = 1/2, b = -m^2/rho, Q.1), restricted to a class by a
mask on the crossing relations. Densities rho (per unit t-x area) 2000, 8000, 32000; m = 5, 10; R realisations each.

Measured (card section 3):
- M1: z-scores of mean_r K_A(y), mean_r K_B(y) against the exact means E K_A, E K_B (Mecke; q2_mean), every (m, rho);
- M2: median over r of rms_y [I_r(y) - 2 E K_A E K_B] / rms_y [2 E K_A E K_B], I_r = 2 K_A K_B; its slope in ln rho;
- sign: at the highest density, the fraction of the positions with |2 E K_A E K_B| > 3 sd_r(I) where the sign of I_r
  equals the continuum sign, median over r.
Criterion (card draft 1): PASSED if every |z| of M1 <= z_M1, the M2 exponent (-slope) is in [0.35, 0.65] and the sign
fraction >= 0.9 for every m with at least sign_min_pos strong positions (at least one m judged); FAILED if some
|z| > z_fail or the exponent < 0.2; UNDECIDED otherwise. z_M1 and z_I1 are family-wise thresholds at p = family_p
(two-sided, Bonferroni over the values of the family): z = Phi^-1(1 - family_p / (2 n)); n = 300 gives 4.15, n = 150
gives 3.99.
Instruments: I1 K_full against J0/2 (all |z| <= z_I1); I2 completeness K_A + K_B + K_out = K_full (<= 1e-10);
I3 the exact means converged (nodes doubled, change <= 1e-6 of max |E K|); I4 mirror x -> -x swaps K_A, K_B (<= 1e-12).
Null (reported): b = +m^2/rho, the cross term is positive at every y.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import time
from pathlib import Path

import numpy as np
from scipy.special import j0
from scipy.stats import norm

from core import provenance
from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from core.testing import Result
from diag import q2_dev as QD
from diag import q2_mean as QM

TEST = {
    "id": "Q.2",
    "phase": "Q",
    "title": "Two-route interference of the chain propagator on one 1+1 sprinkling (crossing classes)",
    "theory_part": "the quantum section (decision 49): amplitudes over chains of the order; interference of two "
                   "routes before the Born rule (Q.3)",
    "question": "On a single sprinkled order, does the chain sum through two openings give K_A + K_B whose cross term "
                "2 K_A K_B changes sign with the detector position as the continuum two-route propagator predicts, "
                "unlike the non-negative flow?",
    "method": "crossing classes of the relation that crosses the screen line; forward recursion with masks (numba); "
              "exact means by Mecke integrals; m = 5, 10; rho = 2000, 8000, 32000; R realisations",
    "prediction": "the class amplitudes have the exact means; one order's fringe error falls as rho^(-1/2) (Q.1)",
    "criterion": "PASSED if all M1 |z| <= z_M1 (family-wise 1 %), M2 exponent in [0.35, 0.65], sign fraction >= 0.9 "
                 "where >= 3 strong positions; FAILED if some |z| > z_fail or exponent < 0.2; else UNDECIDED; "
                 "INSTRUMENT_FAILED if I1-I4 fails",
    "null_model": "non-negative weights b = +m^2/rho: positive cross term, no fringe minima",
    "level": "calibration",
    "meters": [],
    "depends_on": ["Q.1"],
    "params": {"ms": [5.0, 10.0], "rhos": [2000.0, 8000.0, 32000.0], "reps": 1000, "chunk": 25, "ts": 1.0,
               "td": 2.0, "xd": [-0.6, 0.6, 25], "openings": [[-0.25, -0.15], [0.15, 0.25]], "base": 62000,
               "mean_nodes": [64, 48, 32], "family_p": 0.01, "z_fail": 5.0, "sign_min_pos": 3, "band": [0.35, 0.65], "fail_below": 0.2,
               "sign_frac": 0.9, "null_m": 5.0, "null_rho": 2000.0, "null_reps": 100, "tol_comp": 1e-10,
               "tol_mean": 1e-6, "tol_mirror": 1e-12, "cache": True},
    "quick": {"rhos": [500.0, 2000.0], "reps": 40, "chunk": 10, "xd": [-0.6, 0.6, 7], "mean_nodes": [32, 32, 24],
              "null_reps": 10, "cache": False},
    "estimate": "dominated by rho 32000 (~42 s per realisation per m in Claude's workspace): ~24 CPU-h; cached by "
                "chunk in diag/out/Q2_cache",
}

_FILE = Path(__file__).resolve()
_CACHE = _FILE.parents[2] / "diag" / "out" / "Q2_cache"


def _code():
    return {f: provenance.sha256_file(Path(m.__file__)) for f, m in (("QD", QD), ("QM", QM))} | \
        {"file": provenance.sha256_file(_FILE)}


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


def _geom(p):
    xd = np.linspace(float(p["xd"][0]), float(p["xd"][1]), int(p["xd"][2]))
    return float(p["ts"]), np.full(xd.size, float(p["td"])), xd, [tuple(o) for o in p["openings"]]


def chunk_task(m, rho, r0, r1, sign, p):
    ts, td, xd, op = _geom(p)
    tag = "Q.2" if sign < 0 else "Q.2-null"
    out = {"A": [], "B": [], "full": [], "out": [], "N": [], "comp": 0.0}
    for r in range(r0, r1):
        o = QD.classes(m, rho, ts, td, xd, op, int(derive_seed(int(p["base"]), tag, m, rho, r)), sign)
        out["A"].append(o["open0"].tolist())
        out["B"].append(o["open1"].tolist())
        out["full"].append(o["full"].tolist())
        out["out"].append(o["outside"].tolist())
        out["N"].append(o["N"])
        out["comp"] = max(out["comp"], float(np.max(np.abs(o["open0"] + o["open1"] + o["outside"] - o["full"]))))
    return out


def mean_task(m, y, lo, hi, ts, td, nodes):
    a = QM.mean_class(m, ts, td, y, lo, hi, *nodes)[0]
    b = QM.mean_class(m, ts, td, y, lo, hi, *(2 * n for n in nodes))[0]
    return [a, b]


def mirror_task(p):
    ts, td, xd, op = _geom(p)
    m, rho = float(p["ms"][0]), float(p["rhos"][0])
    t, x = QD.sprinkle(rho, td, xd, 4242)
    lo = np.array([o[0] for o in op]); hi = np.array([o[1] for o in op])
    _, k1 = QD._kernel_all(t, x, ts, lo, hi, -m * m / rho, td, xd)
    lo2, hi2 = -hi[::-1], -lo[::-1]                 # mirrored openings in the same order (B', A')
    _, k2 = QD._kernel_all(t, -x, ts, lo2, hi2, -m * m / rho, td, -xd)
    # mirrored sprinkling: class A of the original = class (mirror of A) = second opening of the mirrored list
    return float(max(np.max(np.abs(k1[:, 1] - k2[:, 2])), np.max(np.abs(k1[:, 2] - k2[:, 1]))))


def _dispatch(kind, args, p, use_cache):
    if kind == "chunk":
        return _cached("chunk", list(args) + [{k: p[k] for k in ("ts", "td", "xd", "openings", "base")}],
                       lambda: chunk_task(*args, p), use_cache)
    if kind == "mean":
        return _cached("mean", list(args), lambda: mean_task(*args), use_cache)
    if kind == "mirror":
        return mirror_task(p)
    raise ValueError(kind)


def run(p, ctx):
    t0 = time.time()
    use_cache = bool(p["cache"]) and not ctx.quick
    ts, td, xd, op = _geom(p)
    ms = [float(m) for m in p["ms"]]
    rhos = [float(r) for r in p["rhos"]]
    reps, ch = int(p["reps"]), int(p["chunk"])
    nodes = tuple(int(n) for n in p["mean_nodes"])
    jobs = [("mirror", (), p, False)]
    for m in ms:
        for y in xd:
            for (lo, hi) in op:
                jobs.append(("mean", (m, float(y), lo, hi, ts, float(td[0]), nodes), p, use_cache))
    for m in ms:
        for rho in sorted(rhos, reverse=True):
            for r0 in range(0, reps, ch):
                jobs.append(("chunk", (m, rho, r0, min(reps, r0 + ch), -1.0), p, use_cache))
    nm, nr = float(p["null_m"]), float(p["null_rho"])
    for r0 in range(0, int(p["null_reps"]), ch):
        jobs.append(("chunk", (nm, nr, r0, min(int(p["null_reps"]), r0 + ch), 1.0), p, use_cache))
    res = parallel_map(_dispatch, jobs, ctx.workers, ctx.progress,
                       lambda i, r, d, n: f"[Q.2] task {d}/{n} ({time.time() - t0:.0f}s)")
    mirror = res[0]
    means, chunks, null = {}, {}, {"A": [], "B": []}
    comp = 0.0
    for (kind, args, *_), r in zip(jobs[1:], res[1:]):
        if kind == "mean":
            m, y, lo, hi = args[:4]
            means[(m, round(y, 9), lo)] = r
        elif args[4] > 0:
            null["A"] += r["A"]; null["B"] += r["B"]
        else:
            key = (args[0], args[1])
            c = chunks.setdefault(key, {"A": [], "B": [], "full": [], "N": []})
            for f in ("A", "B", "full", "N"):
                c[f] += r[f if f != "full" else "full"]
            comp = max(comp, r["comp"])
    lines = [f"1+1 screen t_s {ts:g}, detectors t {td[0]:g}, x {xd[0]:g} ... {xd[-1]:g} ({xd.size}); openings {op}; "
             f"m {ms}; rho {rhos}; R {reps}"]
    inst = {}
    # I2, I3, I4
    inst["I2"] = comp <= float(p["tol_comp"])
    mdiff = max(abs(a - b) for a, b in means.values())
    mmax = max(max(abs(a), abs(b)) for a, b in means.values())
    inst["I3"] = mdiff <= float(p["tol_mean"]) * mmax
    inst["I4"] = mirror <= float(p["tol_mirror"])
    lines.append(f"  I2 completeness max {comp:.1e} (tol {p['tol_comp']:g}); I3 exact means, nodes doubled: max change "
                 f"{mdiff:.1e} of max {mmax:.3f}; I4 mirror {mirror:.1e} -> "
                 + ", ".join(f"{k} {'OK' if inst[k] else 'FAILS'}" for k in ("I2", "I3", "I4")))
    n_m1 = 2 * xd.size * len(ms) * len(rhos)
    n_i1 = xd.size * len(ms) * len(rhos)
    z_m1 = float(norm.isf(float(p["family_p"]) / (2 * n_m1)))
    z_i1 = float(norm.isf(float(p["family_p"]) / (2 * n_i1)))
    zmax_all, ok1 = 0.0, True
    data = {"rows": []}
    M2 = {}
    sign_frac = {}
    for m in ms:
        EA = np.array([means[(m, round(float(y), 9), op[0][0])][1] for y in xd])
        EB = np.array([means[(m, round(float(y), 9), op[1][0])][1] for y in xd])
        EF = 0.5 * j0(m * np.sqrt(td ** 2 - xd ** 2))
        Iex = 2.0 * EA * EB
        for rho in rhos:
            c = chunks[(m, rho)]
            KA, KB, KF = (np.asarray(c[f]) for f in ("A", "B", "full"))
            R = KA.shape[0]
            se = lambda K: K.std(0, ddof=1) / math.sqrt(R)
            zA, zB = (KA.mean(0) - EA) / se(KA), (KB.mean(0) - EB) / se(KB)
            zF = (KF.mean(0) - EF) / se(KF)
            zmax = float(max(np.max(np.abs(zA)), np.max(np.abs(zB))))
            zmax_all = max(zmax_all, zmax)
            ok1 &= float(np.max(np.abs(zF))) <= z_i1
            I = 2.0 * KA * KB
            m2 = float(np.median(np.sqrt(np.mean((I - Iex) ** 2, axis=1))) / np.sqrt(np.mean(Iex ** 2)))
            M2[(m, rho)] = m2
            sdI = I.std(0, ddof=1)
            strong = np.abs(Iex) > 3.0 * sdI
            sf = float(np.median(np.mean(np.sign(I[:, strong]) == np.sign(Iex[strong]), axis=1))) if strong.any() \
                else float("nan")
            sign_frac[(m, rho)] = (sf, int(strong.sum()))
            lines.append(f"  m {m:g} rho {rho:g} (N ~{np.mean(c['N']):.0f}): M1 max |z| A/B {np.max(np.abs(zA)):.2f}/"
                         f"{np.max(np.abs(zB)):.2f} (chi2/n {np.mean(zA ** 2):.2f}/{np.mean(zB ** 2):.2f}); I1 full max "
                         f"|z| {np.max(np.abs(zF)):.2f}; M2 {m2:.3f}; sign fraction {sf:.2f} on {int(strong.sum())} "
                         f"strong positions")
            data["rows"].append({"m": m, "rho": rho, "zA": zA.tolist(), "zB": zB.tolist(), "zF": zF.tolist(),
                                 "meanA": KA.mean(0).tolist(), "meanB": KB.mean(0).tolist(), "EA": EA.tolist(),
                                 "EB": EB.tolist(), "meanI": I.mean(0).tolist(), "Iex": Iex.tolist(), "M2": m2,
                                 "sdI": sdI.tolist(), "sign_frac": sf})
    inst["I1"] = ok1
    lines.append(f"  I1 K_full against J0/2: {'OK' if ok1 else 'FAILS'} (all |z| <= {z_i1:.2f}, family-wise "
                 f"{p['family_p']:g} over {n_i1})")
    expo = {}
    for m in ms:
        if len(rhos) >= 2:
            sl = np.polyfit(np.log(rhos), np.log([M2[(m, r)] for r in rhos]), 1)[0]
            expo[m] = -float(sl)
            lines.append(f"  M2 exponent at m {m:g}: {expo[m]:.3f} (band {p['band']})")
    sf_top = [sign_frac[(m, max(rhos))][0] for m in ms]
    sf_judged = [sign_frac[(m, max(rhos))][0] for m in ms if sign_frac[(m, max(rhos))][1] >= int(p["sign_min_pos"])]
    nA, nB = np.asarray(null["A"]), np.asarray(null["B"])
    if nA.size:
        lines.append(f"  null (b > 0, m {nm:g}, rho {nr:g}): min over y of the mean cross term {np.min((2 * nA * nB).mean(0)):+.4f}, "
                     f"fraction of negative cross terms {np.mean(2 * nA * nB < 0):.3f} (reported)")
    lo_b, hi_b = (float(v) for v in p["band"])
    if not all(inst.values()):
        status = "INSTRUMENT_FAILED"
    elif zmax_all > float(p["z_fail"]) or any(e < float(p["fail_below"]) for e in expo.values()):
        status = "FAILED"
    elif zmax_all <= z_m1 and all(lo_b <= e <= hi_b for e in expo.values()) and sf_judged and \
            all(s >= float(p["sign_frac"]) for s in sf_judged):
        status = "PASSED"
    else:
        status = "UNDECIDED"
    lines.append(f"  M1 max |z| over all {zmax_all:.2f} (pass {z_m1:.2f}, family-wise {p['family_p']:g} over {n_m1}; "
                 f"fail {p['z_fail']:g}); sign fractions at the highest density "
                 f"{[('%.2f on %d' % sign_frac[(m, max(rhos))]) for m in ms]} (judged where >= {p['sign_min_pos']} "
                 f"strong positions: {len(sf_judged)} of {len(ms)} m)")
    lines.append(f"cost: {time.time() - t0:.0f} s")
    data.update({"instrument": inst, "exponents": {f"{m:g}": e for m, e in expo.items()}, "mirror": mirror,
                 "completeness": comp})
    return Result(status, lines, data)
