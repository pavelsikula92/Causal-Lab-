"""
Q.3 -- third-order interference of the chain propagator on a thick three-strip screen (1+1)
==========================================================================================

Card docs/quantum/Q3_card_draft.md, draft 2 (accepted by the author 4 Dec, decision 62). Engine diag/q3_dev.py (numba),
sprinkling diag/q2_dev.py.

Geometry (t, x): source (0, 0); slab t in [t_s, t_s + h], t_s = 1; strips A, B, C = [-0.34, -0.26], [-0.04, 0.04],
[0.26, 0.34] (gap 0.22); detectors (2.2, x_j), x_j = -0.6 ... 0.6 (25), the centre judged. For an open set X a chain is
transmitted if its slab elements lie in strips of X and its relations cross both faces inside strips of X.
K = aC(1 - abC)^-1 (a = 1/2, b = -m^2/rho). mu(X) = K_X^2;
I2 = mu(AB) - mu(A) - mu(B);  I3 = mu(ABC) - mu(AB) - mu(BC) - mu(AC) + mu(A) + mu(B) + mu(C).

Split (card section 6): E[I3] = I3(E K) + cov, cov = sum_X w_X Var(K_X), w = +1 (A, B, C, ABC), -1 (AB, BC, AC).
I3(E K) is estimated without bias by Kbar^2 - s^2/R, cov by the sample variances; SE by bootstrap over realisations.

Criterion (card draft 2), per h above the gap (0.5, 0.8), at the centre:
- the covariance part is fitted by weighted least squares cov(rho) = c0 + c1/rho over the densities;
- PASSED if |c0| <= 3 SE(c0) and SE(c0) <= tol_res * |I2| (the continuum limit of the term the order adds is zero to
  1 % of I2), and I2 is non-zero beyond 5 SE at every density;
- FAILED if |c0| > 5 SE(c0) and |c0| > tol_res * |I2|, or I2 is within 5 SE of zero at some density;
- UNDECIDED otherwise. The test verdict is PASSED only if both h pass, FAILED if either fails.
Reported: E[I3], I3(E K), cov per (h, rho) and per detector; the exponent of |cov| where it is resolved;
kappa_geom = I3(E K)/|I2|; the multi-strip amplitude; the control h = 0.2 (below the gap, I3 = 0 identically).
Instruments: I1 thin screen h = 0: |I3| <= 1e-12 max mu on every realisation; I2 Q.2 reproduced: with h = 0 the
classes A, B of q3_dev equal the crossing classes of q2_dev to 1e-12; I3 completeness: one strip covering every x
gives the full K of q2_dev to 1e-12 (h 0.8); I4 mirror x -> -x permutes the seven K_X (A <-> C) to 1e-12;
I5 I3(E K) is the same at every density (max |I3EK(rho) - weighted mean| <= 3 SE).
Null (reported): non-negative weights b = +m^2/rho.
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
from core.testing import Result
from core.stats.parallel import parallel_map
from diag import q2_dev as QD
from diag import q3_dev as Q3

TEST = {
    "id": "Q.3",
    "phase": "Q",
    "title": "Third-order interference of the chain propagator on a thick three-strip screen (1+1)",
    "theory_part": "the quantum section (decision 49): Sorkin's hierarchy for amplitudes over chains of the order",
    "question": "On a thick three-strip screen, does the order add third-order interference beyond the continuum path "
                "sum of the same screen: does E[I3] - I3(E K) vanish as rho grows?",
    "method": "thick slab with three spacetime strips; seven forward recursions with masks (numba); split of E[I3] into "
              "I3 of the mean amplitudes and the covariance part; m = 5; h = 0.2, 0.5, 0.8; rho = 500 ... 8000",
    "prediction": "the covariance part falls as 1/rho with a zero continuum limit; I3(E K) is density-independent and "
                  "non-zero above the strip gap (the non-classical paths of the screen)",
    "criterion": "per h in (0.5, 0.8): fit cov = c0 + c1/rho; PASSED if |c0| <= 3 SE and SE <= 0.01 |I2| and I2 > 5 SE; "
                 "FAILED if |c0| > 5 SE and |c0| > 0.01 |I2|, or I2 within 5 SE; else UNDECIDED; INSTRUMENT_FAILED if "
                 "I1-I5 fails",
    "null_model": "non-negative weights b = +m^2/rho (reported)",
    "level": "calibration",
    "meters": [],
    "depends_on": ["Q.1", "Q.2"],
    "params": {"m": 5.0, "hs": [0.2, 0.5, 0.8], "judged_h": [0.5, 0.8], "rhos": [500.0, 1000.0, 2000.0, 4000.0, 8000.0],
               "reps": 4000, "chunk": 100, "ts": 1.0, "td": 2.2, "xd": [-0.6, 0.6, 25],
               "strips": [[-0.34, -0.26], [-0.04, 0.04], [0.26, 0.34]], "base": 63000, "n_boot": 400,
               "n_i2": 5.0, "n_c0_pass": 3.0, "n_c0_fail": 5.0, "tol_res": 0.01, "n_i5": 3.0,
               "inst_rho": 2000.0, "inst_reps": 20, "tol_exact": 1e-12,
               "null_rho": 2000.0, "null_reps": 200, "cache": True},
    "quick": {"rhos": [250.0, 500.0, 1000.0], "reps": 200, "chunk": 50, "xd": [-0.6, 0.6, 5], "n_boot": 100,
              "inst_rho": 500.0, "inst_reps": 4, "null_reps": 20, "cache": False},
    "estimate": "dominated by rho 8000 (~2.4 s per realisation per h in Claude's workspace, N ~28 000): ~11 CPU-h; "
                "cached by chunk in diag/out/Q3_cache",
}

W = np.array([1.0, 1.0, 1.0, -1.0, -1.0, -1.0, 1.0])           # I3 weights in the order of Q3.SETS
_FILE = Path(__file__).resolve()
_CACHE = _FILE.parents[2] / "diag" / "out" / "Q3_cache"


def _code():
    return {f: provenance.sha256_file(Path(m.__file__)) for f, m in (("QD", QD), ("Q3", Q3))} | \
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
    return float(p["ts"]), np.full(xd.size, float(p["td"])), xd, [tuple(s) for s in p["strips"]]


def _seed(p, tag, h, rho, r):
    return int(derive_seed(int(p["base"]), tag, float(p["m"]), float(h), float(rho), int(r)))


def chunk_task(h, rho, r0, r1, sign, p):
    """K_X at every detector for realisations r0..r1-1: list of (nd, 7)."""
    ts, td, xd, st = _geom(p)
    tag = "Q.3" if sign < 0 else "Q.3-null"
    out = {"K": [], "N": []}
    for r in range(r0, r1):
        N, kd = Q3.measures(float(p["m"]), rho, ts, h, st, td, xd, _seed(p, tag, h, rho, r), sign)
        out["K"].append(kd.tolist())
        out["N"].append(int(N))
    return out


def instrument_task(p):
    """I1 thin screen, I2 against q2_dev, I3 one covering strip against the full K, I4 mirror."""
    ts, td, xd, st = _geom(p)
    m, rho = float(p["m"]), float(p["inst_rho"])
    b = -m * m / rho
    lo = np.array([s[0] for s in st]); hi = np.array([s[1] for s in st])
    sets = np.array(Q3.SETS, np.int64)
    i1 = i2 = i3 = i4 = 0.0
    for r in range(int(p["inst_reps"])):
        t, x = QD.sprinkle(rho, td, xd, _seed(p, "Q.3-inst", 0.0, rho, r))
        # I1: thin screen, I3 = 0 identically
        k0 = Q3.kernel(t, x, ts, 0.0, lo, hi, b, sets, td, xd)
        mu = k0 ** 2
        i1 = max(i1, float(np.max(np.abs(mu @ W)) / max(np.max(mu), 1e-300)))
        # I2: classes A and B of the thin screen = the crossing classes of Q.2 with openings (A, B)
        _, kq = QD._kernel_all(t, x, ts, lo[:2].copy(), hi[:2].copy(), b, td, xd)
        i2 = max(i2, float(np.max(np.abs(k0[:, 0] - kq[:, 1]))), float(np.max(np.abs(k0[:, 1] - kq[:, 2]))))
        # I3: one strip covering every x (thick slab) = the full K
        big = np.array([-1e9]), np.array([1e9])
        kb = Q3.kernel(t, x, ts, 0.8, big[0], big[1], b, np.array([1], np.int64), td, xd)
        i3 = max(i3, float(np.max(np.abs(kb[:, 0] - kq[:, 0]))))
        # I4: mirror x -> -x maps A <-> C; sets (A, B, C, AB, BC, AC, ABC) -> (C, B, A, BC, AB, AC, ABC)
        k1 = Q3.kernel(t, x, ts, 0.8, lo, hi, b, sets, td, xd)
        lo2, hi2 = -hi[::-1].copy(), -lo[::-1].copy()
        k2 = Q3.kernel(t, -x, ts, 0.8, lo2, hi2, b, sets, td, -xd)
        perm = [2, 1, 0, 4, 3, 5, 6]
        i4 = max(i4, float(np.max(np.abs(k1 - k2[:, perm]))))
    return {"I1": i1, "I2": i2, "I3": i3, "I4": i4}


def _dispatch(kind, args, p, use_cache):
    if kind == "chunk":
        return _cached("chunk", list(args) + [{k: p[k] for k in ("m", "ts", "td", "xd", "strips", "base")}],
                       lambda: chunk_task(*args, p), use_cache)
    if kind == "inst":
        return instrument_task(p)
    raise ValueError(kind)


def split(K, n_boot, seed=1):
    """K: (R, 7) at one detector. E[I3], I3(E K), cov, E[I2(A,B)] with bootstrap SE."""
    R = K.shape[0]

    def parts(Kr):
        kb, v = Kr.mean(0), Kr.var(0, ddof=1)
        mu = Kr ** 2
        return np.array([float(mu.mean(0) @ W), float((kb ** 2 - v / R) @ W), float(v @ W),
                         float((mu[:, 3] - mu[:, 0] - mu[:, 1]).mean())])

    est = parts(K)
    rng = np.random.default_rng(seed)
    bs = np.array([parts(K[rng.integers(0, R, R)]) for _ in range(n_boot)])
    return est, bs.std(0, ddof=1)


def fit_c0(rhos, cov, se):
    """Weighted least squares cov = c0 + c1/rho: (c0, SE c0, c1)."""
    x = 1.0 / np.asarray(rhos)
    A = np.vstack([np.ones_like(x), x]).T
    w = 1.0 / np.asarray(se) ** 2
    M = A.T @ (A * w[:, None])
    c = np.linalg.solve(M, A.T @ (w * np.asarray(cov)))
    C = np.linalg.inv(M)
    return float(c[0]), float(math.sqrt(C[0, 0])), float(c[1])


def run(p, ctx):
    t0 = time.time()
    use_cache = bool(p["cache"]) and not ctx.quick
    ts, td, xd, st = _geom(p)
    hs = [float(h) for h in p["hs"]]
    rhos = [float(r) for r in p["rhos"]]
    reps, ch = int(p["reps"]), int(p["chunk"])
    jobs = [("inst", (), p, False)]
    for rho in sorted(rhos, reverse=True):
        for h in hs:
            for r0 in range(0, reps, ch):
                jobs.append(("chunk", (h, rho, r0, min(reps, r0 + ch), -1.0), p, use_cache))
    nr = float(p["null_rho"])
    for r0 in range(0, int(p["null_reps"]), ch):
        jobs.append(("chunk", (0.8, nr, r0, min(int(p["null_reps"]), r0 + ch), 1.0), p, use_cache))
    res = parallel_map(_dispatch, jobs, ctx.workers, ctx.progress,
                       lambda i, r, d, n: f"[Q.3] task {d}/{n} ({time.time() - t0:.0f}s)")
    ins = res[0]
    K, Nn, null = {}, {}, []
    for (kind, args, *_), r in zip(jobs[1:], res[1:]):
        if args[4] > 0:
            null += r["K"]
            continue
        K.setdefault((args[0], args[1]), []).extend(r["K"])
        Nn.setdefault((args[0], args[1]), []).extend(r["N"])
    tol = float(p["tol_exact"])
    inst = {"I1": ins["I1"] <= tol, "I2": ins["I2"] <= tol, "I3": ins["I3"] <= tol, "I4": ins["I4"] <= tol}
    lines = [f"1+1 thick screen t_s {ts:g}, strips {st}, detectors t {td[0]:g}, x {xd[0]:g} ... {xd[-1]:g} ({xd.size}); "
             f"m {p['m']:g}; h {hs}; rho {rhos}; R {reps}",
             f"  I1 thin screen max |I3|/max mu {ins['I1']:.1e}; I2 classes vs q2_dev {ins['I2']:.1e}; I3 covering strip "
             f"vs full K {ins['I3']:.1e}; I4 mirror {ins['I4']:.1e} (tol {tol:g}) -> "
             + ", ".join(f"{k} {'OK' if inst[k] else 'FAILS'}" for k in ("I1", "I2", "I3", "I4"))]
    c = int(np.argmin(np.abs(xd)))
    data = {"rows": [], "fits": {}, "instrument_values": ins}
    lines.append("  h     rho     N       E[I3]                 I3(E K)               cov                   "
                 "E[I2](A,B)            multi amp")
    tab = {}
    for h in hs:
        for rho in rhos:
            Kh = np.asarray(K[(h, rho)])                      # (R, nd, 7)
            est, se = split(Kh[:, c, :], int(p["n_boot"]))
            tab[(h, rho)] = (est, se)
            multi = float((Kh[:, c, 6] - Kh[:, c, 0] - Kh[:, c, 1] - Kh[:, c, 2]).mean())
            prof = []
            for j in range(xd.size):
                Kj = Kh[:, j, :]
                prof.append([float((Kj ** 2).mean(0) @ W), float((Kj.mean(0) ** 2 - Kj.var(0, ddof=1) / Kj.shape[0]) @ W),
                             float(Kj.var(0, ddof=1) @ W)])
            lines.append(f"  {h:<5g} {rho:<7g} {np.mean(Nn[(h, rho)]):<7.0f} {est[0]:+.3e} +- {se[0]:.1e}  "
                         f"{est[1]:+.3e} +- {se[1]:.1e}  {est[2]:+.3e} +- {se[2]:.1e}  {est[3]:+.3e} +- {se[3]:.1e}  "
                         f"{multi:+.2e}")
            data["rows"].append({"h": h, "rho": rho, "est": est.tolist(), "se": se.tolist(), "multi": multi,
                                 "profile_EI3_I3EK_cov": prof, "N_mean": float(np.mean(Nn[(h, rho)]))})
    # I5: I3(E K) density-independent, per h
    i5 = True
    for h in hs:
        v = np.array([tab[(h, r)][0][1] for r in rhos]); s = np.array([tab[(h, r)][1][1] for r in rhos])
        if np.all(s == 0):
            continue
        s = np.where(s > 0, s, np.min(s[s > 0]) if np.any(s > 0) else 1.0)
        wm = float(np.sum(v / s ** 2) / np.sum(1 / s ** 2))
        dev = float(np.max(np.abs(v - wm) / s))
        i5 &= dev <= float(p["n_i5"])
        lines.append(f"  I5 h {h:g}: I3(E K) weighted mean {wm:+.3e}, max deviation {dev:.2f} SE (tol {p['n_i5']:g})")
    inst["I5"] = i5
    # judged
    verdicts = {}
    for h in [float(x) for x in p["judged_h"]]:
        cov = [tab[(h, r)][0][2] for r in rhos]; scov = [tab[(h, r)][1][2] for r in rhos]
        c0, sc0, c1 = fit_c0(rhos, cov, scov)
        i2 = [tab[(h, r)][0][3] for r in rhos]; si2 = [tab[(h, r)][1][3] for r in rhos]
        i2_ok = all(abs(a) > float(p["n_i2"]) * b for a, b in zip(i2, si2))
        i2_top = abs(i2[int(np.argmax(rhos))])
        res_ok = sc0 <= float(p["tol_res"]) * i2_top
        if not i2_ok or (abs(c0) > float(p["n_c0_fail"]) * sc0 and abs(c0) > float(p["tol_res"]) * i2_top):
            v = "FAILED"
        elif abs(c0) <= float(p["n_c0_pass"]) * sc0 and res_ok:
            v = "PASSED"
        else:
            v = "UNDECIDED"
        verdicts[h] = v
        resolved = [(r, a) for r, a, b in zip(rhos, cov, scov) if abs(a) > 3 * b]
        expo = (-float(np.polyfit(np.log([r for r, _ in resolved]), np.log([abs(a) for _, a in resolved]), 1)[0])
                if len(resolved) >= 2 else float("nan"))
        kg = tab[(h, max(rhos))][0][1] / i2_top
        lines.append(f"  h {h:g}: cov = c0 + c1/rho: c0 {c0:+.2e} +- {sc0:.1e} ({abs(c0) / sc0:.1f} SE; SE/|I2| "
                     f"{sc0 / i2_top:.1e}, tol {p['tol_res']:g}), c1 {c1:+.2e}; I2 beyond {p['n_i2']:g} SE at every rho: "
                     f"{i2_ok}; exponent of |cov| where resolved {expo:.2f} ({len(resolved)} densities); "
                     f"kappa_geom {kg:+.3f} -> {v}")
        data["fits"][f"{h:g}"] = {"c0": c0, "se_c0": sc0, "c1": c1, "i2_ok": i2_ok, "expo": expo, "kappa_geom": kg,
                                  "verdict": v}
    # control below the gap
    gap = min(b[0] - a[1] for a, b in zip(st[:-1], st[1:]))
    for h in hs:
        if h < gap:
            mx = max(float(np.max(np.abs((np.asarray(K[(h, r)]) ** 2) @ W))) for r in rhos)
            lines.append(f"  control h {h:g} (below the gap): max |I3| per realisation {mx:.1e} (reported)")
    if null:
        Kn = np.asarray(null)[:, c, :]
        est, se = split(Kn, int(p["n_boot"]))
        lines.append(f"  null (b > 0, h 0.8, rho {nr:g}): E[I3] {est[0]:+.3e} +- {se[0]:.1e}, I3(E K) {est[1]:+.3e}, "
                     f"cov {est[2]:+.3e} +- {se[2]:.1e}, E[I2] {est[3]:+.3e} (reported)")
    if not all(inst.values()):
        status = "INSTRUMENT_FAILED"
    elif "FAILED" in verdicts.values():
        status = "FAILED"
    elif all(v == "PASSED" for v in verdicts.values()):
        status = "PASSED"
    else:
        status = "UNDECIDED"
    lines.append(f"cost: {time.time() - t0:.0f} s")
    data.update({"instrument": inst, "verdicts": {f"{h:g}": v for h, v in verdicts.items()}})
    return Result(status, lines, data)
