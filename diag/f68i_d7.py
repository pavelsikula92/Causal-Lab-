"""
F6.8i-dev, step D7 (development, decides nothing): the age term of the cusp region at fixed gamma, Q(gamma, eps).
docs/derivations/f68i_dev.md section 12; decision 70 (the fixed-gamma form).

Decision 70 judges lim_{gamma -> 0} int d eps at fixed gamma, not int d eps lim_{gamma -> 0} (the Psi tail of D5). D5
showed that the normal-form window of the cusp shrinks with eps. At fixed gamma the patch of the cusp term
(sigma ~ gamma^(4/7)) then outgrows the window beyond some eps_max(gamma), and the cusp law
Q = C Psi (2 pi)^-1 gamma^(11/7) stops holding. This script measures where, by computing the patch integral with the
exact needle (no normal form in the values) at fixed gamma along eps:

    Q(gamma, eps) = int dp int dtheta/(2 pi) J,     J = int ds g0(s^2 A(c = gamma s)),

on the patch layout of F6.8j (f68i_d2d.patch_nodes: f68i_d2b_nf rows, sig_hat in [-16, 16], tau >= 0 doubled, the
sig tails from a power fit), mapped with the cusp constants of D5. It reports R = Q / (C Psi (2 pi)^-1 gamma^(11/7)) and
the same patch on the normal form (R_nf, the quadrature factor 0.9935 of F6.8j). R -> R_nf means the cusp law holds at
that (gamma, eps).

The needle is f68i_d6.Needle (memory-light families; nv rays per family chosen by eps, f68i_dev section 11).
Nothing of f68i_d2d or the frozen F6.8j test is changed; the functions used from f68i_d2d are pure.

Usage:  python -m diag.f68i_d7 --eps 50,70,100,140,200 --gammas 1e-3,2.5e-4,6.25e-5 --workers 8
Rows are cached (diag/out/f68i_d7_cache), so an interrupted run continues.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

from diag import f68f_common as Cm
from diag import f68f_1b_exact as EX
from diag import f68i_d2b_nf as NF
from diag import f68i_d2d as D2D
from diag import f68i_d6 as D6
from diag.f68i_d2b_nf import g0

NAME = "f68i_d7"
# cusp constants (p_c*, sig', tau', N'_0 in the units of D5 and F6.8j, Psi) from D5, record
# diag/out/f68i_d5_20261208T093536Z (eps 30 ... 140); eps 200 from f68i_dev section 11 (rough: tau' not converged)
# eps 30: the frozen constants of F6.8j (phases/F6_order_dynamics/F6_08j_cusp_term.py), so that the control
# reproduces its record 20261202T015023Z_eps30_seed0_952f4107 (gamma 0.001: Q -1.40601983e-09, Q/Q_nf 1.00011513)
_F68J30 = (5.202346198, 2.2020612018819463, 5.295576450940428, 1.472556)
CONST = {30.0: _F68J30 + (1.0 / (_F68J30[1] * _F68J30[2] * _F68J30[3] ** (9 / 7)),),
         50.0: (5.811681318, 2.62198, 4.22102, 1.762848, 0.043590),
         70.0: (6.038334303, 2.87998, 3.44553, 2.067275, 0.039613),
         100.0: (6.175286540, 3.15929, 2.61194, 2.573616, 0.035942),
         140.0: (6.240043070, 3.43935, 1.86967, 3.372912, 0.032576),
         200.0: (6.2695959, 3.7606, 1.18, 4.86, 0.0296)}
ROUGH = {200.0}


def nv_for(eps):
    """Rays per family (f68i_dev section 11): 8001 suffices to eps 100 (checked against 64001 at 50 and 100)."""
    return 8001 if eps <= 100 else (32001 if eps <= 140 else 64001)


def repaired(eps):
    """From eps 200 the needle needs dense slope clusters and one psi window per ray (f68i_dev section 15)."""
    return eps >= 200


def J_phase(eps, p, th, gam, guide=0.0, pre=None, nv=8001):
    """As f68i_d2d.J_phase for one gamma, with the d6 needle."""
    rep = repaired(eps)
    N = D6.Needle(eps, p, th, gam * D2D.S_CAP, guide, pre=pre, nv=nv, dense=rep, split=rep)
    se = 6.0
    for _ in range(2):
        a = N.A([gam * se])[0]
        se = min(D2D.S_CAP, 1.1 * math.sqrt(D2D.V_END / a))
    s, w = D2D.s_panels(se, [gp / gam for gp in N.gaps if gp > 0.0])
    A = N.A(gam * s)
    return {"J": float(np.sum(w * g0(s * s * A))), "v_end": float(s[-1] ** 2 * A[-1]), "minPhi": N.worst,
            "nray": N.nray}


def _with_const(eps):
    """f68i_d2d.patch_nodes reads its constants from D2D.CUSPS; set this eps there (in this process only)."""
    D2D.CUSPS[eps] = CONST[eps]


def row_job(eps, gam, i):
    _with_const(eps)
    pc, sp, tp, Np, _ = CONST[eps]
    row = D2D.patch_nodes(eps, gam)[i]
    p = row["p"]
    ths = [(-p / 2 + t / tp) % (2 * math.pi) for t in row["tau"]]
    t0 = time.time()
    pre = D2D.rays_row(eps, p, ths, gam * D2D.S_CAP)
    nv = nv_for(eps)
    Jx, guides, nray, minphi = [], [], [], []
    for th, pr in zip(ths, pre):
        r = None
        for g in (0.0, D2D.GUIDE, 8.0):
            try:
                r = J_phase(eps, p, th, gam, guide=g, pre=pr, nv=nv)
                guides.append(g)
                break
            except RuntimeError:
                continue
        if r is None:
            raise RuntimeError(f"every guide refused at p {p}, theta {th}")
        Jx.append(r["J"])
        nray.append(r["nray"])
        minphi.append(r["minPhi"])
    gn = gam / math.sqrt(Np)
    Jn = [Np ** -0.5 * NF.J(row["sig"], t, gn) for t in row["tau"]]
    return {"J": Jx, "J_nf": Jn, "guide": guides, "nray": nray, "minPhi": minphi, "nv": nv,
            "seconds": time.time() - t0}


CODE = Cm.code_md5([os.path.abspath(__file__), D6.__file__, D2D.__file__, EX.__file__, NF.__file__])


def job(arg):
    eps, gam, i = arg
    try:
        return arg, Cm.cached(NAME, CODE, row_job, (eps, gam, i))
    except RuntimeError as err:
        return arg, {"error": str(err)}


def summarise(eps, gam, vals):
    _with_const(eps)
    rows = D2D.patch_nodes(eps, gam)
    bad = [i for i, v in enumerate(vals) if "error" in v]
    if bad:
        return {"eps": eps, "gamma": gam, "error": f"rows {bad} failed: {vals[bad[0]]['error']}"}
    for r, v in zip(rows, vals):
        r["J"], r["J_nf"] = v["J"], v["J_nf"]
    ex = D2D.patch_sum(rows, "J")
    nf = D2D.patch_sum(rows, "J_nf")
    pred = D2D.C_CUSP * CONST[eps][4] / (2 * math.pi) * gam ** (11 / 7)
    return {"eps": eps, "gamma": gam, "Q": ex["total"], "Q_core": ex["core"], "Q_nf": nf["total"], "pred": pred,
            "R": ex["total"] / pred, "R_nf": nf["total"] / pred, "R_q": ex["total"] / nf["total"],
            "tails": ex["tails"],
            "guides": sorted(set(g for v in vals for g in v["guide"])), "max_nray": max(max(v["nray"]) for v in vals),
            "min_minPhi": min(min(v["minPhi"]) for v in vals), "nv": vals[0]["nv"],
            "row_seconds": sum(v.get("seconds", 0.0) for v in vals)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eps", default="50,70,100,140,200")
    ap.add_argument("--gammas", default="1e-3,2.5e-4,6.25e-5")
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--rows", default="", help="smoke only: a subset of row indices (the summary is then partial)")
    a = ap.parse_args()
    epss = [float(x) for x in a.eps.split(",")]
    gams = [float(x) for x in a.gammas.split(",")]
    for e in epss:
        if e not in CONST:
            raise SystemExit(f"no cusp constants for eps {e}")
    _with_const(epss[0])
    nrow = len(D2D.patch_nodes(epss[0], gams[0]))
    idx = [int(x) for x in a.rows.split(",")] if a.rows else list(range(nrow))
    jobs = [(e, g, i) for e in epss for g in gams for i in idx]
    # the expensive eps first, so that the pool ends together
    jobs.sort(key=lambda j: -j[0])
    t0 = time.time()
    res = {}
    with Pool(a.workers) as pool:
        for k, (arg, v) in enumerate(pool.imap_unordered(job, jobs), 1):
            res[tuple(arg)] = v
            print(f"  [{time.time() - t0:.0f} s] {k}/{len(jobs)} eps {arg[0]:g} gamma {arg[1]:g} row {arg[2]}"
                  + (f" ERROR {v['error']}" if "error" in v else f" ({v['seconds']:.0f} s)"),
                  file=sys.stderr, flush=True)
    L = ["F6.8i-dev D7: the cusp patch at fixed gamma with the exact needle (development, decides nothing; "
         "f68i_dev section 12)", f"code md5 {CODE}", ""]
    out = []
    for e in epss:
        for g in gams:
            vals = [res[(e, g, i)] for i in idx]
            if a.rows:
                out.append({"eps": e, "gamma": g, "rows": idx, "values": vals})
                L.append(f"eps {e:g} gamma {g:g}: smoke rows {idx}: J {[v.get('J') for v in vals]}")
                continue
            s = summarise(e, g, vals)
            out.append(s)
            if "error" in s:
                L.append(f"eps {e:g} gamma {g:g}: {s['error']}")
            else:
                L.append(f"eps {e:g}{' (rough constants)' if e in ROUGH else ''} gamma {g:g}: Q {s['Q']:.6e}  "
                         f"pred {s['pred']:.6e}  Q/Q_nf {s['R_q']:.6f}  R {s['R']:.5f}  R_nf {s['R_nf']:.5f}  core {s['Q_core']:.4e}  "
                         f"tails p {s['tails'][-1]['p']:.2f} / {s['tails'][1]['p']:.2f}  guides {s['guides']}  "
                         f"max rays {s['max_nray']}  min Phi {s['min_minPhi']:.1e}  nv {s['nv']}")
    L.append(f"total {time.time() - t0:.0f} s")
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    base = os.path.join(Cm.OUT, f"{NAME}_{stamp}")
    with open(base + ".json", "w") as fh:
        json.dump({"code": CODE, "const": {str(k): v for k, v in CONST.items()}, "results": out}, fh, indent=1)
    with open(base + ".txt", "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))
    print(f"saved {base}.txt")


if __name__ == "__main__":
    main()
