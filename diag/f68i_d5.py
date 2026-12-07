"""
F6.8i-dev, step D5 (development, decides nothing): the cusp factor Psi(eps) of the first arrival beyond 4 pi^2.
docs/derivations/f68i_dev.md section 8.

Beyond 4 pi^2 new symmetric cusps (5 -> 3, 7 -> 5) are born at p = 0, but they join rays of high action; the first
arrival keeps one cusp (3 -> 1 at p_c1 on theta = -p/2). The cusp part of the static response of an old field is then
finite if and only if int^oo eps^(-1/2) Psi(eps) d eps converges (Psi falling faster than eps^(-1/2)). This file
computes Psi(eps) = 1 / (sig' tau' N'_0^(9/7)) on a grid of eps with the method of F6.8j's constants:

- the census (as f68i_d2c): ray counts on theta = -p/2 and -p/2 + pi on a p list; every change bisected; for each
  3 -> 1 change on theta = -p/2 the action spread of the three lowest rays at p_c - D (they must be the first arrival)
  and, for every other change, how far above the first arrival the merging rays lie; the cut loci over 128 phases at
  p_c / 2 off the symmetric line (f68f_1b_cut);
- sig' from the fit of f68i_d2c on Delta in {4D, 2D, D, D/2}; tau' at Delta in {D/2, D/4, D/8} extrapolated to
  Delta -> 0 linearly from the last two (as f68i_d2c) and quadratically from all three (the difference is reported;
  at eps 140 tau' still moves by 10 % between D/2 and D/4, f68i_dev section 8);
- N'(q) at p = p_c + dp (dp around the shift of the sig fit) on the q grid of f68i_d2d_pc with the exact needle of
  f68i_d2d (guide rays 0, 3, 8, 12, 16, 24 W tried in turn: the valley at the cusp is wide at large eps); p_c* and N'_0 as in
  f68i_d2d_pc;
- Psi with tau' quadratic (main) and linear (reported), N'_0.

    python -m diag.f68i_d5 --eps 30,50,70,100,140,200,280,400 --workers 8
eps 30 is the control: F6.8j's constants there are p_c* 5.202346198, sig' 2.20206, tau' 5.29558, N'_0 1.472556,
Psi 0.052139. Output diag/out/f68i_d5_<UTC time>.json and .txt.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
import warnings
from datetime import datetime, timezone
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, curve_fit, minimize_scalar

from diag import f68f_1b as B
from diag import f68f_1b_cut as CUT
from diag import f68f_common as C
from diag import f68i_d2c as D2C
from diag import f68i_d2d as D2D
from diag.f68i_d2a import nrays

P_SCAN = [0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 14.0]
QS = np.array([0.0625, 0.044, 0.031, 0.0221, 0.0156, 0.011, 0.0078, 0.0055, 0.0039, 0.00276, 0.00195, 0.00138,
               0.00098, 0.00069])
GUIDES = [0.0, 3.0, 8.0, 12.0, 16.0, 24.0]
GUIDE_TOL = 1e-3   # relative spread of N'(q) between guides above which a q is not trusted
BQ = 2 * quad(lambda x: (1 - x ** 4) ** 1.5, 0, 1, epsabs=1e-15, epsrel=1e-15)[0]
F68J_30 = {"p_c": 5.202346198, "sig_p": 2.2020612018819463, "tau_p": 5.295576450940428, "n0": 1.472556,
           "Psi": 0.052139}


DO_LOCI = True


def _set_scan(scan, do_loci=True):
    global P_SCAN, DO_LOCI
    P_SCAN = list(scan)
    DO_LOCI = bool(do_loci)


def tau_power_fit(x, t):
    """tau(x) = tau' + c x^alpha through three points (x decreasing); returns tau_p, tau_rate (alpha)."""
    g = lambda a: (x[0] ** a - x[1] ** a) * (t[1] - t[2]) - (x[1] ** a - x[2] ** a) * (t[0] - t[1])
    try:
        a = brentq(g, 0.05, 4.0, xtol=1e-12)
    except ValueError:
        return {"tau_p": float("nan"), "tau_rate": float("nan")}
    c = (t[0] - t[1]) / (x[0] ** a - x[1] ** a)
    return {"tau_p": float(t[2] - c * x[2] ** a), "tau_rate": float(a)}


def log(eps, msg, t0):
    print(f"  [eps {eps:g}, {time.time() - t0:.0f} s] {msg}", file=sys.stderr, flush=True)


def law(q, n0, a, b):
    return n0 + a * q ** b


def actions(eps, p, th):
    vv, S = CUT.rays(eps, p, th % (2 * math.pi))
    return np.sort(np.asarray(S, float))


def nprime_row(eps, p, guide):
    cs = QS ** 2 / 2
    N = D2D.Needle(eps, p, (-p / 2) % (2 * math.pi), float(cs.max()), guide)
    return N.A(cs) * cs ** 0.25 / (4 ** 0.25 * BQ), N.nray


def nprime_any(eps, p):
    err = None
    for g in GUIDES:
        try:
            y, n = nprime_row(eps, p, g)
            return y, n, g
        except RuntimeError as e:
            err = str(e)
    raise RuntimeError(f"every guide refused: {err}")


def eps_job(eps):
    warnings.filterwarnings("ignore")
    B.N_V = D2C.NV_FINE
    t0 = time.time()
    out = {"eps": eps, "scan": {}, "changes": [], "cusps": []}
    for line, lname in ((0.0, "0"), (math.pi, "pi")):
        cnt = [nrays(eps, p, -p / 2 + line) for p in P_SCAN]
        out["scan"][lname] = cnt
        log(eps, f"census line {lname}: {cnt}", t0)
        for i in range(len(P_SCAN) - 1):
            if cnt[i] != cnt[i + 1]:
                pc, err = D2C.bisect_change(eps, line, P_SCAN[i], P_SCAN[i + 1], cnt[i])
                log(eps, f"change {cnt[i]} -> {cnt[i + 1]} at p {pc:.7f}", t0)
                Sx = actions(eps, max(pc - 0.02, 1e-3), -max(pc - 0.02, 1e-3) / 2 + line)
                out["changes"].append({"line": lname, "p_c": pc, "err": err, "n_below": cnt[i],
                                       "n_above": cnt[i + 1], "S_below": Sx.tolist()})
    for ch in out["changes"]:
        if not (ch["line"] == "0" and ch["n_below"] == 3 and ch["n_above"] == 1):
            continue
        pc = ch["p_c"]
        Dl = min(0.05, pc / 20)
        rows = [D2C.geometry(eps, pc - dl) | {"delta": dl} for dl in (4 * Dl, 2 * Dl, Dl, Dl / 2, Dl / 4, Dl / 8)]
        cu = {"p_c": pc, "rows": rows, "fit": D2C.sig_fit(rows[:4])}
        log(eps, "geometry rows done", t0)
        t = [r.get("tau_p") for r in rows[3:]]
        if cu["fit"] and all(x is not None for x in t):
            cu["sig_p"] = cu["fit"]["sig_p"]
            shift = cu["fit"]["d"]
            # the true distance to the cusp is Delta + d (sig_fit); the census p_c can be off by d ~ 1e-4 at
            # large eps, so tau' is extrapolated in x = Delta + d, not in the nominal Delta
            x = np.array([g["delta"] + shift for g in rows[3:]])
            tt = np.array(t, float)
            cu["tau_p_lin"] = float(tt[2] - (tt[1] - tt[2]) * x[2] / (x[1] - x[2]))
            cu["tau_p_quad"] = float(sum(tt[i] * np.prod([x[j] / (x[j] - x[i]) for j in range(3) if j != i])
                                         for i in range(3)))
            cu |= tau_power_fit(x, tt)
            # the cusp lies at p_c + d: the needle is centred there
            dps = np.array([shift - 4e-6, shift - 2e-6, shift, shift + 2e-6, shift + 4e-6])
            Y, guides = [], []
            try:
                for dp in dps:
                    y, nr, g = nprime_any(eps, pc + dp)
                    Y.append(y)
                    guides.append(g)
                    log(eps, f"needle at dp {dp:+.2e}: guide {g}, N'(q_min) {y[-1]:.6f}", t0)
            except RuntimeError as e:
                cu["needle_error"] = str(e)
            else:
                # guide check at the centre: the q where every accepted guide agrees within GUIDE_TOL
                by_g = {}
                for g in GUIDES[:4]:
                    try:
                        by_g[g] = nprime_row(eps, pc + shift, g)[0].tolist()
                    except RuntimeError:
                        pass
                spread = np.zeros(QS.size)
                if len(by_g) > 1:
                    Gm = np.array(list(by_g.values()))
                    spread = (Gm.max(0) - Gm.min(0)) / np.abs(Gm).mean(0)
                bad = np.nonzero(spread > GUIDE_TOL)[0]
                n_ok = int(bad[0]) if bad.size else QS.size
                cu |= {"N_by_guide": {str(k): v for k, v in by_g.items()}, "guide_spread": spread.tolist(),
                       "q_trusted_min": float(QS[n_ok - 1]) if n_ok else None, "n_q_trusted": n_ok}
                log(eps, f"guides accepted {list(by_g)}; trusted q down to "
                         f"{QS[n_ok - 1] if n_ok else None} ({n_ok} of {QS.size})", t0)
                Y = np.array(Y)[:, :n_ok]
                qs = QS[:n_ok]
                if n_ok < 6:
                    cu["needle_error"] = f"only {n_ok} q trusted (guide spread > {GUIDE_TOL})"
                else:
                    A = np.vstack([np.ones_like(dps), dps]).T
                    coef = np.linalg.lstsq(A, Y, rcond=None)[0]

                    def resid(ds):
                        yy = coef[0] + ds * coef[1]
                        try:
                            pp, _ = curve_fit(law, qs, yy, p0=(yy[-1], 0.05, 1.0), maxfev=20000)
                        except RuntimeError:
                            return 1e9
                        return float(np.sum((law(qs, *pp) - yy) ** 2))

                    ds = minimize_scalar(resid, bounds=(dps.min(), dps.max()), method="bounded",
                                         options={"xatol": 1e-11}).x
                    yy = coef[0] + ds * coef[1]
                    cu |= {"p_c_star": pc + float(ds), "guides": guides, "Nq": yy.tolist(),
                           "N_lin": float(np.max(np.abs(A @ coef - Y))),
                           "N_tail_slope": float(math.log(yy[-1] / yy[-2]) / math.log(qs[-1] / qs[-2]))}
                    try:
                        pp, cv = curve_fit(law, qs, yy, p0=(yy[-1], 0.05, 1.0), maxfev=20000)
                    except RuntimeError as e:
                        cu["needle_error"] = f"N'(q) fit failed: {e}"
                    else:
                        n0 = float(pp[0])
                        cu |= {"N0": n0, "N0_se": float(math.sqrt(cv[0, 0])), "N_b": float(pp[2]),
                               "N_resid": float(np.max(np.abs(law(qs, *pp) - yy)))}
                        cu["Psi"] = 1.0 / (cu["sig_p"] * cu["tau_p"] * n0 ** (9 / 7))
                        cu["Psi_lin"] = 1.0 / (cu["sig_p"] * cu["tau_p_lin"] * n0 ** (9 / 7))
                        cu["Psi_quad"] = 1.0 / (cu["sig_p"] * cu["tau_p_quad"] * n0 ** (9 / 7))
        if "Psi" in cu:
            log(eps, f"Psi {cu['Psi']:.6f} (sig' {cu['sig_p']:.5f}, tau' {cu['tau_p']:.5f}, N'_0 {cu['N0']:.6f})", t0)
        if DO_LOCI:
            # last, because it is the slowest step at large eps (128 phases with many rays)
            loci = CUT.job(eps, pc / 2, B.N_TH)
            off = [l for l in loci if abs((l[0] + pc / 4 + math.pi) % (2 * math.pi) - math.pi) > 1e-3]
            cu |= {"loci_at_half": len(loci), "loci_off_symmetric": len(off)}
            log(eps, f"cut loci at p_c/2: {len(loci)} ({len(off)} off the symmetric line)", t0)
        out["cusps"].append(cu)
    out["seconds"] = time.time() - t0
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eps", type=str, default="30,50,70,100,140,200,280,400")
    ap.add_argument("--workers", type=int, default=0)
    ap.add_argument("--pscan", type=str, default="",
                    help="override the census p grid (smoke tests only; the default grid is the run grid)")
    ap.add_argument("--no-loci", action="store_true", help="skip the cut-locus count at p_c/2 (slow at large eps)")
    a = ap.parse_args()
    ap_loci = not a.no_loci
    global P_SCAN
    if a.pscan:
        P_SCAN = [float(x) for x in a.pscan.split(",")]
    t0 = time.time()
    code = C.code_md5([os.path.abspath(__file__), D2C.__file__, D2D.__file__, CUT.__file__, B.__file__])
    eps_list = [float(x) for x in a.eps.split(",")]
    L = ["F6.8i-dev D5: Psi(eps) of the first-arrival cusp beyond 4 pi^2 (development, decides nothing; "
         "docs/derivations/f68i_dev.md section 8)", f"code md5 {code}", f"p scan {P_SCAN}", ""]
    res = []
    with Pool(a.workers or os.cpu_count(), initializer=_set_scan, initargs=(P_SCAN, ap_loci)) as pool:
        for r in pool.imap_unordered(eps_job, sorted(eps_list, reverse=True)):
            res.append(r)
            e = r["eps"]
            L.append(f"eps {e:g} ({r['seconds']:.0f} s): counts on -p/2 {r['scan']['0']}; on -p/2 + pi {r['scan']['pi']}")
            for ch in r["changes"]:
                Sb = ch["S_below"]
                L.append(f"  change {ch['line']}: {ch['n_below']} -> {ch['n_above']} at p {ch['p_c']:.7f}; actions "
                         f"below (sorted, first 5): {[round(x, 4) for x in Sb[:5]]}")
            for cu in r["cusps"]:
                L.append(f"  first-arrival cusp p_c {cu['p_c']:.7f}: cut loci at p_c/2 "
                         f"{cu.get('loci_at_half', 'not counted')} ({cu.get('loci_off_symmetric', '-')} off the "
                         f"symmetric line)")
                for g in cu["rows"]:
                    if "sig" in g:
                        L.append(f"    Delta {g['delta']:.4f}: sig/Delta {g['sig'] / g['delta']:+.5f}  tau' {g['tau_p']:.5f}  "
                                 f"w/pred {g['w'] / g['w_pred']:.5f}  third gap {g['third_gap']:.3e}")
                if "Psi" in cu and "N0" in cu:
                    L.append(f"    sig' {cu['sig_p']:.5f} (shift {cu['fit']['d']:+.1e})  tau' {cu['tau_p']:.5f} "
                             f"(power fit, rate {cu['tau_rate']:.3f}; quadratic {cu['tau_p_quad']:.5f})  p_c* {cu['p_c_star']:.9f}  N'_0 {cu['N0']:.6f} "
                             f"(+- {cu['N0_se']:.1e}, b {cu['N_b']:.3f}, guides {cu['guides']})  => Psi "
                             f"{cu['Psi']:.6f} (tau' quadratic: {cu['Psi_quad']:.6f})")
                if "guide_spread" in cu:
                    L.append(f"    guides {list(cu['N_by_guide'])}: trusted q down to {cu['q_trusted_min']} "
                             f"({cu['n_q_trusted']} of {QS.size}); spread by q "
                             f"{[float(f'{x:.1e}') for x in cu['guide_spread']]}")
                if "Nq" in cu:
                    L.append(f"    N'(q) on trusted q: {[round(x, 5) for x in cu['Nq']]}; tail slope d ln N'/d ln q "
                             f"{cu['N_tail_slope']:+.4f}")
                if "needle_error" in cu:
                    L.append(f"    no Psi: {cu['needle_error']}")
            print(f"eps {e:g} done ({r['seconds']:.0f} s)", flush=True)
    res.sort(key=lambda r: r["eps"])
    L += ["", "Psi(eps) of the first-arrival cusp:"]
    pts = []
    for r in res:
        for cu in r["cusps"]:
            if "Psi" in cu:
                pts.append((r["eps"], cu["Psi"]))
                L.append(f"  eps {r['eps']:6g}  Psi {cu['Psi']:.6f}  (quadratic tau' {cu['Psi_quad']:.6f}; tau' rate {cu['tau_rate']:.3f})")
    for (e1, p1), (e2, p2) in zip(pts[:-1], pts[1:]):
        L.append(f"  local exponent a (Psi ~ eps^-a) {e1:g} -> {e2:g}: {math.log(p1 / p2) / math.log(e2 / e1):.4f}")
    for r in res:
        if r["eps"] == 30.0 and r["cusps"] and "Psi" in r["cusps"][0]:
            cu = r["cusps"][0]
            L.append(f"  control eps 30 against F6.8j: p_c* {cu['p_c_star'] - F68J_30['p_c']:+.1e}, sig' "
                     f"{cu['sig_p'] / F68J_30['sig_p'] - 1:+.1e}, tau' {cu['tau_p'] / F68J_30['tau_p'] - 1:+.1e}, N'_0 "
                     f"{cu['N0'] / F68J_30['n0'] - 1:+.1e}, Psi {cu['Psi'] / F68J_30['Psi'] - 1:+.1e}")
    L.append(f"total {time.time() - t0:.0f} s")
    out = Path(__file__).resolve().parent / "out"
    out.mkdir(exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    (out / f"f68i_d5_{stamp}.txt").write_text("\n".join(L) + "\n")
    (out / f"f68i_d5_{stamp}.json").write_text(json.dumps(res, default=float))
    print("\n".join(L))
    print(f"saved diag/out/f68i_d5_{stamp}.txt")


if __name__ == "__main__":
    main()
