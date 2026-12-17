"""
F5.2e -- The potential of a localised load in a growing 3+1 order (card B4a: the active side, the 1/r exterior)
=================================================================================================================

Why this test exists (card docs/B4_card_draft.md, draft 0)
---------------------------------------------------------
Roadmap step 2 (decision 64): F3.14a (done as F3.14b) -> B4 -> F5.4 -> F5.5/F5.7. B3a (F5.2d) showed in 2+1 that an
order which grows event by event, with density and cones set by the potential that a source produces from its realised
past, becomes the order of the theory around a wall. B4a asks the same in 3+1 for a compact source, with the Green weight
of C0 (MV8 + counterterm, F3.16b): the 1/r exterior, its amplitude in proportion to the load, its first nonlinear
(proper-volume) correction and the slowed clocks. The source is inserted (a smooth ball); the localised defect as a
candidate for matter is the separate programme B4-O/B4-S.

Model (diag/b4_growth.py, sha256 recorded at the freeze; cone mode 2)
--------------------------------------------------------------------
Candidates: Poisson in |x| <= R, t in [0, T] at density rho e^{-2 Lmin}, independent marks. In time order every
candidate v gets L(v) = -kappa c sum_u W[n(u, v)] q(u) + kappa c_td q(v) over the realised source events u of its past
shell tau <= tau_c (W = MV8, n = realised events in the interval, c = 1/(2 pi sqrt(6 rho)), tau_c^4 = 24 lambda/(pi rho),
lambda 22); is realised iff mark < exp(2 (Lmin - L)) (density rho Pi^-2); relates to the realised events by the cone of
coordinate speed Pi^2 taken as the optical length along the straight segment (harmonic mean of the binned Pi^2).
Load q = s(t) q0(r), q0 = Q 105/(32 pi a^3) (1 - r^2/a^2)^2, s a smoothstep from t 0.25 to 1.25.

Readouts (diag/b4_dev.py)
------------------------
  r_L   = sum L L_c / sum L_c^2 over the realised events of the band r in [1.5, 3.5), t in [6, 7), L_c the flat linear
          continuum (exact retarded quadrature);
  M1    = r_L(kappa Q 0.01) / k_exp - 1, k_exp the finite-density expectation of the flat linear response (the mean MV8
          weight over the shell, Poisson interval counts, convolved with the ball), projected as r_L;
  eta   = (rel - 1) / (rel_c - 1) at kappa Q 0.25 and 0.5, rel = r_L(kappa)/r_L(0.01) per sprinkling, rel_c the same ratio
          of the continuum of the theory box_g L = kappa s q (diag/b4_continuum.py) projected the same way;
  n     = the exponent of -L ~ r^-n over 8 radial bins of the band, against n_c of box_g times k(r) on the same bins;
  clocks = near/far ratio of the mean longest chain (12 probes at t [3.5, 4), r < 0.5 against r [3, 3.5); targets within
          0.4 straight above at dt [2.5, 3)), over the same ratio at kappa 0; against (int Pi dt near/far)^p, p the local
          exponent of the flat longest chain at tau 2.75 (calibration part, 8 flat sprinklings).

Criteria (card section 4; SE = sd/sqrt(n_dec); every condition on its own)
INSTRUMENT_FAILED if any of: A0 (the marks of the latest 10 % of candidates redrawn change an earlier event or its L;
  2 sprinklings at kappa Q 0.5); overflow (L < Lmin) in any run; |density - 1| + 2 SE >= 0.003 (each load); the linear
  continuum solver against the exact quadrature > 1e-6 (relative, band radii, t 6.5); halving dr changes rel_c by > 1e-4;
  p outside [1.05, 1.20].
FAILED if any of: |M1| - 2 SE > 0.12; |eta - 1| - 2 SE > 0.5 (each nonlinear load); |n - n_c| - 2 SE > 0.3 (each load);
  |clocks/cont - 1| - 2 SE > 0.08 (each nonlinear load).
PASSED if all: |M1| + 2 SE < 0.06; |eta - 1| + 2 SE < 0.25 (each); |n - n_c| + 2 SE < 0.15 (each load);
  |clocks/cont - 1| + 2 SE < 0.04 (each nonlinear load); (1 - clocks) - 2 SE > 0 (each nonlinear load).
Otherwise UNDECIDED.

    python run.py F5.2e --workers N          (seed 0 decides)
"""
from __future__ import annotations

import math
import time

import numpy as np

from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from core.testing import Result
from diag import b4_a0 as A0
from diag import b4_chaincal as CAL
from diag import b4_continuum as C
from diag import b4_dev as D
from diag import b4_growth as G

TEST = {
    "id": "F5.2e",
    "phase": "F5",
    "title": "The potential of a localised load in a growing 3+1 order (B4a: the active side, the 1/r exterior)",
    "theory_part": "F5 gravity; roadmap step 2 (decision 64), the 3+1 continuation of B3a (F5.2d, decision 23) with "
                   "the C0 Green weight (MV8 + counterterm, F3.16b); the source inserted",
    "question": "Does a 3+1 order that grows with density Pi^-2 and cones Pi^2 from the potential that a localised load "
                "produces from its realised past through the C0 Green weight carry the potential of the theory around "
                "the load: the 1/r exterior, the amplitude in proportion to the load, the first nonlinear correction of "
                "box_g L = kappa q and the slowed clocks?",
    "method": "growth of candidates in time order (rho 30, R 5.5, T 7, a 1, Lmin -0.4, cone mode 2); loads kappa Q 0, "
              "0.01, 0.25, 0.5 on common candidates and marks; band r [1.5, 3.5), t [6, 7); continuum references "
              "(flat linear exact, box_g nonlinear RK4, kernel finite-density expectation); chain calibration",
    "prediction": "M1 = 0; eta = 1; n = n_c (0.98, 0.97, 0.96); clocks as (int Pi dt)^p",
    "criterion": "INSTRUMENT: A0 exact, no overflow, density 0.003, continuum 1e-6 and 1e-4, p in [1.05, 1.20]. PASSED: "
                 "|M1| + 2 SE < 0.06; |eta - 1| + 2 SE < 0.25; |n - n_c| + 2 SE < 0.15; |clocks/cont - 1| + 2 SE < 0.04 and "
                 "slowed. FAILED: |M1| - 2 SE > 0.12, |eta - 1| - 2 SE > 0.5, |n - n_c| - 2 SE > 0.3, |clocks/cont - 1| "
                 "- 2 SE > 0.08. Otherwise UNDECIDED (card docs/B4_card_draft.md)",
    "null_model": "kappa = 0 on the same candidates and marks (flat order of density rho); continuum equations",
    "level": "mechanism",
    "meters": [],
    "depends_on": ["F5.2d", "F3.16b"],
    "params": {"rho": 30.0, "kappas": [0.0, 0.01, 0.25, 0.5], "n_dec": 32, "n_a0": 2, "n_cal": 8,
               "growth": {"R": 5.5, "T": 7.0, "probe_t": [3.5, 4.0], "dt_tgt": [2.5, 3.0], "far": [3.0, 3.5]},
               "tol_dens": 0.003, "tol_lin_solver": 1e-6, "tol_dr": 1e-4, "p_range": [1.05, 1.20],
               "tol_M1": [0.06, 0.12], "tol_eta": [0.25, 0.5], "tol_n": [0.15, 0.3], "tol_clock": [0.04, 0.08],
               "n_se": 2.0},
    "quick": {"n_dec": 2, "n_a0": 1, "n_cal": 1},
    "estimate": "~147 000 realised events per run at rho 30; 130-290 s per run on one core (kappa Q 0 to 0.5); 4 runs "
                "per sprinkling + 2 A0 pairs + 8 calibration sprinklings: ~6-7 core-hours for n_dec 32 (~40 min on 10 "
                "processes). numba required. Runs are cached in diag/out/B4_cache (keyed by the parameters, the seed "
                "and the hash of diag/b4_growth.py).",
}


def _P(p):
    P = dict(D.D1, rho=float(p["rho"]))
    for k, v in p["growth"].items():
        P[k] = tuple(v) if isinstance(v, list) else v
    return P


def task(kind, p, a, base):
    P = _P(p)
    if kind == "run":
        kappa, k = a
        o = G.task(P, derive_seed(base, "F5.2e", float(p["rho"]), k), float(kappa))
        return {"kind": "run", "kappa": float(kappa), "k": k, "o": o}
    if kind == "a0":
        k = a
        same, ch, n0, n = A0.a0(dict(P, kappa=0.5), derive_seed(base, "F5.2e-A0", k), 0.1)
        return {"kind": "a0", "k": k, "same": bool(same), "changed_late": ch, "n0": n0, "n": n}
    if kind == "cal":
        k = a
        return {"kind": "cal", "k": k, "D": CAL.one(float(p["rho"]), derive_seed(base, "F5.2e-cal", k))}
    raise ValueError(kind)


def _ms(a):
    a = np.asarray(a, float)
    if a.size < 2 or not np.all(np.isfinite(a)):
        return float("nan"), float("nan")
    return float(a.mean()), float(a.std(ddof=1) / math.sqrt(a.size))


def _fmt(m):
    return f"{m[0]:+.4f} +- {m[1]:.4f}"


def chain_exponent(Dall, tau0=2.75):
    """the local exponent p = d ln f / d ln tau at tau0 from the linear fit of the mean chain over tau bins (as
    diag/b4_chaincal.py)."""
    edges = np.arange(1.0, 4.21, 0.25)
    tc, fm = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (Dall[:, 0] >= lo) & (Dall[:, 0] < hi)
        if m.sum() > 5:
            tc.append(Dall[m, 0].mean())
            fm.append(Dall[m, 1].mean())
    A, B = np.polyfit(np.array(tc), np.array(fm), 1)
    return float(A * tau0 / (A * tau0 + B)), float(A), float(B)


def references(P, kappas, p_exp, kf, dr=0.01):
    """per load: rel_c (box_g projection over the linear projection, relative to kappa Q 0.01), n_c (box_g times k on
    the 8 bins), the clocks reference (int Pi dt near/far)^p; event-like samples of the band and the probe windows."""
    rng = np.random.default_rng(5)
    n = 40000
    tt = rng.uniform(*D.BAND_T, n)
    rr = rng.uniform(D.BAND_R[0] ** 3, D.BAND_R[1] ** 3, n) ** (1 / 3)
    edges = np.linspace(D.BAND_R[0], D.BAND_R[1], 9)
    out = {}
    for k in kappas:
        Pk = dict(P, kappa=k)
        ref = C.Ref(Pk, dr=dr)
        Lr, Ll = ref(tt, rr), G.cont_linear(tt, rr, Pk)
        proj = float(np.sum(Lr * Ll) / np.sum(Ll * Ll))
        rc, a = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (rr >= lo) & (rr < hi)
            rc.append(rr[m].mean())
            a.append(Lr[m].mean())
        rc = np.array(rc)
        nc = float(-np.polyfit(np.log(rc), np.log(-np.array(a) * kf(rc)), 1)[0])

        def clock(r0, r1):
            r = rng.uniform(r0 ** 3, r1 ** 3, 400) ** (1 / 3)
            t0 = rng.uniform(*P["probe_t"], 400)
            d = rng.uniform(*P["dt_tgt"], 400)
            v = []
            for x, b, c in zip(r, t0, d):
                ts = np.linspace(b, b + c, 60)
                v.append(np.trapezoid(np.exp(ref(ts, np.full_like(ts, x))), ts) / c)
            return float(np.mean(v))
        out[k] = {"proj": proj, "n_c": nc, "clock": (clock(*P["near"]) / clock(*P["far"])) ** p_exp}
    for k in kappas:
        out[k]["rel_c"] = out[k]["proj"] / out[0.01]["proj"]
    return out


def run(p, ctx):
    if G._nb is None:
        raise SystemExit("F5.2e needs numba (pip install numba)")
    t0 = time.time()
    n, base, nse = int(p["n_dec"]), ctx.seed, float(p["n_se"])
    kappas = [float(k) for k in p["kappas"]]
    P = _P(p)
    jobs = [("a0", p, k, base) for k in range(int(p["n_a0"]))]
    jobs += [("cal", p, k, base) for k in range(int(p["n_cal"]))]
    jobs += [("run", p, (kp, k), base) for k in range(n) for kp in kappas]
    res = parallel_map(task, jobs, ctx.workers, ctx.progress,
                       lambda i, r, d, nn: f"[F5.2e] {d}/{nn}: {r['kind']} k {r['k']} "
                                           f"{('kappa ' + str(r['kappa'])) if r['kind'] == 'run' else ''} "
                                           f"({time.time() - t0:.0f}s)")
    runs = [r for r in res if r["kind"] == "run"]
    a0 = [r for r in res if r["kind"] == "a0"]
    cal = [r for r in res if r["kind"] == "cal"]
    return evaluate(p, runs, a0, cal, base, t0)


def evaluate(p, runs, a0, cal, base, t0):
    """the verdict from the finished tasks (separate so that the development rows can be read by the same code)."""
    n, nse = int(p["n_dec"]), float(p["n_se"])
    kappas = [float(k) for k in p["kappas"]]
    P = _P(p)
    lines = [f"F5.2e (B4a, 3+1 growth around a localised load: density Pi^-2, cones Pi^2 (optical length), potential "
             f"by the C0 weight MV8 + ct); rho {p['rho']:g}, R {P['R']:g}, T {P['T']:g}, {n} sprinklings x kappa Q "
             f"{kappas}; base seed {base}; mean +- SE over sprinklings"]
    inst, passc, failc = {}, {}, {}

    inst["A0 earlier events unchanged"] = all(r["same"] for r in a0)
    lines.append("  A0: " + "; ".join(f"k {r['k']}: earlier {r['n0']} of {r['n']} unchanged {r['same']} (later "
                                     f"realisations changed {r['changed_late']})" for r in a0))
    Dall = np.vstack([r["D"] for r in cal])
    p_exp, A, B = chain_exponent(Dall)
    inst["chain exponent p in range"] = p["p_range"][0] <= p_exp <= p["p_range"][1]
    lines.append(f"  calibration ({len(cal)} flat sprinklings, {Dall.shape[0]} chains): chain = {A:.4f} tau {B:+.4f}; "
                 f"p(2.75) = {p_exp:.4f}")

    # continuum instruments
    Pl = dict(P, kappa=0.5)
    lin = C.Ref(Pl, linear=True)
    rr = np.array([1.5, 2.0, 2.5, 3.0, 3.5])
    dlin = float(np.max(np.abs(lin(6.5, rr) / G.cont_linear(np.full(rr.size, 6.5), rr, Pl) - 1)))
    inst["continuum linear solver"] = dlin <= float(p["tol_lin_solver"])
    kf = D.kernel_factor(P)
    refs = references(P, kappas[1:], p_exp, kf)
    refs2 = references(P, [0.01, 0.5], p_exp, kf, dr=0.005)
    ddr = abs(refs2[0.5]["rel_c"] / refs[0.5]["rel_c"] - 1)
    inst["continuum dr halving"] = ddr <= float(p["tol_dr"])
    lines.append(f"  continuum: linear solver against the exact quadrature {dlin:.1e}; rel_c(0.5) change at dr/2 "
                 f"{ddr:.1e}")

    over = sum(int(r["o"]["over"]) for r in runs)
    inst["no overflow"] = over == 0
    lowest = min(float(np.min(r["o"]["L"])) for r in runs)
    lines.append(f"  overflow (L < Lmin {P['Lmin']}): {over}; lowest realised L {lowest:+.4f}")

    rows = [(r["k"], r["kappa"], r["o"], 0.0) for r in runs]
    S = D.stats(rows, P, kappas)
    for k in kappas[1:]:
        v, rf = S[k], refs[k]
        dens = (v["dens"][0] - 1, v["dens"][1])
        inst[f"density kappa Q {k:g}"] = abs(dens[0]) + nse * dens[1] < float(p["tol_dens"])
        nd = (v["n"][0] - rf["n_c"], v["n"][1])
        tn = p["tol_n"]
        passc[f"shape n kappa Q {k:g}"] = abs(nd[0]) + nse * nd[1] < tn[0]
        failc[f"shape n kappa Q {k:g}"] = abs(nd[0]) - nse * nd[1] > tn[1]
        line = (f"  kappa Q {k:g}: r_L {_fmt(v['r_L'])} (k_exp {v['k_exp'][0]:.4f}); n {_fmt(v['n'])} against n_c "
                f"{rf['n_c']:.4f}; density - 1 {_fmt(dens)}")
        if k == 0.01:
            m1 = (v["r_L"][0] / v["k_exp"][0] - 1, v["r_L"][1] / v["k_exp"][0])
            tm = p["tol_M1"]
            passc["M1 linear amplitude"] = abs(m1[0]) + nse * m1[1] < tm[0]
            failc["M1 linear amplitude"] = abs(m1[0]) - nse * m1[1] > tm[1]
            line += f"; M1 = r_L/k_exp - 1 {_fmt(m1)}"
            lines.append(line)
            continue
        eta = ((v["rel"][0] - 1) / (rf["rel_c"] - 1), v["rel"][1] / (rf["rel_c"] - 1))
        te = p["tol_eta"]
        passc[f"eta kappa Q {k:g}"] = abs(eta[0] - 1) + nse * eta[1] < te[0]
        failc[f"eta kappa Q {k:g}"] = abs(eta[0] - 1) - nse * eta[1] > te[1]
        ck = (v["clocks"][0] / rf["clock"] - 1, v["clocks"][1] / rf["clock"])
        tc = p["tol_clock"]
        passc[f"clocks kappa Q {k:g}"] = abs(ck[0]) + nse * ck[1] < tc[0]
        failc[f"clocks kappa Q {k:g}"] = abs(ck[0]) - nse * ck[1] > tc[1]
        passc[f"clocks slowed kappa Q {k:g}"] = (1 - v["clocks"][0]) - nse * v["clocks"][1] > 0
        lines.append(line)
        lines.append(f"     rel {_fmt(v['rel'])} against rel_c {rf['rel_c']:.4f}: eta {_fmt(eta)}; clocks "
                     f"{_fmt(v['clocks'])} against {rf['clock']:.4f} (ratio - 1 {_fmt(ck)}); profile L/L_lin "
                     f"{v['prof']}")
    inst = {k: bool(v) for k, v in inst.items()}
    passc = {k: bool(v) for k, v in passc.items()}
    failc = {k: bool(v) for k, v in failc.items()}
    lines.append("instrument: " + "; ".join(f"{k}: {'OK' if v else 'FAILS'}" for k, v in inst.items()))
    lines.append("passed conditions: " + "; ".join(f"{k}: {'yes' if v else 'no'}" for k, v in passc.items()))
    lines.append("failed conditions: " + "; ".join(f"{k}: {'YES' if v else 'no'}" for k, v in failc.items()))
    if not all(inst.values()):
        status = "INSTRUMENT_FAILED"
    elif any(failc.values()):
        status = "FAILED"
    elif all(passc.values()):
        status = "PASSED"
    else:
        status = "UNDECIDED"
    lines.append(f"cost: {np.mean([float(r['o']['time']) for r in runs]):.0f} s per growth ({time.time() - t0:.0f}s)")
    summary = {"p": p_exp, "refs": {str(k): v for k, v in refs.items()},
               "stats": {str(k): {kk: vv for kk, vv in v.items()} for k, v in S.items()}}
    return Result(status, lines, {"instrument": inst, "passed": passc, "failed": failc, "summary": summary})
