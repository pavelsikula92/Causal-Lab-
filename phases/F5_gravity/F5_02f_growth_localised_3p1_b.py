"""
F5.2f -- The potential of a localised load in a growing 3+1 order, decisive (card B4b: the active mass, the exterior
given the source, the clocks on the order's own geometry)
====================================================================================================================

Why this test exists (card docs/B4b_card_draft.md, draft 0)
---------------------------------------------------------
F5.2e (card B4a, decision 80) ended UNDECIDED; the author (decision 81) kept that verdict and asked for the answer from
a follow-up test. Development after F5.2e (diag/out/b4_kernel_interior_20261217.txt, b4_shape_mass_20261217.txt,
b4b_dev rows) found two properties of the instrument that B4a's references did not carry:
  * the shot noise of the inserted source: the band field follows the realised source events, so its shape scatters
    from sprinkling to sprinkling with them;
  * the linear response of the C0 instrument inside the source (Poisson-mean MV8 weight plus the counterterm ctd q) is
    deeper than the continuum (-0.061 kQ on r < 0.5 at rho 30), which raises the active mass and slows the near clocks.
B4b fixes the references in advance so that they carry both, and decides by one boundary per condition (no UNDECIDED).
Same model, geometry and loads as B4a; new sprinklings.

Model: diag/b4_growth.py unchanged (the B4a growth; cone mode 2), rho 30, R 5.5, T 7, a 1, Lmin -0.4.

Readouts per sprinkling (diag/b4b_metrics.py; band r [1.5, 3.5), t [6, 7))
  M1   = r_L(kappa Q 0.01) / k_exp - 1 (as B4a): the linear 1/r amplitude, including the source shot noise;
  A    = sum L / sum L_cond over the band, L_cond the conditional linear reference from the REALISED source events
         (flat, Poisson-mean MV8 weight): the exterior given the source; theory 1 (the static exterior of box_g is
         harmonic, its whole nonlinearity sits in the source);
  dn   = n - n_cond, the exponents of -L ~ r^-n over 8 radial bins for L and L_cond: the exterior shape given the source;
  m    = realised source mass (sum q over realised events, t [2, 6), r < a) over that of kappa 0 on the same candidates:
         the active mass; theory m_pred = int q e^{-2L} / int q of the static self-consistent solution
         L = -kappa gbar * (q e^{-2L}) + kappa ctd q (gbar the static Green weight of the C0 shell);
  clk  = the clocks ratio near/far (as B4a, over kappa 0) against the same readout on sprinklings of the field
         box_g + kappa dg(r) (dg the kernel's linear interior response; diag/b4_sprinkref.py: same candidates rule,
         realisation, binned cones, probes and longest chains, no growth): the clocks on the order's own geometry.

Criteria (card section 4). INSTRUMENT_FAILED if any of: A0 exact (2 sprinklings, kappa Q 0.5); no overflow; |density
  - 1| + 3 SE < 0.003 (each load); the realised events of every run match the regenerated sprinkling; the static mass
  solver: grid 101 against 201 changes m_pred(0.5) by <= 1e-4; the static approximation: box_g's q-weighted e^{-2L}
  over t [2, 6) against the static continuum within 2e-3 (each nonlinear load); the box_g solver against the exact
  linear quadrature <= 1e-6; SE of each sprinkled clock reference <= 0.004.
Otherwise PASSED if every condition holds, FAILED if any does not (point estimates; tolerances = development offset +
  3 SE of 64 sprinklings, rounded up to 0.005):
  |M1| <= tol_M1; |A - 1| <= tol_A (each load); |dn| <= tol_dn (each load); |m/m_pred - 1| <= tol_m (each nonlinear
  load); |clk/clk_ref - 1| <= tol_clk (each nonlinear load).

Tolerances (card section 4, from this file's evaluate on 48 development orders: 16 'B4dev' + the 32 F5.2e runs, with
400 development sprinkled references; offset + 3 SE scaled to 64, rounded up to 0.005): tol_M1 0.045, tol_A 0.025,
tol_dn 0.095, tol_m 0.02, tol_clk 0.025 (the last with the reference SE added in quadrature).

    python run.py F5.2f --workers N          (seed 0 decides; a smoke run uses --quick --seed 7, never seed 0)
"""
from __future__ import annotations

import math
import time

import numpy as np

from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from core.testing import Result
from diag import b4_a0 as A0
from diag import b4_continuum as C
from diag import b4_dev as D
from diag import b4_growth as G
from diag import b4b_metrics as M
from diag.b4_sprinkref import sprinkled_clocks

TEST = {
    "id": "F5.2f",
    "phase": "F5",
    "title": "The potential of a localised load in a growing 3+1 order, decisive (B4b: active mass, exterior given "
             "the source, clocks on the order's geometry)",
    "theory_part": "F5 gravity; roadmap step 2 (decision 64); follow-up of F5.2e (B4a) by decision 81",
    "question": "Does the 3+1 order grown around a localised inserted load carry, against references fixed in advance "
                "that include the source's shot noise and the C0 kernel's interior response: the linear 1/r amplitude, "
                "an exterior that follows the realised source as the harmonic static field of the theory, the active "
                "mass of the order's own density e^{-2L}, and the clocks of its own geometry?",
    "method": "the B4a growth (rho 30, R 5.5, T 7, cone mode 2) on 64 new sprinklings x kappa Q 0, 0.01, 0.25, 0.5; "
              "conditional linear reference from the realised source events; static self-consistent kernel mass; "
              "sprinkled-geometry clock reference (400 sprinklings per load)",
    "prediction": "M1 = 0; A = 1; dn = 0; m = m_pred (1.094, 1.212); clk = clk_ref",
    "criterion": "INSTRUMENT: A0, overflow, density, positions, static solver 1e-4, static approximation 2e-3, linear "
                 "solver 1e-6, reference SE 0.004. PASSED iff |M1| <= tol_M1, |A - 1| <= tol_A, |dn| <= tol_dn, "
                 "|m/m_pred - 1| <= tol_m, |clk/clk_ref - 1| <= tol_clk (all); otherwise FAILED "
                 "(card docs/B4b_card_draft.md)",
    "null_model": "kappa = 0 on the same candidates and marks; continuum and kernel expectations",
    "level": "mechanism",
    "meters": [],
    "depends_on": ["F5.2e", "F5.2d", "F3.16b"],
    "params": {"rho": 30.0, "kappas": [0.0, 0.01, 0.25, 0.5], "n_dec": 64, "n_a0": 2, "n_sref": 400,
               "growth": {"R": 5.5, "T": 7.0, "probe_t": [3.5, 4.0], "dt_tgt": [2.5, 3.0], "far": [3.0, 3.5]},
               "tol_dens": 0.003, "tol_static_grid": 1e-4, "tol_static_approx": 2e-3, "tol_lin_solver": 1e-6,
               "tol_sref_se": 0.004,
               "tol_M1": 0.045, "tol_A": 0.025, "tol_dn": 0.095, "tol_m": 0.02, "tol_clk": 0.025,
               "n_se_dens": 3.0},
    "quick": {"n_dec": 2, "n_a0": 1, "n_sref": 4},
    "estimate": "the B4a growth: 130-290 s per run on one core; 4 runs per sprinkling x 64 + 2 A0 pairs + 400 "
                "sprinkled references (~8 s each): ~19 core-hours (~2.2 h on 10 processes). numba required. Runs are "
                "cached in diag/out/B4_cache.",
}


def _P(p):
    P = dict(D.D1, rho=float(p["rho"]))
    for k, v in p["growth"].items():
        P[k] = tuple(v) if isinstance(v, list) else v
    return P


def run_seed(base, rho, k):
    return derive_seed(base, "F5.2f", float(rho), k)


_DG = None


def interior_dg(P):
    """dg(r) = L_disc - L_cont per unit kappa Q: the static linear interior response of the C0 instrument (as
    diag/b4_kernel_interior.py), on r in [0, 1.6]."""
    global _DG
    if _DG is None:
        from scipy.integrate import quad
        sg, wb, c, tc2, ctd = M.wbar_table(P)
        rho, tc, a = P["rho"], math.sqrt(tc2), P["a"]
        ds = np.linspace(0.0, 3.0, 601)
        gs = np.array([c * rho * quad(lambda s: np.interp(s, sg, wb) * s / math.sqrt(s * s + d * d), 0, tc,
                                      limit=200)[0] for d in ds])
        A = P["Q"] * 105 / (32 * math.pi * a ** 3)
        xp = np.linspace(0, a, 401)
        mu = np.linspace(-1, 1, 801)
        qx = A * (1 - xp ** 2 / a ** 2) ** 2
        rg = np.linspace(0.0, 1.6, 33)
        dg = []
        for r in rg:
            f = [qx[i] * x * x * np.trapezoid(np.interp(np.sqrt(r * r + x * x - 2 * r * x * mu), ds, gs), mu)
                 for i, x in enumerate(xp)]
            ld = -2 * math.pi * np.trapezoid(f, xp) + (ctd * A * (1 - r * r / a ** 2) ** 2 if r < a else 0.0)
            if r == 0:
                lc = -quad(lambda x: A * (1 - x * x) ** 2 * x, 0, a)[0]
            else:
                lc = -(quad(lambda x: A * (1 - x * x) ** 2 * x * x, 0, min(r, a))[0] / r +
                       (quad(lambda x: A * (1 - x * x) ** 2 * x, r, a)[0] if r < a else 0.0))
            dg.append(ld - lc)
        _DG = (rg, np.array(dg))
    return _DG


_REF = {}


def _ref(P, k):
    if k not in _REF:
        _REF[k] = C.Ref(dict(P, kappa=k))
    return _REF[k]


def task(kind, p, a, base):
    P = _P(p)
    if kind == "run":
        kappa, k = a
        o = G.task(P, run_seed(base, p["rho"], k), float(kappa))
        return {"kind": "run", "kappa": float(kappa), "k": k, "o": o}
    if kind == "a0":
        k = a
        same, ch, n0, n = A0.a0(dict(P, kappa=0.5), derive_seed(base, "F5.2f-A0", k), 0.1)
        return {"kind": "a0", "k": k, "same": bool(same), "changed_late": ch, "n0": n0, "n": n}
    if kind == "sref":
        k = a
        seed = derive_seed(base, "F5.2f-sref", k)
        rg, dg = interior_dg(P)
        c0 = sprinkled_clocks(P, seed, lambda t, r: np.zeros_like(t))
        out = {"kind": "sref", "k": k}
        for kp in [float(x) for x in p["kappas"] if float(x) >= 0.25]:
            ref = _ref(P, kp)
            c1 = sprinkled_clocks(P, seed, lambda t, r: ref(t, r) + kp * np.interp(r, rg, dg) *
                                  G.smooth(t, P["t1"], P["t2"] + 1.0))
            out[kp] = (c1["near"][0] / c1["far"][0]) / (c0["near"][0] / c0["far"][0])
        return out
    raise ValueError(kind)


def _ms(a):
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    if a.size < 2:
        return float("nan"), float("nan")
    return float(a.mean()), float(a.std(ddof=1) / math.sqrt(a.size))


def _fmt(m):
    return f"{m[0]:+.4f} +- {m[1]:.4f}"


def run(p, ctx):
    if G._nb is None:
        raise SystemExit("F5.2f needs numba (pip install numba)")
    t0 = time.time()
    n, base = int(p["n_dec"]), ctx.seed
    kappas = [float(k) for k in p["kappas"]]
    jobs = [("a0", p, k, base) for k in range(int(p["n_a0"]))]
    jobs += [("sref", p, k, base) for k in range(int(p["n_sref"]))]
    jobs += [("run", p, (kp, k), base) for k in range(n) for kp in kappas]
    res = parallel_map(task, jobs, ctx.workers, ctx.progress,
                       lambda i, r, d, nn: f"[F5.2f] {d}/{nn}: {r['kind']} k {r['k']} "
                                           f"{('kappa ' + str(r['kappa'])) if r['kind'] == 'run' else ''} "
                                           f"({time.time() - t0:.0f}s)")
    runs = [r for r in res if r["kind"] == "run"]
    a0 = [r for r in res if r["kind"] == "a0"]
    sref = [r for r in res if r["kind"] == "sref"]
    return evaluate(p, runs, a0, sref, lambda k: run_seed(base, p["rho"], k), base, t0)


def evaluate(p, runs, a0, sref, seed_of, base, t0):
    """the verdict from the finished tasks; seed_of(k) gives the seed of sprinkling k (separate so that development
    rows can be read by the same code)."""
    kappas = [float(k) for k in p["kappas"]]
    P = _P(p)
    nsd = float(p["n_se_dens"])
    lines = [f"F5.2f (B4b, decisive follow-up of F5.2e): rho {p['rho']:g}, R {P['R']:g}, T {P['T']:g}, "
             f"{len(set(r['k'] for r in runs))} sprinklings x kappa Q {kappas}; base seed {base}; mean +- SE"]
    inst, cond = {}, {}

    inst["A0 earlier events unchanged"] = all(r["same"] for r in a0)
    lines.append("  A0: " + "; ".join(f"k {r['k']}: earlier {r['n0']} of {r['n']} unchanged {r['same']} (later "
                                     f"realisations changed {r['changed_late']})" for r in a0))
    over = sum(int(r["o"]["over"]) for r in runs)
    inst["no overflow"] = over == 0
    lines.append(f"  overflow (L < Lmin {P['Lmin']}): {over}; lowest realised L "
                 f"{min(float(np.min(r['o']['L'])) for r in runs):+.4f}")

    # continuum and kernel instruments
    Pl = dict(P, kappa=0.5)
    lin = C.Ref(Pl, linear=True)
    rr = np.array([1.5, 2.0, 2.5, 3.0, 3.5])
    dlin = float(np.max(np.abs(lin(6.5, rr) / G.cont_linear(np.full(rr.size, 6.5), rr, Pl) - 1)))
    inst["box_g linear solver"] = dlin <= float(p["tol_lin_solver"])
    mp = {k: M.static_mass(P, k) for k in kappas[1:]}
    m2 = M.static_mass(P, 0.5, nr=201)
    dgrid = abs(m2["kernel"] / mp[0.5]["kernel"] - 1)
    inst["static mass grid"] = dgrid <= float(p["tol_static_grid"])
    rng = np.random.default_rng(7)
    sa = []
    for k in kappas[2:]:
        ref = _ref(P, k)
        rs = rng.uniform(0, 1, 40000) ** (1 / 3) * P["a"]
        ts = rng.uniform(*M.MASS_T, 40000)
        qq = G.q0(rs, P["Q"], P["a"]) * G.smooth(ts, P["t1"], P["t2"])
        dyn = float(np.sum(qq * np.exp(-2 * ref(ts, rs))) / np.sum(qq))
        d = abs(dyn / mp[k]["continuum"] - 1)
        inst[f"static approximation kappa Q {k:g}"] = d <= float(p["tol_static_approx"])
        sa.append(f"kappa Q {k:g}: box_g {dyn:.4f} against static {mp[k]['continuum']:.4f} ({d:.1e})")
    lines.append(f"  continuum: box_g linear solver {dlin:.1e}; static mass grid 101/201 {dgrid:.1e}; static "
                 f"approximation " + "; ".join(sa))
    sr = {}
    for k in kappas[2:]:
        sr[k] = _ms([r[k] for r in sref])
        inst[f"sprinkled clock reference SE kappa Q {k:g}"] = sr[k][1] <= float(p["tol_sref_se"])
    lines.append("  sprinkled clock references (box_g + kernel interior): " +
                 "; ".join(f"kappa Q {k:g} {_fmt(v)}" for k, v in sr.items()) + f" ({len(sref)} sprinklings)")

    # per sprinkling
    by = {}
    for r in runs:
        by.setdefault(r["k"], {})[r["kappa"]] = r["o"]
    tab = M.wbar_table(P)
    kf = D.kernel_factor(P)
    rows = {k: [] for k in kappas[1:]}
    match = True
    for s, d in sorted(by.items()):
        if 0.0 not in d:
            continue
        for k in kappas[1:]:
            if k not in d:
                continue
            o = d[k]
            try:
                v = M.per_seed(P, seed_of(s), o, d[0.0], k, tab)
            except RuntimeError:
                match = False
                continue
            t, r_, L = o["t"].astype(float), o["r"].astype(float), o["L"].astype(float)
            mb = (r_ >= M.BAND_R[0]) & (r_ < M.BAND_R[1]) & (t >= M.BAND_T[0]) & (t < M.BAND_T[1])
            Lc = G.cont_linear(t[mb], r_[mb], dict(P, kappa=k))
            v["rL"] = float(np.sum(L[mb] * Lc) / np.sum(Lc * Lc))
            v["kexp"] = float(np.sum(kf(r_[mb]) * Lc * Lc) / np.sum(Lc * Lc))
            v["dens"] = float(o["dens"])
            v["clk"] = float((o["clk_near"] / o["clk_far"]) / (d[0.0]["clk_near"] / d[0.0]["clk_far"]))
            rows[k].append(v)
    inst["realised events match the regenerated sprinkling"] = match
    summary = {}
    for k in kappas[1:]:
        R = rows[k]
        dens = _ms([v["dens"] - 1 for v in R])
        inst[f"density kappa Q {k:g}"] = abs(dens[0]) + nsd * dens[1] < float(p["tol_dens"])
        A_ = _ms([v["A"] - 1 for v in R])
        dn = _ms([v["dn"] for v in R])
        cond[f"A - 1 kappa Q {k:g}"] = abs(A_[0]) <= float(p["tol_A"])
        cond[f"dn kappa Q {k:g}"] = abs(dn[0]) <= float(p["tol_dn"])
        line = f"  kappa Q {k:g}: A - 1 {_fmt(A_)}; dn {_fmt(dn)}; density - 1 {_fmt(dens)}"
        s_k = {"A-1": A_, "dn": dn, "dens-1": dens}
        if k == 0.01:
            m1 = _ms([v["rL"] / v["kexp"] - 1 for v in R])
            cond["M1 linear amplitude"] = abs(m1[0]) <= float(p["tol_M1"])
            line += f"; M1 {_fmt(m1)}"
            s_k["M1"] = m1
        else:
            mm = _ms([v["m"] / mp[k]["kernel"] - 1 for v in R])
            ck = _ms([v["clk"] / sr[k][0] - 1 for v in R])
            cond[f"active mass kappa Q {k:g}"] = abs(mm[0]) <= float(p["tol_m"])
            cond[f"clocks kappa Q {k:g}"] = abs(ck[0]) <= float(p["tol_clk"])
            m_raw = _ms([v["m"] for v in R])
            c_raw = _ms([v["clk"] for v in R])
            line += (f"\n     active mass {_fmt(m_raw)} against m_pred {mp[k]['kernel']:.4f} (continuum alone "
                     f"{mp[k]['continuum']:.4f}): m/m_pred - 1 {_fmt(mm)}; clocks {_fmt(c_raw)} against "
                     f"{sr[k][0]:.4f}: ratio - 1 {_fmt(ck)}")
            s_k.update({"m/m_pred-1": mm, "clk/ref-1": ck, "m": m_raw, "clk": c_raw})
        lines.append(line)
        summary[str(k)] = s_k
    inst = {k: bool(v) for k, v in inst.items()}
    cond = {k: bool(v) for k, v in cond.items()}
    lines.append("instrument: " + "; ".join(f"{k}: {'OK' if v else 'FAILS'}" for k, v in inst.items()))
    lines.append("conditions: " + "; ".join(f"{k}: {'holds' if v else 'DOES NOT HOLD'}" for k, v in cond.items()))
    if not all(inst.values()):
        status = "INSTRUMENT_FAILED"
    elif all(cond.values()):
        status = "PASSED"
    else:
        status = "FAILED"
    lines.append(f"cost: {np.mean([float(r['o']['time']) for r in runs]):.0f} s per growth "
                 f"({time.time() - t0:.0f}s)")
    summary["m_pred"] = {str(k): v for k, v in mp.items()}
    summary["sref"] = {str(k): v for k, v in sr.items()}
    return Result(status, lines, {"instrument": inst, "conditions": cond, "summary": summary})
