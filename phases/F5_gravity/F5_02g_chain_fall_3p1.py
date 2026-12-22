"""
F5.2g -- A free test body falls toward a localised load in a growing 3+1 order (card B4c: the longest chain as the
discrete geodesic)
==================================================================================================================

Why this test exists (card docs/B4c_card_draft.md, draft 0)
---------------------------------------------------------
F5.2f (card B4b, decision 82) PASSED: the 3+1 order grown around a localised inserted load carries the 1/r amplitude,
the active mass of its own density and the slowed clocks. The passive side in the same order is open: does a free body
fall toward the source? Walls are not the test body for this (their passive weight in 3+1 is E - 2 sigma: a kink is
pushed away, docs/derivations/walls_in_curved_order.md; F5.8 confirmed that on a prescribed order). A free massive body
maximises its proper time; in a causal set its worldline between two events is the longest chain.

Readout (diag/b4c_chainfall.py). Pairs p < w of realised events at nearly the same place (|x_w - x_p| < 0.3), p in
r [1.25, 1.75), t [2.5, 3), w a time Dt [3.5, 4) later (600 probes per order). The events on any maximal chain between
them (f + b - 1 = L_max), their radial offset delta from the straight line p -> w, and
    g_hat = sum delta phi / sum phi^2,   phi = (t - t_p)(t_w - t)/2  (over all pairs of one order).
In a static weak field Phi = L the maximal path rises against the field and returns: delta = (g/2)(t - t_p)(t_w - t),
g = dL/dr > 0 for attraction (the thrown body that falls back). Per sprinkling: G = g_hat(kappa Q 0.5) - g_hat(0) on
the same candidates and marks.

Reference: the same readout on sprinklings of the theory's geometry, the field box_g + kappa dg(r) (the reference of
F5.2f: the continuum with the C0 kernel's interior response; diag/b4_sprinkref rule: density rho Pi^-2, binned cones,
mode 2, no growth), paired with flat sprinklings: G_ref. The readout's own discreteness bias (development: G_ref
against the continuum dL/dr 0.88) is the same on both sides and is reported, not judged.

Criteria (card section 4). INSTRUMENT_FAILED if any of: no overflow; |density - 1| + 3 SE < 0.003 (both loads); the
realised events match the regenerated sprinklings; the flat arms carry no fall: |g_hat(0)| <= 3 SE for the grown and
the sprinkled flat orders; SE of G_ref <= 0.0006.
Otherwise PASSED if |G / G_ref - 1| <= tol_fall, FAILED if not (point estimate; tolerance = development offset + 3 SE
of the decisive run, rounded up to 0.05).

Tolerance (card section 4, from this file's task/evaluate on 56 cached development orders: 16 'B4dev', 32 F5.2e, 8
F5.2f smoke orders of base 7, with 400 development references, base 43000): G / G_ref - 1 = -0.035 +- 0.100; per-order
sd 0.0120 (grown) and 0.0116 (reference); offset + 3 SE of 256 + 1000 = 0.035 + 0.151, rounded up to 0.05: tol_fall 0.20.

    python run.py F5.2g --workers N          (seed 0 decides; a smoke run uses --quick --seed 7, never seed 0)
"""
from __future__ import annotations

import math
import time

import numpy as np

from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from core.testing import Result
from diag import b4_continuum as C
from diag import b4_dev as D
from diag import b4_growth as G
from diag import b4b_metrics as M
from diag import b4c_chainfall as CF

TEST = {
    "id": "F5.2g",
    "phase": "F5",
    "title": "A free test body (the longest chain) falls toward a localised load in a growing 3+1 order (B4c)",
    "theory_part": "F5 gravity; roadmap step 2 (decision 64): the passive side in the order grown around the source "
                   "of F5.2f",
    "question": "In the 3+1 order grown around a localised inserted load, does the longest chain between two events at "
                "the same place (the free worldline) rise against the field and fall back as in the theory's geometry "
                "of that source, i.e. does a free body fall toward the source with the order's own strength?",
    "method": "the B4 growth (rho 30, R 5.5, T 7, cone mode 2) at kappa Q 0 and 0.5 on 256 new sprinklings; chain-fall "
              "readout g_hat from the maximal chains of 600 probes per order; reference: the same readout on 1000 "
              "sprinklings of box_g + kappa dg and flat",
    "prediction": "G / G_ref = 1",
    "criterion": "INSTRUMENT: overflow, density, positions, flat arms carry no fall, reference SE 0.0006. PASSED iff "
                 "|G / G_ref - 1| <= tol_fall; otherwise FAILED (card docs/B4c_card_draft.md)",
    "null_model": "kappa = 0 on the same candidates and marks (grown) and flat sprinklings (reference)",
    "level": "mechanism",
    "meters": [],
    "depends_on": ["F5.2f", "F5.2e", "F5.8"],
    "params": {"rho": 30.0, "kappa": 0.5, "n_dec": 256, "n_ref": 1000,
               "growth": {"R": 5.5, "T": 7.0, "probe_t": [3.5, 4.0], "dt_tgt": [2.5, 3.0], "far": [3.0, 3.5]},
               "fall": {"r_band": [1.25, 1.75], "t_band": [2.5, 3.0], "dt_band": [3.5, 4.0], "wide": 0.3,
                        "n_probe": 600},
               "tol_dens": 0.003, "tol_ref_se": 0.0006, "n_se_null": 3.0, "tol_fall": 0.20},
    "quick": {"n_dec": 2, "n_ref": 4},
    "estimate": "the B4 growth 230-320 s per run; 2 runs per sprinkling x 256 + readouts (~10 s per order) + 1000 "
                "reference pairs (~10 s): ~50 core-hours (~5 h on 10 processes). numba required. Runs are cached in "
                "diag/out/B4_cache.",
}


def _P(p):
    P = dict(D.D1, rho=float(p["rho"]))
    for k, v in p["growth"].items():
        P[k] = tuple(v) if isinstance(v, list) else v
    return P


def _geo(p):
    f = p["fall"]
    return dict(r_band=tuple(f["r_band"]), t_band=tuple(f["t_band"]), dt_band=tuple(f["dt_band"]),
                wide=float(f["wide"]), n_probe=int(f["n_probe"]))


def run_seed(base, rho, k):
    return derive_seed(base, "F5.2g", float(rho), k)


_DG = {}


def interior_dg(P):
    """as F5.2f: dg(r) = L_disc - L_cont per unit kappa Q (the C0 kernel's static linear response)."""
    key = P["rho"]
    if key not in _DG:
        from phases.F5_gravity import F5_02f_growth_localised_3p1_b as F
        _DG[key] = F.interior_dg(P)
    return _DG[key]


_REF = {}


def _ref(P, k):
    if k not in _REF:
        _REF[k] = C.Ref(dict(P, kappa=k))
    return _REF[k]


def _sums(R):
    return (float(np.sum(R[:, 0])), float(np.sum(R[:, 1])), int(len(R)),
            float(np.mean(R[:, 5])) if len(R) else float("nan"))


def own_gradient(o, r_band=(1.0, 2.0), t_band=(3.0, 7.0)):
    t, r, L = o["t"].astype(float), o["r"].astype(float), o["L"].astype(float)
    m = (r >= r_band[0]) & (r < r_band[1]) & (t >= t_band[0]) & (t < t_band[1])
    return float(np.polyfit(r[m], L[m], 1)[0])


def task(kind, p, k, base):
    P = _P(p)
    geo = _geo(p)
    kap = float(p["kappa"])
    if kind == "pair":
        seed = run_seed(base, p["rho"], k)
        out = {"kind": "pair", "k": k}
        o0 = G.task(P, seed, 0.0)
        o1 = G.task(P, seed, kap)
        for name, o in (("flat", o0), ("field", o1)):
            O = CF.grown_order(P, seed, o)
            out[name] = _sums(CF.chain_fall(P, O, seed, **geo))
        out.update(over=int(o0["over"]) + int(o1["over"]), dens0=float(o0["dens"]), dens1=float(o1["dens"]),
                   minL=float(np.min(o1["L"])), grad=own_gradient(o1),
                   mass=M.source_mass(P, o1) / M.source_mass(P, o0), time=float(o0["time"]) + float(o1["time"]))
        return out
    if kind == "ref":
        seed = derive_seed(base, "F5.2g-ref", k)
        rg, dg = interior_dg(P)
        ref = _ref(P, kap)
        out = {"kind": "ref", "k": k}
        for name, f in (("flat", lambda t, r: np.zeros_like(t)),
                        ("field", lambda t, r: ref(t, r) + kap * np.interp(r, rg, dg) *
                         G.smooth(t, P["t1"], P["t2"] + 1.0))):
            O = CF.given_field_order(P, seed, f)
            out[name] = _sums(CF.chain_fall(P, O, seed, **geo))
        return out
    raise ValueError(kind)


def _ms(a):
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    if a.size < 2:
        return float("nan"), float("nan")
    return float(a.mean()), float(a.std(ddof=1) / math.sqrt(a.size))


def _fmt(m, f="+.5f"):
    return f"{m[0]:{f}} +- {m[1]:.5f}"


def run(p, ctx):
    if G._nb is None:
        raise SystemExit("F5.2g needs numba (pip install numba)")
    t0 = time.time()
    base = ctx.seed
    jobs = [("ref", p, k, base) for k in range(int(p["n_ref"]))]
    jobs += [("pair", p, k, base) for k in range(int(p["n_dec"]))]
    res = parallel_map(task, jobs, ctx.workers, ctx.progress,
                       lambda i, r, d, nn: f"[F5.2g] {d}/{nn}: {r['kind']} k {r['k']} ({time.time() - t0:.0f}s)")
    return evaluate(p, [r for r in res if r["kind"] == "pair"], [r for r in res if r["kind"] == "ref"], base, t0)


def evaluate(p, pairs, refs, base, t0):
    P = _P(p)
    kap = float(p["kappa"])
    nse = float(p["n_se_null"])
    gh = lambda s: s[0] / s[1] if s[1] > 0 else float("nan")
    lines = [f"F5.2g (B4c): rho {p['rho']:g}, R {P['R']:g}, T {P['T']:g}, kappa Q {kap:g}, {len(pairs)} grown "
             f"sprinklings, {len(refs)} reference sprinklings; base seed {base}; mean +- SE"]
    inst, cond = {}, {}
    over = sum(r["over"] for r in pairs)
    inst["no overflow"] = over == 0
    d0 = _ms([r["dens0"] - 1 for r in pairs])
    d1 = _ms([r["dens1"] - 1 for r in pairs])
    inst["density kappa Q 0"] = abs(d0[0]) + 3 * d0[1] < float(p["tol_dens"])
    inst[f"density kappa Q {kap:g}"] = abs(d1[0]) + 3 * d1[1] < float(p["tol_dens"])
    lines.append(f"  overflow {over}; lowest realised L {min(r['minL'] for r in pairs):+.4f}; density - 1 "
                 f"{_fmt(d0, '+.4f')} (0), {_fmt(d1, '+.4f')} ({kap:g})")
    g0 = _ms([gh(r["flat"]) for r in pairs])
    g1 = _ms([gh(r["field"]) for r in pairs])
    Gm = _ms([gh(r["field"]) - gh(r["flat"]) for r in pairs])
    f0 = _ms([gh(r["flat"]) for r in refs])
    f1 = _ms([gh(r["field"]) for r in refs])
    Gr = _ms([gh(r["field"]) - gh(r["flat"]) for r in refs])
    inst["grown flat arm carries no fall"] = abs(g0[0]) <= nse * g0[1]
    inst["reference flat arm carries no fall"] = abs(f0[0]) <= nse * f0[1]
    inst["reference SE"] = Gr[1] <= float(p["tol_ref_se"])
    inst["realised events match the regenerated sprinkling"] = True   # grown_order raises otherwise
    lines.append(f"  grown: g_hat {_fmt(g1)} ({kap:g}), {_fmt(g0)} (0); G {_fmt(Gm)}; pairs per order "
                 f"{np.mean([r['field'][2] for r in pairs]):.0f}")
    lines.append(f"  reference (box_g + kernel interior): g_hat {_fmt(f1)}, flat {_fmt(f0)}; G_ref {_fmt(Gr)}")
    ratio = Gm[0] / Gr[0] - 1
    se_r = (Gm[0] / Gr[0]) * math.sqrt((Gm[1] / Gm[0]) ** 2 + (Gr[1] / Gr[0]) ** 2)
    cond["fall as the geometry"] = abs(ratio) <= float(p["tol_fall"])
    lines.append(f"  G / G_ref - 1 = {ratio:+.4f} +- {se_r:.4f} (tol {p['tol_fall']})")
    # reported
    rm = np.nanmean([r["field"][3] for r in pairs])
    ref = _ref(P, kap)
    rg, dg = interior_dg(P)
    tm = 0.5 * sum(p["fall"]["t_band"]) + 0.25 * sum(p["fall"]["dt_band"])
    Lr = lambda r: float(ref(np.array([tm]), np.array([r]))[0] + kap * np.interp(r, rg, dg))
    gc = (Lr(rm + 0.01) - Lr(rm - 0.01)) / 0.02
    gr = _ms([r["grad"] for r in pairs])
    ms = _ms([r["mass"] for r in pairs])
    kf = D.kernel_factor(P)
    gN = kap * ms[0] / (4 * math.pi * rm ** 2) * float(kf(np.array([rm]))[0])
    lines.append(f"  reported: continuum dL/dr of the reference at r {rm:.3f}, t {tm:.2f}: {gc:.5f} (G_ref / it "
                 f"{Gr[0] / gc:.3f}: the readout's discreteness bias); the grown order's own dL/dr (r 1-2, t 3-7) "
                 f"{_fmt(gr)}; Newton kappa m/(4 pi r^2) k(r) with its realised active mass {ms[0]:.4f}: {gN:.5f}")
    inst = {k: bool(v) for k, v in inst.items()}
    cond = {k: bool(v) for k, v in cond.items()}
    lines.append("instrument: " + "; ".join(f"{k}: {'OK' if v else 'FAILS'}" for k, v in inst.items()))
    lines.append("conditions: " + "; ".join(f"{k}: {'holds' if v else 'DOES NOT HOLD'}" for k, v in cond.items()))
    status = "INSTRUMENT_FAILED" if not all(inst.values()) else ("PASSED" if all(cond.values()) else "FAILED")
    lines.append(f"cost: {np.mean([r['time'] for r in pairs]) / 2:.0f} s per growth ({time.time() - t0:.0f}s)")
    summary = {"G": Gm, "G_ref": Gr, "ratio-1": (ratio, se_r), "g_flat": g0, "g_ref_flat": f0, "grad": gr,
               "mass": ms, "dLdr_cont": gc, "newton": gN}
    return Result(status, lines, {"instrument": inst, "conditions": cond, "summary": summary})
