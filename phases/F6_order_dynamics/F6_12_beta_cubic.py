"""
F6.12 -- beta of the order: the cubic static action along the exponential metric at n = kT = 4
================================================================================================

NOT FROZEN. Card docs/F6_12_card_draft.md (draft 1, 2 Dec 2026). Development code: diag/ov3_beta2.py (optics and
volumes to third order), diag/ov3_beta3.py (the action to third order, order of integration swapped). Derivation:
docs/derivations/order_variation_OV3.md, sections 10.1-10.7.

What is computed
----------------
The expected smeared BD action (3+1, eps rho = 1, l_k = 1) of the static planar metric
    g = -e^{-2u} dt^2 + e^{2u} dx^2,  u = (b/2) h,  h(z) = 2 Re(c1 e^{ikz} + c2 e^{2ikz}),
read at the age cut T = n/k (the young field of F6.8g), as a power series in b to third order, phase-averaged over 8
phases (c1 = (A/2) e^{i th}, c2 = (C/2) e^{2i th}). D_j(A, C) is the b^j coefficient of the action density.
- D20 = the A^2 coefficient (amplitudes (1, 0), second order); K_hat_dir = -8 D20 / k^2.
- D21 = the A^2 C coefficient (amplitudes (1, 1), third order).
- beta(k) - 1 = D21 / (3 D20) = -kappa3 / (8 K_hat_dir),  kappa3 = 64 D21 / (3 k^2).

Method (OV3 10.7): for each s (Gauss panels of the kernel, geometric panels down to 1e-6, n_s nodes each) the past at
the age cut is the optical ball T_xy(b; r) <= R(s) = sqrt(T^2 - s/l2); its radius is inverted to third order along each
direction and the radial integral gains boundary terms at R. Pair integrand m P_x P_y g_k(w0 (1 + v)) as a series in b,
the interval volumes to third order (T3 of the stratified medium; bulk, surface and delta' terms). Directions: the
angle nodes of F6.8a, cos > 0 doubled (z -> -z symmetry). One task = one direction of one row.

Numerics notes (development, 1-2 Dec):
- n_s = 16 (8 is not enough at small k);
- the node counts of the volume quadrature are fixed per row (adv = 2kT);
- S - 1 = em1 x is passed directly to the point construction (the "sliver digits" of F6.8c): S = 1 + em1 x loses ~4
  digits for long near-null pairs, and the cancelling optical bulk and surface terms amplified that to ~1e-3 in K_hat_dir
  at k 0.06.

Reading (stated before the run): at n = 4, kappa3(k) = kappa30 - k^2 (d1 ln(1/k) + d0) over the five k; beta0 =
1 - kappa30 / 8 (K_hat_dir -> 1).

Instruments (INSTRUMENT_FAILED if any fails)
--------------------------------------------
I1 the conformal cubic (index fixed, density e^{4bh}): K3_c = D3(1, 1) / (4.5 k^2) at the five k, n = 4; fit intercept
   within tol_I1 of 1;
I2 the geometry: T3 against the exact ray (check_t3) and the series volumes of vols_v against vol123 (independent code,
   itself checked against brute-force volumes in development);
I3 the uniform null (k = 0, density e^{3bh}): D1/D0, D2/D0, D3/D0 = 3, 4.5, 4.5 exactly;
I4 the level: rows (0.045, n 4) and (0.12, n 4) at mult 2 (radial and angular nodes): |diff kappa3| <= tol_level;
I5 the quadratic part: K_hat_dir against the F6.8g combination (16 K_ab - 6 K_c - 8 K_bb)/2 at n = 4, judged at
   k >= 0.06 and reported at k 0.045 (decision 66: at T 89 the reference F6.8g, made with n_s 8, is less accurate than
   this code; part level moved K_hat_dir at k 0.045 by 2e-5, the difference to F6.8g is 1.3e-3).

Criterion (proposal): PASSED if |beta0 - 1| <= 0.01; FAILED if > 0.03; UNDECIDED otherwise.

Parts (revision of 2 Dec, after the first development run was stopped at 8/714 tasks):
- main: the judged rows (n = 4), I1, I2, I3, I5 and the reading (beta0);
- level: I4 (the level-1 rows at the check points come from the cache of main);
- report: the rows at n = 3 and 6 (reported only).
The verdict of the test is that of part main, provided that part level passes (otherwise INSTRUMENT_FAILED).
Every direction is cached in results/F6_order_dynamics/F6.12/cache under the hashes of this file, ov3_beta2,
ov3_beta3 and F6_08a; an interrupted part continues from its cache.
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
from core.stats.parallel import parallel_map
from core.testing import Result
from diag import ov3_beta2 as B2
from diag import ov3_beta3 as B3
from diag.ov3_beta2 import Diamond, Medium, check_t3, vol123
from phases.F6_order_dynamics import F6_08a_bd_action_conformal as F68A
from phases.F6_order_dynamics.F6_08a_bd_action_conformal import _A4, angle_nodes

# F6.8g, frozen record results/F6_order_dynamics/F6.8g/20261121T183904Z_main_seed0_86ec1e05 (n = 4): K_bb, K_c, K_ab
F68G_N4 = {0.045: (0.961275, 0.970949, 0.970934), 0.06: (0.936968, 0.952450, 0.952413),
           0.08: (0.897659, 0.922752, 0.922682), 0.10: (0.851748, 0.888100, 0.887991),
           0.12: (0.800174, 0.849175, 0.849022)}

TEST = {
    "id": "F6.12",
    "phase": "F6",
    "title": "beta of the order: the cubic static action along the exponential metric at n = kT = 4",
    "theory_part": "the field equation of the order at second order in the field (OV3 10)",
    "question": "Does the cubic static part of the expected BD action vanish along the exponential metric "
                "(omega, nu) = (-U, 2U) at fixed n = kT = 4 as k l_k -> 0, so that beta = 1 - kappa3/8 = 1?",
    "method": "perturbative third order (OV3 10.7): optical ball at the age cut, radius inverted to third order, "
              "interval volumes with T3; one task per direction; fixed-n fit kappa30 - k^2 (d1 ln(1/k) + d0)",
    "prediction": "beta0 = 1 (BD continuum theorem plus covariance, young field)",
    "criterion": "PASSED if |beta0 - 1| <= 0.01; FAILED if > 0.03; else UNDECIDED; INSTRUMENT_FAILED if I1-I5 fails",
    "null_model": "uniform index (k = 0): the action density is exactly e^{3b h} times the flat one",
    "level": "chain",
    "meters": [],
    "depends_on": ["F6.8a", "F6.8g"],
    "params": {"ks": [0.045, 0.06, 0.08, 0.10, 0.12], "n_judge": 4.0, "n_report": [3.0, 6.0],
               "check": [0.045, 0.12], "conformal": True, "n_s": 16, "s_top": 12.0, "quad": [4, 12, 0.5, 8],
               "hfd": 0.05, "nth": 8, "null_T": 8.0,
               "tol_I1": 2e-3, "tol_t3": 1e-4, "tol_vol": 1e-6, "tol_null": 1e-5, "tol_level": 2e-3,
               "tol_null2": 1e-3, "tol_null3": 1e-2,
               "tol_I5": 1e-3, "i5_kmin": 0.06, "tol_pass": 0.01, "tol_fail": 0.03, "cache": True},
    "parts": {"main": {"groups": ["judge", "conf", "null", "geom"]},
              "level": {"groups": ["level"]},
              "report": {"groups": ["report"]}},
    "quick": {"ks": [0.5], "n_report": [3.0], "check": [0.5], "conformal": False, "n_s": 2, "cache": False},
    "estimate": "main ~70, level ~85, report ~170 CPU-h on the author's PC (from the first tasks of the 2 Dec run, "
                "+-50 %); every direction is cached, an interrupted part continues from its cache",
}


# ============================================================================ tasks

def _row_dirs(k, T, mult):
    cos, wa = angle_nodes(2.0 * k, T, mult)
    sel = cos > 0
    return cos[sel], 2.0 * wa[sel]


def _dir_task(k, T, CO, amps, order, oind, pdens, mult, nth, n_s, s_top, quad, hfd):
    cs = B3.combos_of(amps, nth)
    return B3.dir_contrib((k, T, CO, cs, order, oind, pdens, mult, n_s, s_top, tuple(quad), hfd, 12, 2.0 * k * T))


def _assemble(row, parts):
    """D (per amplitude pair, orders 0..order) of one row from its direction parts (row_par of ov3_beta3)."""
    cs = B3.combos_of(row["amps"], row["nth"])
    tot = np.zeros((cs.shape[0], row["order"] + 1))
    for i, cc in enumerate(cs):
        hx = 2.0 * float(np.real(cc[0] + cc[1]))
        tot[i] += [(row["pdens"] * hx) ** j / math.factorial(j) for j in range(row["order"] + 1)]
    for w, part in zip(row["wa"], parts):
        tot += w * np.asarray(part)
    D = _A4 * tot.reshape(len(row["amps"]), row["nth"], row["order"] + 1).mean(1)
    return {amp: D[i] for i, amp in enumerate(row["amps"])}


def check_vols(cases=None):
    """vols_v (the volumes of the action code) against vol123 (independent prolate code, brute-force checked):
    max relative difference of V1, V2, V3 over the cases (one phase, x at the origin, y = -L n)."""
    if cases is None:
        cases = [(0.7, 1.0, 0.6, 0.4, (0.6, 0.0, 0.8), 2.0, 1.2), (0.4, -0.8, 1.0, 0.0, (0.0, 0.6, 0.8), 5.0, 0.5),
                 (0.12, 1.0, 1.0, 0.9, (0.8, 0.0, 0.6), 20.0, 1.0)]
    worst = 0.0
    rows = []
    for k, A, C, th, nv, L, tau in cases:
        nv = np.asarray(nv, float) / np.linalg.norm(nv)
        Y = (-L * nv)[None, :]
        cs = np.array([(0.5 * A * np.exp(1j * th), 0.5 * C * np.exp(2j * th))])
        vo = B3.vols_v(k, Y, np.array([tau * tau]), cs, 3, 1.0, 1.0, (8, 24, 1.0, 16))
        med = Medium(k, A, C, th, (0.0, 0.0, 1.0))
        an = vol123(med, Diamond(Y[0], np.zeros(3)), tau * tau, 1.0, nsig=24, nte=96, nph=48, nl=48)
        V0 = float(vo["V0"][0])
        rel = []
        for j in (1, 2, 3):
            a = float(vo["v"][0, j, 0]) * V0
            b = float(an[f"V{j}"])
            rel.append(abs(a - b) / max(abs(b), 1e-300))
        worst = max(worst, max(rel))
        rows.append({"case": (k, A, C, th, L, tau), "rel": rel})
    return worst, rows


_FILE = Path(__file__).resolve()
# The cache key carries the hash of the version of this file whose computing code it was made with (2e3a1b87, 3 Dec).
# Changes after it touch only the evaluation (6 Dec, decision 66: the I5 rule), not what a cached task computes; the
# record still carries the hash of the file as run. Any change to a computing function must replace this constant
# with the new file hash.
_COMPUTE_SHA = "2e3a1b87fcd3f49ae55638433ba3a0291e7fb9f245bdccb1433238cc80092b4c"
_CACHE = _FILE.parents[2] / "results" / "F6_order_dynamics" / "F6.12" / "cache"


def _key(kind, args):
    code = {f: provenance.sha256_file(Path(m.__file__)) for f, m in
            (("file", None), ("B2", B2), ("B3", B3), ("F68A", F68A)) if m is not None}
    code["file"] = _COMPUTE_SHA
    return hashlib.sha256(json.dumps({"kind": kind, "args": args, "code": code}, sort_keys=True,
                                     default=str).encode()).hexdigest()[:32]


def s0_exact(T, n_s=48):
    """The flat action density at age T (the order 0 of the uniform null), by a 1D integral over s:
    s0 = A4 [1 + 4 pi Int ds f(s) I(R, s)], I = Int_0^R r^2 / sqrt(r^2 + a) dr = (R T - a ln((R + T)/sqrt a)) / 2,
    a = s/l2, R = sqrt(T^2 - a); f(s) = dt0 F0 (the flat integrand is f(s)/dt0)."""
    cs = B3.combos_of(((1.0, 0.0),), 1)
    nv = B3.direction(0.5)
    tot = 0.0
    se = B3.s_panels(12.0)
    for lo, hi in zip(se[:-1], se[1:]):
        ss, ws = B3._gl(lo, hi, n_s)
        F, _ = B3.pair_series_v(0.0, np.ones((ss.size, 1)) * nv[None, :], ss, cs, 1, 1.0, 3.0, (4, 12, 0.5, 8))
        f = F[0, 0, :] * np.sqrt(1.0 + ss / B3._L2)
        a = ss / B3._L2
        R = np.sqrt(T * T - a)
        tot += float(np.sum(ws * f * 0.5 * (R * T - a * np.log((R + T) / np.sqrt(a)))))
    return float(_A4 * (1.0 + 4.0 * math.pi * tot))


def _dispatch(kind, args, use_cache=False):
    """One task. Directions are cached under the hashes of this file and the code it uses (atomic writes)."""
    path = _CACHE / f"{_key(kind, list(args))}.json" if use_cache else None
    if path is not None and path.exists():
        try:
            return np.asarray(json.loads(path.read_text()))
        except (OSError, ValueError):
            pass
    if kind == "dir":
        out = np.asarray(_dir_task(*args))
    elif kind == "t3":
        return check_t3()
    elif kind == "vol":
        return check_vols()
    else:
        raise ValueError(kind)
    if path is not None:
        try:
            _CACHE.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(f".{os.getpid()}.tmp")
            tmp.write_text(json.dumps(out.tolist()))
            os.replace(tmp, path)
        except OSError:
            pass
    return out


def _kfit(ks, K):
    """K = K0 - k^2 (c1 ln(1/k) + c0); returns (K0, c1, c0, max |res|)."""
    ks = np.asarray(ks, float)
    A = np.c_[np.ones_like(ks), -ks ** 2 * np.log(1 / ks), -ks ** 2]
    c, *_ = np.linalg.lstsq(A, np.asarray(K, float), rcond=None)
    return float(c[0]), float(c[1]), float(c[2]), float(np.max(np.abs(A @ c - K)))


# ============================================================================ run

def run(p, ctx):
    t0 = time.time()
    groups = set(p.get("groups", ["judge", "conf", "null", "geom", "level", "report"]))
    use_cache = bool(p.get("cache", True)) and not ctx.quick
    ks = [float(k) for k in p["ks"]]
    nj = float(p["n_judge"])
    common = dict(nth=int(p["nth"]), n_s=int(p["n_s"]), s_top=float(p["s_top"]), quad=tuple(p["quad"]),
                  hfd=float(p["hfd"]))
    checks = [float(x) for x in p["check"]]
    nrep = [float(x) for x in p["n_report"]]
    rows = []

    def add(tag, k, n, amps, order, oind, pdens, mult=1.0, T=None, nth=None):
        T = n / k if T is None else T
        cos, wa = _row_dirs(k, T, mult)
        rows.append({"tag": tag, "k": k, "n": n, "T": T, "amps": amps, "order": order, "oind": oind, "pdens": pdens,
                     "mult": mult, "cos": cos, "wa": wa, "nth": common["nth"] if nth is None else nth})

    def add_pair(k, n, mult=1.0, suffix=""):
        add(("d2" + suffix, k, n), k, n, ((1.0, 0.0),), 2, 1.0, 1.0, mult=mult)
        add(("d3" + suffix, k, n), k, n, ((1.0, 1.0),), 3, 1.0, 1.0, mult=mult)

    if "judge" in groups:
        for k in ks:
            add_pair(k, nj)
    if "level" in groups:
        for k in checks:
            add_pair(k, nj)                       # level 1 (from the cache of part main when it exists)
            add_pair(k, nj, 2.0, "L2")
    if "report" in groups:
        for n in nrep:
            for k in ks:
                add_pair(k, n)
    if "conf" in groups and p["conformal"]:
        for k in ks:
            add(("conf", k, nj), k, nj, ((1.0, 1.0),), 3, 0.0, 4.0)
    if "null" in groups:
        add(("null", 0.0, 0.0), 0.0, 0.0, ((1.0, 0.0),), 3, 1.0, 3.0, T=float(p["null_T"]), nth=1)
        if "judge" in groups:
            for k in ks:                      # the uniform null at the age of every judged row (draft 2)
                add(("nullT", k, nj), 0.0, 0.0, ((1.0, 0.0),), 3, 1.0, 3.0, T=nj / k, nth=1)

    jobs, owner = [], []
    for ir, r in enumerate(rows):
        for CO in r["cos"]:
            jobs.append(("dir", (r["k"], r["T"], float(CO), r["amps"], r["order"], r["oind"], r["pdens"], r["mult"],
                                 r["nth"], common["n_s"], common["s_top"], common["quad"], common["hfd"]), use_cache))
            owner.append(ir)
    order_idx = sorted(range(len(jobs)), key=lambda i: -(rows[owner[i]]["T"] * rows[owner[i]]["mult"]
                                                          * (1.6 if rows[owner[i]]["order"] == 3 else 1.0)))
    extra = [("t3", (), False), ("vol", (), False)] if "geom" in groups else []
    jobs_sorted = [jobs[i] for i in order_idx] + extra
    res_sorted = parallel_map(_dispatch, jobs_sorted, ctx.workers, ctx.progress,
                              lambda i, r_, d, n: f"[F6.12] task {d}/{n} ({time.time() - t0:.0f}s)")
    res = [None] * len(jobs)
    for pos, i in enumerate(order_idx):
        res[i] = res_sorted[pos]
    parts = {ir: [] for ir in range(len(rows))}
    for i, ir in enumerate(owner):
        parts[ir].append(res[i])
    D = {r["tag"]: _assemble(r, parts[ir]) for ir, r in enumerate(rows)}

    lines = [f"3+1, eps rho = 1 (l_k = 1); metric -e^{{-2u}}dt^2 + e^{{2u}}dx^2, u = (b/2) h, h = A cos kz + C cos 2kz "
             f"(8 phases); age cut T = n/k, judged n = {nj:g}; n_s {common['n_s']}, quad {list(common['quad'])}; "
             f"groups {sorted(groups)}"]

    def reading(k, n, suffix=""):
        d20 = float(D[("d2" + suffix, k, n)][(1.0, 0.0)][2])
        d21 = float(D[("d3" + suffix, k, n)][(1.0, 1.0)][3])
        return {"k": k, "n": n, "T": n / k, "D20": d20, "D21": d21, "K_dir": -8.0 * d20 / k ** 2,
                "beta_m1": d21 / (3.0 * d20), "kappa3": 64.0 * d21 / (3.0 * k ** 2)}

    tab = {}
    for (tag, k, n) in [r["tag"] for r in rows]:
        if tag == "d2":
            tab[(k, n)] = reading(k, n)
    inst, data = {}, {}

    def table(keys):
        lines.append("  k       n   T        K_hat_dir   beta - 1     kappa3      D20             D21")
        for (k, n) in keys:
            r_ = tab[(k, n)]
            lines.append(f"  {k:<7g} {n:<3g} {r_['T']:<8.4g} {r_['K_dir']:.6f}    {r_['beta_m1']:+.6f}    "
                         f"{r_['kappa3']:+.6f}   {r_['D20']:+.6e}   {r_['D21']:+.6e}")

    status = "RECORDED"
    if "judge" in groups:
        # I1
        if "conf" in groups and p["conformal"] and len(ks) >= 4:
            K3c = {k: float(D[("conf", k, nj)][(1.0, 1.0)][3]) / (4.5 * k * k) for k in ks}
            f1 = _kfit(ks, [K3c[k] for k in ks])
            inst["I1"] = abs(f1[0] - 1.0) <= float(p["tol_I1"])
            lines.append("  I1 conformal cubic K3_c at n = 4: " + ", ".join(f"{k:g}: {K3c[k]:.6f}" for k in ks)
                         + f"; intercept {f1[0]:.5f} (max res {f1[3]:.1e}; tol {p['tol_I1']:g}) -> "
                         + ("OK" if inst["I1"] else "FAILS"))
            data["conformal_K3c"] = K3c
        else:
            inst["I1"] = True
            lines.append("  I1 not evaluated (quick run)")
        # I2
        if "geom" in groups:
            t3c, (vol_worst, vol_rows) = res_sorted[-2], res_sorted[-1]
            w3 = max(c_["rel3"] for c_ in t3c)
            inst["I2"] = w3 <= float(p["tol_t3"]) and vol_worst <= float(p["tol_vol"])
            lines.append(f"  I2 T3 against the exact ray: max rel {w3:.1e} (tol {p['tol_t3']:g}); vols_v against vol123: "
                         f"max rel {vol_worst:.1e} (tol {p['tol_vol']:g}) -> {'OK' if inst['I2'] else 'FAILS'}")
            data["t3"], data["vols"] = t3c, vol_rows
        # I3
        if "null" in groups:
            Dn = D[("null", 0.0, 0.0)][(1.0, 0.0)]
            rat = [float(Dn[1] / Dn[0]), float(Dn[2] / Dn[0]), float(Dn[3] / Dn[0])]
            dev = max(abs(rat[0] - 3.0) / 3.0, abs(rat[1] - 4.5) / 4.5, abs(rat[2] - 4.5) / 4.5)
            inst["I3"] = dev <= float(p["tol_null"])
            lines.append(f"  I3 uniform null (k = 0, T {p['null_T']:g}): D1/D0 {rat[0]:.7f}, D2/D0 {rat[1]:.7f}, D3/D0 "
                         f"{rat[2]:.7f} (3, 4.5, 4.5); max rel dev {dev:.1e} (tol {p['tol_null']:g}) -> "
                         + ("OK" if inst["I3"] else "FAILS"))
            data["null_ratios"] = rat
            if "judge" in groups:
                # draft 2: at the age T = n/k of every judged row, against the exact flat density s0(T)
                # (D_j = 3^j/j! s0 exactly), relative to the signal of that row
                ok3, bits, nulls = True, [], {}
                for k in ks:
                    Dk = D[("nullT", k, nj)][(1.0, 0.0)]
                    s0 = s0_exact(nj / k)
                    d2 = float(Dk[2] - 4.5 * s0)
                    d3 = float(Dk[3] - 4.5 * s0)
                    r2 = abs(d2) / abs(tab[(k, nj)]["D20"])
                    r3 = abs(d3) / abs(tab[(k, nj)]["D21"])
                    ok = r2 <= float(p["tol_null2"]) and r3 <= float(p["tol_null3"])
                    ok3 &= ok
                    bits.append(f"T {nj / k:.4g}: dD2/D20 {r2:.1e}, dD3/D21 {r3:.1e}")
                    nulls[f"{k:g}"] = {"T": nj / k, "s0": s0, "D": list(map(float, Dk)), "dD2": d2, "dD3": d3}
                inst["I3"] = inst["I3"] and ok3
                lines.append("  I3 uniform null at the judged ages (exact s0): " + "; ".join(bits)
                             + f" (tol {p['tol_null2']:g}, {p['tol_null3']:g}) -> " + ("OK" if ok3 else "FAILS"))
                data["nulls_judged"] = nulls
        # I5
        ok5, i5 = True, []
        for k in ks:
            if k in F68G_N4:
                bb, cc, ab = F68G_N4[k]
                ref = (16.0 * ab - 6.0 * cc - 8.0 * bb) / 2.0
                dd = abs(tab[(k, nj)]["K_dir"] - ref)
                judged = k >= float(p["i5_kmin"]) - 1e-12
                if judged:
                    ok5 &= dd <= float(p["tol_I5"])
                i5.append(f"{k:g}: {tab[(k, nj)]['K_dir']:.6f} vs {ref:.6f} ({dd:.1e}{'' if judged else ', reported'})")
        inst["I5"] = ok5
        lines.append("  I5 K_hat_dir against F6.8g: " + ("; ".join(i5) if i5 else "no judged k in F6.8g (quick)")
                     + f" (tol {p['tol_I5']:g}, judged at k >= {p['i5_kmin']:g}) -> " + ("OK" if ok5 else "FAILS"))
        table(sorted((k, nj) for k in ks))
        fit = _kfit(ks, [tab[(k, nj)]["kappa3"] for k in ks]) if len(ks) >= 4 else None
        beta0 = 1.0 - fit[0] / 8.0 if fit else float("nan")
        if fit:
            lines.append(f"  fit kappa3 at n = {nj:g}: kappa30 {fit[0]:+.5f}, d1 {fit[1]:.4f}, d0 {fit[2]:.4f}, max res "
                         f"{fit[3]:.1e}; beta0 = {beta0:.5f}")
        if not all(inst.values()):
            status = "INSTRUMENT_FAILED"
        elif math.isnan(beta0):
            status = "UNDECIDED"
        elif abs(beta0 - 1.0) <= float(p["tol_pass"]):
            status = "PASSED"
        elif abs(beta0 - 1.0) > float(p["tol_fail"]):
            status = "FAILED"
        else:
            status = "UNDECIDED"
        lines.append(f"  beta0 at n = {nj:g}: {beta0:.5f} (PASSED |beta0 - 1| <= {p['tol_pass']:g}, FAILED > "
                     f"{p['tol_fail']:g}); the verdict of the test also needs part level (I4)")
        data.update({"fit": fit, "beta0": beta0})
    if "level" in groups:
        ok4 = True
        for k in checks:
            r1 = reading(k, nj)
            r2 = reading(k, nj, "L2")
            dd = abs(r2["kappa3"] - r1["kappa3"])
            ok4 &= dd <= float(p["tol_level"])
            lines.append(f"  I4 k {k:g} n {nj:g}: kappa3 level 1 {r1['kappa3']:+.6f}, level 2 {r2['kappa3']:+.6f}, "
                         f"|diff| {dd:.1e}; K_dir {r1['K_dir']:.6f} / {r2['K_dir']:.6f} -> "
                         + ("OK" if dd <= float(p["tol_level"]) else "FAILS"))
            data.setdefault("level", []).append({"level1": r1, "level2": r2})
        inst["I4"] = ok4
        if "judge" not in groups:
            status = "PASSED" if ok4 else "INSTRUMENT_FAILED"
            lines.append("  part level is the instrument I4 of F6.12: PASSED means that I4 holds")
    if "report" in groups:
        keys = sorted(((k, n) for (k, n) in tab if n in nrep), key=lambda kn: (kn[1], kn[0]))
        if keys:
            table(keys)
        for n in nrep:
            kk = [k for k in ks if (k, n) in tab]
            if len(kk) >= 4:
                f = _kfit(kk, [tab[(k, n)]["kappa3"] for k in kk])
                lines.append(f"  fit kappa3 at n = {n:g} (reported): kappa30 {f[0]:+.5f}, d1 {f[1]:.4f}, d0 {f[2]:.4f}, "
                             f"max res {f[3]:.1e}; beta0 = {1.0 - f[0] / 8.0:.5f}")
                data.setdefault("fits_report", {})[f"{n:g}"] = f
    lines.append(f"cost: {time.time() - t0:.0f} s")
    data.update({"rows": [tab[kn] for kn in sorted(tab)], "instrument": inst,
                 "D": {str(tag): {str(a): list(map(float, v)) for a, v in d.items()} for tag, d in D.items()}})
    return Result(status, lines, data)
