"""
B4-O development, step 1 in 2+1 (decides nothing): does the 2+1 order carry a sine-Gordon oscillon prepared on its
attractor?
====================================================================================================================
Field rule of B1/B2 (F3.15, F5.2c; diag/b0_chain_field.evolve_chain, variant B of decision 17, calibration as there):
    phi(v) = phi_0(v) - (1/rho) sum_{u < v} w(L_uv) sin phi(u),   L the longest chain over the links.
phi_0: the free massless wave of the initial data (radial continuum solver, below); the initial data are the only place
where coordinates enter the dynamics. Initial data: phi = A exp(-r^2/R0^2), phi_t = 0, at the centre of a pyramid
(flat 2+1 Poisson sprinkling, |x|, |y| <= X - t). A 3, R0 3 starts practically on the attractor
(diag/osc/README_osc_20261224.md).

Readout (coordinates, declared): slabs of width 0.5; radial bins of width 0.5 to r 5; the binned field against the exact
radial sine-Gordon solution at the same events (paired): rms error over the core r < 4 per slab, the central value
phi(r < 0.75) of both, and the projection of the core field on the exact one.

    python -m diag.osc.osc_2p1_order --rho 30 --T 8 --seeds 1
"""
from __future__ import annotations

import argparse
import math
import time

import numpy as np

from core.order.sprinkle import derive_seed
from diag import b0_chain_field as B0
from diag.b0_chain_alg import links3
from diag.b0_green2p1 import sprinkle_pyramid


def radial_solution(A, R0, T, mass_term, dr=0.02, rmax=None):
    """phi(t, r) on a grid for phi_tt = phi_rr + phi_r/r - (sin phi if mass_term), phi(0) Gaussian at rest."""
    rmax = rmax or (T + 12.0)
    N = int(rmax / dr)
    r = (np.arange(N) + 0.5) * dr
    dt = 0.4 * dr
    p = A * np.exp(-r * r / (R0 * R0))
    v = np.zeros(N)
    rp, rm = r + 0.5 * dr, r - 0.5 * dr
    out_t, out = [0.0], [p.copy()]
    nstep = int(round(T / dt))
    every = max(1, int(round(0.02 / dt)))

    def acc(p):
        pm = np.concatenate([[p[0]], p[:-1]])
        pp = np.concatenate([p[1:], [p[-1]]])
        a = (rp * (pp - p) - rm * (p - pm)) / (r * dr * dr)
        if mass_term:
            a = a - np.sin(p)
        return a
    a = acc(p)
    for s in range(1, nstep + 1):
        v += 0.5 * dt * a
        p = p + dt * v
        a = acc(p)
        v += 0.5 * dt * a
        if s % every == 0:
            out_t.append(s * dt)
            out.append(p.copy())
    return np.array(out_t), r, np.array(out)


def interp(tg, rg, tab, t, r):
    it = np.clip(np.searchsorted(tg, t) - 1, 0, tg.size - 2)
    ft = (t - tg[it]) / (tg[it + 1] - tg[it])
    dr = rg[1] - rg[0]
    jr = np.clip(((r - rg[0]) / dr).astype(int), 0, rg.size - 2)
    fr = np.clip((r - rg[jr]) / dr, 0, 1)
    a = tab[it, jr] * (1 - fr) + tab[it, jr + 1] * fr
    b = tab[it + 1, jr] * (1 - fr) + tab[it + 1, jr + 1] * fr
    return a * (1 - ft) + b * ft


def run(rho, T, seed, A=3.0, R0=3.0, X=None):
    X = X or (T + 7.0)
    t, x, y = sprinkle_pyramid(rho, X, X, T, seed)
    r = np.hypot(x, y)
    tg, rg, free = radial_solution(A, R0, T, False, rmax=X * 1.5 + 2)
    tg2, rg2, ex = radial_solution(A, R0, T, True, rmax=X * 1.5 + 2)
    phi0 = interp(tg, rg, free, t, r)
    phie = interp(tg2, rg2, ex, t, r)
    t0 = time.time()
    tau_cut = (12.0 * 25.0 / (math.pi * rho)) ** (1.0 / 3.0)
    ptr, idx = links3(t, x, y, tau_cut)
    a, c, beta, _ = B0.newest_calib()
    w = B0.weight_table("B", rho, (a, c, beta))
    phi, nsrc, lmax = B0.evolve_chain(ptr, idx, phi0, float(rho), 1.0, w, 0.0, np.zeros(1), True)
    sec = time.time() - t0
    rows = []
    for s0 in np.arange(0.0, T - 0.5 + 1e-9, 0.5):
        m = (t >= s0) & (t < s0 + 0.5)
        core = m & (r < 4.0)
        cen = m & (r < 0.75)
        err = float(np.sqrt(np.mean((phi[core] - phie[core]) ** 2)))
        proj = float(np.sum(phi[core] * phie[core]) / np.sum(phie[core] ** 2))
        rows.append((s0 + 0.25, float(phi[cen].mean()), float(phie[cen].mean()), err, proj, int(core.sum())))
    # binned mean field and the within-bin noise of phi - phi_exact (s^2: the variance that softens mu sin phi)
    tb = np.arange(0.0, T + 1e-9, 0.5)
    rb = np.arange(0.0, 6.0 + 1e-9, 0.25)
    nt, nr = tb.size - 1, rb.size - 1
    mean = np.full((nt, nr), np.nan)
    mean_ex = np.full((nt, nr), np.nan)
    s2 = np.full(nt, np.nan)
    it = np.digitize(t, tb) - 1
    ir = np.digitize(r, rb) - 1
    res = phi - phie
    for i in range(nt):
        vs, ws = [], []
        for j in range(nr):
            m = (it == i) & (ir == j)
            if m.sum() >= 3:
                mean[i, j] = phi[m].mean()
                mean_ex[i, j] = phie[m].mean()
                if rb[j] < 4.0:
                    vs.append(res[m].var(ddof=1) * m.sum())
                    ws.append(m.sum())
        if ws:
            s2[i] = sum(vs) / sum(ws)
    # centroid of the potential energy density V = 1 - cos(phi) over r < 5, per slab (the oscillon's position readout)
    cen = []
    for s0 in np.arange(0.0, T - 0.5 + 1e-9, 0.5):
        m = (t >= s0) & (t < s0 + 0.5) & (r < 5.0)
        V = 1.0 - np.cos(phi[m]); Ve = 1.0 - np.cos(phie[m])
        cen.append((s0 + 0.25, float(np.sum(V * x[m]) / np.sum(V)), float(np.sum(V * y[m]) / np.sum(V)),
                    float(np.sum(Ve * x[m]) / np.sum(Ve)), float(np.sum(Ve * y[m]) / np.sum(Ve))))
    return {"N": int(t.size), "sec": sec, "rows": rows, "lmax": int(lmax), "cen": cen, "tb": tb, "rb": rb, "mean": mean,
            "mean_ex": mean_ex, "s2": s2}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rho", type=float, default=30.0)
    ap.add_argument("--T", type=float, default=8.0)
    ap.add_argument("--seeds", type=int, default=1)
    a = ap.parse_args()
    for s in range(a.seeds):
        out = run(a.rho, a.T, derive_seed(48000, "B4O2", a.rho, s))
        print(f"seed {s}: N {out['N']}, {out['sec']:.0f} s, L_max {out['lmax']}")
        print("   t    phi_c(order) phi_c(exact)  rms(core)  proj   events")
        for row in out["rows"]:
            print("  %5.2f   %+7.3f      %+7.3f     %6.3f   %5.3f  %d" % row)


if __name__ == "__main__":
    main()
