"""
B4b development (decides nothing): the readouts of a grown order around the ball load against references that carry
the two instrument properties found after F5.2e (decision 81; diag/out/b4_kernel_interior_20261217.txt,
diag/out/b4_shape_mass_20261217.txt):

  * the shot noise of the inserted source: the conditional linear reference L_cond(v) = -kappa c sum_u Wbar(tau_uv) q(u)
    over the REALISED source events u (flat, Poisson-mean MV8 weight over the past shell; its expectation over the
    sprinkling is the linear continuum times the kernel factor k(r));
  * the linear response of the C0 instrument inside the source (Poisson-mean MV8 weight + counterterm): the static
    self-consistent solution L = -kappa gbar * (q e^{-2L}) + kappa ctd q gives the active mass
    m_pred = int q e^{-2L} / int q.

Per sprinkling (paired with kappa 0 and 0.01 of the same seed):
  A      = sum L / sum L_cond over the band events (exterior given the realised source; theory: 1, the static exterior
           is harmonic, all nonlinearity of the exterior sits in the source). Ratio of sums, not a projection: under
           load the shell tau <= tc of the curved order picks other source events than the flat L_cond does (the
           shell lies near the cone, tau^2 shifts by about 4 L d^2), which decorrelates L and L_cond event by event
           while their means agree;
  dn     = n - n_cond (shape exponents over 8 radial bins of the band);
  m      = realised source mass (t 2-6, r < a) over that of kappa 0 (active mass; theory: m_pred).
"""
from __future__ import annotations

import math

import numpy as np

from diag import b4_growth as G

BAND_R = (1.5, 3.5)
BAND_T = (6.0, 7.0)
MASS_T = (2.0, 6.0)


def wbar_table(P, n=2001):
    from scipy.stats import poisson
    rho = P["rho"]
    W, ctd, c, tc2 = G.kernel(rho, P["mv"])
    kk = np.arange(P["kmax"] + 1)
    sg = np.linspace(0.0, math.sqrt(tc2), n)
    wb = np.array([np.sum(W[:kk.size] * poisson.pmf(kk, rho * math.pi * s ** 4 / 24.0)) for s in sg])
    return sg, wb, c, tc2, ctd


def positions(P, seed, o):
    """the candidates of the growth run (regenerated from the seed) and the indices of its realised events."""
    t, x, y, z, _ = G.sprinkle_cyl(P["rho"] * math.exp(-2 * P["Lmin"]), P["R"], P["T"], seed)
    idx = np.searchsorted(t.astype(np.float32), o["t"])
    if idx.size and (idx.max() >= t.size or not np.all(t[idx].astype(np.float32) == o["t"])):
        raise RuntimeError("realised events do not match the regenerated sprinkling")
    return t, x, y, z, idx


def cond_ref(P, seed, o, kappa, tab):
    sg, wb, c, tc2, _ = tab
    t, x, y, z, idx = positions(P, seed, o)
    r = np.sqrt(x * x + y * y + z * z)
    q = G.smooth(t, P["t1"], P["t2"]) * G.q0(r, P["Q"], P["a"])
    src = idx[q[idx] > 0]
    rr, tr = o["r"].astype(float), o["t"].astype(float)
    m = (rr >= BAND_R[0]) & (rr < BAND_R[1]) & (tr >= BAND_T[0]) & (tr < BAND_T[1])
    v = idx[m]
    Lc = np.zeros(v.size)
    for j0 in range(0, v.size, 400):
        vv = v[j0:j0 + 400]
        dt = t[vv][:, None] - t[src][None, :]
        d2 = (x[vv][:, None] - x[src]) ** 2 + (y[vv][:, None] - y[src]) ** 2 + (z[vv][:, None] - z[src]) ** 2
        tau2 = dt * dt - d2
        ok = (dt > 0) & (tau2 > 0) & (tau2 <= tc2)
        ww = np.where(ok, np.interp(np.sqrt(np.clip(tau2, 0, None)), sg, wb), 0.0)
        Lc[j0:j0 + 400] = -kappa * c * (ww * q[src][None, :]).sum(1)
    return m, Lc


def shape(r, L, edges):
    rc, Lm = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mm = (r >= lo) & (r < hi)
        rc.append(r[mm].mean())
        Lm.append(L[mm].mean())
    Lm = np.array(Lm)
    if not np.all(Lm < 0):
        return float("nan")
    return float(-np.polyfit(np.log(rc), np.log(-Lm), 1)[0])


def source_mass(P, o):
    t, r = o["t"].astype(float), o["r"].astype(float)
    m = (t >= MASS_T[0]) & (t < MASS_T[1]) & (r < P["a"])
    return float(np.sum(G.smooth(t[m], P["t1"], P["t2"]) * G.q0(r[m], P["Q"], P["a"])))


def per_seed(P, seed, o, o0, kappa, tab):
    m, Lc = cond_ref(P, seed, o, kappa, tab)
    L = o["L"].astype(float)[m]
    r = o["r"].astype(float)[m]
    edges = np.linspace(BAND_R[0], BAND_R[1], 9)
    return {"A": float(np.sum(L) / np.sum(Lc)), "Aproj": float(np.sum(L * Lc) / np.sum(Lc * Lc)), "dn": shape(r, L, edges) - shape(r, Lc, edges),
            "m": source_mass(P, o) / source_mass(P, o0)}


def static_mass(P, kappa, nr=101, nmu=801, iters=200):
    """the active mass of the static self-consistent kernel solution, and of the continuum (for comparison)."""
    from scipy.integrate import quad
    sg, wb, c, tc2, ctd = wbar_table(P)
    rho = P["rho"]
    tc = math.sqrt(tc2)
    ds = np.linspace(0.0, 2.0 * P["a"] + 0.1, 401)
    # gbar(d) = c rho int_0^tc wbar(s) s / sqrt(s^2 + d^2) ds  (the static Green weight of the shell)
    gs = np.array([c * rho * quad(lambda s: np.interp(s, sg, wb) * s / math.sqrt(s * s + d * d), 0, tc,
                                  limit=200)[0] for d in ds])
    a = P["a"]
    A = P["Q"] * 105.0 / (32.0 * math.pi * a ** 3)
    rg = np.linspace(0.0, a, nr)
    w = np.gradient(rg)
    mu = np.linspace(-1, 1, nmu)
    qg = A * (1 - rg ** 2 / a ** 2) ** 2
    Kd = np.zeros((nr, nr))
    Kc = np.zeros((nr, nr))
    for i, r in enumerate(rg):
        for j, x in enumerate(rg):
            d = np.sqrt(r * r + x * x - 2 * r * x * mu)
            Kd[i, j] = 2 * math.pi * x * x * w[j] * np.trapezoid(np.interp(d, ds, gs), mu)
            Kc[i, j] = x * x * w[j] / max(r, x, 1e-12)
    out = {}
    for name, K, ct in (("kernel", Kd, ctd), ("continuum", Kc, 0.0)):
        L = np.zeros(nr)
        for _ in range(iters):
            L = -kappa * K @ (qg * np.exp(-2 * L)) + kappa * ct * qg
        out[name] = float(np.sum(rg ** 2 * w * qg * np.exp(-2 * L)) / np.sum(rg ** 2 * w * qg))
    return out
