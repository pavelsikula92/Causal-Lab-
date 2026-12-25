"""
R1 (branch R, decides nothing): rebuild phi(v) of a known free massless field from the events of the diamond D(w, v)
near the future cone of w, on a Poisson sprinkling of flat 3+1.

Continuum identity (R0): phi(v) = dF/ds at s = tau/2, F(s) = s M_s, M_s the mean of phi over the 2-sphere of radius s
on the future cone of w, in the frame of the axis w -> v.

Discrete readout, stage R1a (coordinates used to place the events, as a best case: does the information sit in these
events at all?): the events u of D(w, v) with tau(w, u) <= tau_m (a shell along the cone of w), their radius s_u and
time t_u in the axis frame, kept for s_u in [tau/2 - ds, tau/2]; per event F_u = s_u phi(u); phi_hat(v) = the slope of a
straight fit of F_u against s_u. The sprinkling is Lorentz invariant, so the events are uniform on the shell in the
axis frame whatever the boost of w -> v. The choice of w: uniform among the events with tau(w, v) in a window (so the
axis has the random boosts the box allows); R3 asks for an order-defined rule later.

Stage R1b replaces the coordinates by interval counts (n(w, u) <= m for the shell, s from n(u, v) and n(w, v)).

    python diag/rbranch/r1_reconstruct.py [rho] [n_targets]
"""
from __future__ import annotations

import math
import sys

import numpy as np

RNG = np.random.default_rng(20261225)


def sprinkle(rho, L, T, rng):
    n = rng.poisson(rho * (2 * L) ** 3 * T)
    X = rng.uniform(-L, L, (n, 3))
    t = rng.uniform(0, T, n)
    o = np.argsort(t)
    return t[o], X[o]


# an exact free massless field: a few plane waves and an off-centre spherical pulse
KS = np.array([[1.0, 0.3, -0.2], [-0.4, 0.8, 0.5], [0.2, -0.6, 1.1]])
PH = np.array([0.3, 1.7, -0.9])
AM = np.array([1.0, 0.7, 0.5])
C = np.array([0.6, -0.3, 0.4])


def phi(t, X):
    f = np.zeros(np.shape(t))
    for k, p, a in zip(KS, PH, AM):
        f = f + a * np.cos(X @ k - np.linalg.norm(k) * t + p)
    r = np.linalg.norm(X - C, axis=-1)
    g = lambda x: np.exp(-x * x / 0.5)
    t0 = t + 1.5
    f = f + 2.0 * (g(r - t0) - g(r + t0)) / np.maximum(r, 1e-9)
    return f


def boost_to(u, X0, t0):
    """coordinates relative to (t0, X0) in the rest frame of the timelike vector u = (ut, ux)."""
    tau = math.sqrt(u[0] ** 2 - u[1:] @ u[1:])
    beta = u[1:] / u[0]
    b2 = beta @ beta
    g = 1 / math.sqrt(1 - b2)

    def tr(t, X):
        dt = t - t0
        dX = X - X0
        if b2 < 1e-14:
            return dt, dX
        bx = dX @ beta
        tp = g * (dt - bx)
        Xp = dX + ((g - 1) * bx / b2 - g * dt)[:, None] * beta[None, :]
        return tp, Xp
    return tau, tr


def reconstruct(t, X, F, iv, tau_win, tau_m, ds, rng, quad=False, ret_raw=False, vmax=1.0):
    tv, Xv = t[iv], X[iv]
    dt = tv - t
    d2 = np.sum((Xv - X) ** 2, axis=1)
    tau2 = dt * dt - d2
    cand = (dt > 0) & (tau2 >= tau_win[0] ** 2) & (tau2 < tau_win[1] ** 2)
    cand = np.flatnonzero(cand & (d2 < (vmax * dt) ** 2))
    if cand.size == 0:
        return None
    iw = rng.choice(cand)
    tw, Xw = t[iw], X[iw]
    u = np.concatenate([[tv - tw], Xv - Xw])
    tau, tr = boost_to(u, Xw, tw)
    # events of D(w, v)
    m = (t > tw) & (t < tv)
    idx = np.flatnonzero(m)
    tp, Xp = tr(t[idx], X[idx])
    r = np.linalg.norm(Xp, axis=1)
    twu2 = tp * tp - r * r
    tuv2 = (tau - tp) ** 2 - r * r
    inD = (tp > 0) & (twu2 > 0) & (tuv2 > 0)
    shell = inD & (twu2 <= tau_m ** 2) & (r >= tau / 2 - ds) & (r <= tau / 2)
    k = idx[shell]
    if k.size < 5:
        return None
    s = r[shell]
    Fu = s * F[k]
    if ret_raw:
        return s - tau / 2, Fu, F[iv]
    if quad:
        x = s - tau / 2
        A = np.vstack([x, np.ones_like(x), x * x]).T
        slope = np.linalg.lstsq(A, Fu, rcond=None)[0][0]
    else:
        A = np.vstack([s, np.ones_like(s)]).T
        slope = np.linalg.lstsq(A, Fu, rcond=None)[0][0]
    return slope, F[iv], k.size, tau, float(np.linalg.norm(u[1:]) / u[0])


def main():
    rho = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
    ntg = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    L, T = 4.0, 6.0
    t, X = sprinkle(rho, L, T, RNG)
    F = phi(t, X)
    print(f"rho {rho:g}: {t.size} events; field sd over events {F.std():.3f}")
    tg = np.flatnonzero((t > 4.0) & (t < 5.5) & (np.max(np.abs(X), axis=1) < 1.0))
    tg = RNG.choice(tg, min(ntg, tg.size), replace=False)
    for tau0 in (1.5, 2.5):
        for tau_m in (0.3, 0.5, 0.8):
            for dsf in (0.25, 0.5):
                ds = dsf * tau0
                rows = [reconstruct(t, X, F, iv, (tau0 * 0.95, tau0 * 1.05), tau_m, ds, RNG) for iv in tg]
                rows = [r for r in rows if r is not None]
                if not rows:
                    continue
                e = np.array([a - b for a, b, *_ in rows])
                nev = np.mean([r[2] for r in rows])
                vb = np.mean([r[4] for r in rows])
                print(f"  tau {tau0} tau_m {tau_m} ds {ds:.2f}: error mean {e.mean():+.4f} sd {e.std():.4f} "
                      f"(rms field {F.std():.3f}); events per step {nev:.0f}; mean axis speed {vb:.2f}; n {len(rows)}")


if __name__ == "__main__":
    main()
