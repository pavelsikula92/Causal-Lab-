"""
B4, the continuum of the theory for a switched static ball load (development; decides nothing)
=============================================================================================
box_g L = kappa s(t) q0(r) on the metric of the theory -Pi^2 dt^2 + Pi^-2 dx^2, Pi = e^L (sqrt(-g) = Pi^-2,
sqrt(-g) g^ij = delta_ij):
    d_t(e^{-4L} d_t L) = lap L - kappa s q0 e^{-2L}
(spherical, method of lines, RK4; outer edge far beyond the light cone). The static limit lap L = kappa q0 e^{-2L} has
the exterior -A/r with A = (kappa / 4 pi) int q0 e^{-2L} d^3x (the load counted per proper volume: the order sums over
its realised events).

    python -m diag.b4_continuum
"""
from __future__ import annotations

import math

import numpy as np

from diag.b4_growth import P0, q0, smooth, cont_linear


def solve(P, T=None, dr=0.01, cfl=0.4, Rmax=None, linear=False):
    """L(t, r) on the grid; returns (ts, r, L[t, r]) sampled every 0.05 in t."""
    T = P["T"] if T is None else T
    Rmax = T + P["a"] + 2.0 if Rmax is None else Rmax
    r = np.arange(0.0, Rmax + dr / 2, dr)
    qq = P["kappa"] * q0(r, P["Q"], P["a"])
    dt = cfl * dr
    L = np.zeros_like(r)
    U = np.zeros_like(r)

    def lap(L):
        out = np.empty_like(L)
        out[1:-1] = (L[2:] - 2 * L[1:-1] + L[:-2]) / dr ** 2 + (L[2:] - L[:-2]) / (r[1:-1] * dr)
        out[0] = 6.0 * (L[1] - L[0]) / dr ** 2
        out[-1] = 0.0
        return out

    def rhs(t, L, U):
        s = float(smooth(t, P["t1"], P["t2"]))
        if linear:
            return U, lap(L) - s * qq
        return np.exp(4 * L) * U, lap(L) - s * qq * np.exp(-2 * L)

    ts, out = [], []
    t = 0.0
    nsteps = int(math.ceil(T / dt))
    every = max(1, int(round(0.05 / dt)))
    for i in range(nsteps + 1):
        if i % every == 0:
            ts.append(t)
            out.append(L.copy())
        k1 = rhs(t, L, U)
        k2 = rhs(t + dt / 2, L + dt / 2 * k1[0], U + dt / 2 * k1[1])
        k3 = rhs(t + dt / 2, L + dt / 2 * k2[0], U + dt / 2 * k2[1])
        k4 = rhs(t + dt, L + dt * k3[0], U + dt * k3[1])
        L = L + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        U = U + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        t += dt
    return np.array(ts), r, np.array(out)


class Ref:
    """interpolation of the continuum L(t, r) at events."""

    def __init__(self, P, **kw):
        self.ts, self.r, self.L = solve(P, **kw)

    def __call__(self, t, r):
        t = np.asarray(t, float)
        r = np.asarray(r, float)
        it = np.clip(np.searchsorted(self.ts, t) - 1, 0, self.ts.size - 2)
        ft = (t - self.ts[it]) / (self.ts[it + 1] - self.ts[it])
        dr = self.r[1] - self.r[0]
        ir = np.clip((r / dr).astype(int), 0, self.r.size - 2)
        fr = r / dr - ir
        a = self.L[it, ir] * (1 - fr) + self.L[it, ir + 1] * fr
        b = self.L[it + 1, ir] * (1 - fr) + self.L[it + 1, ir + 1] * fr
        return a * (1 - ft) + b * ft


def main():
    for kQ in (0.25, 0.5, 1.0):
        P = dict(P0, kappa=kQ, Q=1.0, T=7.0)
        lin = Ref(P, linear=True)
        nl = Ref(P)
        rr = np.array([1.5, 2.0, 2.5, 3.0, 3.5])
        print(f"kQ {kQ}: linear check vs exact {np.max(np.abs(lin(6.5, rr) / cont_linear(6.5, rr, P) - 1)):.2e}; "
              f"nonlinear/linear at t 6.5: {np.round(nl(6.5, rr) / lin(6.5, rr), 4)}; at t 7: "
              f"{np.round(nl(7.0, rr) / lin(7.0, rr), 4)}; L(0, 7) {nl(7.0, 0.0):.4f}")


if __name__ == "__main__":
    main()
