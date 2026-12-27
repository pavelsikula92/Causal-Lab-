"""F5.7 development (decides nothing): continuum reference for the passive fall of an extended oscillon.

The sine-Gordon field on the 2+1 metric ds^2 = -Pi^2 dt^2 + dx^2 + dy^2, Pi = exp(L(t, r)), L the continuum field of
the inserted static load (F5.radial_L of kappa q_ext, the same as in f57_passive_dev), solved on a 2D grid:
    p = phi_t / Pi,   p_t = div(Pi grad phi) - Pi sin phi,   phi_t = Pi p     (staggered leapfrog)
from the Gaussian A exp(-r_B^2/R0^2) at rest at (d, 0). Readouts of the centroid of V = 1 - cos phi over |X - X_B| < 5, summed over
time slabs of 0.5 as in the order readout:
coordinate-weighted, and weighted by the realised event density of the grown order, proportional to exp(-L).
The oscillon's own gravity is left out (symmetric about its centre to first order).

    python -m diag.osc.f57_continuum_ref --T 12 --kappa 0.01 --Q 40 --d 5 --dx 0.1
"""
import argparse, math
import numpy as np
from diag.osc import f55_dev as F5


def load_L(T, kappa, Q, a, rmax):
    rg = (np.arange(int(rmax / 0.02)) + 0.5) * 0.02
    tg = np.arange(0, T + 1e-9, 0.02)
    qs = np.where(rg < a, Q * 2 / (math.pi * a * a) * (1 - rg ** 2 / a ** 2), 0.0)
    return tg, rg, F5.radial_L(tg, rg, np.tile(kappa * qs, (tg.size, 1)))


def run(T, kappa, Q, d, dx=0.1, A=3.0, R0=3.0, a=1.5, half=22.0):
    xs = np.arange(d - half, d + half + 1e-9, dx); ys = np.arange(-half, half + 1e-9, dx)
    Xg, Yg = np.meshgrid(xs, ys, indexing="ij")
    R = np.hypot(Xg, Yg); RB = np.hypot(Xg - d, Yg)
    tg, rg, Ls = load_L(T, kappa, Q, a, R.max() + 8.0)
    ir = np.minimum((R / 0.02).astype(int), rg.size - 2); fr = R / 0.02 - 0.5 - ir; fr = np.clip(fr, 0, 1)

    def Lat(t):
        i = min(int(t / 0.02), tg.size - 2); w = t / 0.02 - i
        Lr = (1 - w) * Ls[i] + w * Ls[i + 1]
        return (1 - fr) * Lr[ir] + fr * Lr[ir + 1]
    dt = 0.4 * dx
    phi = A * np.exp(-RB ** 2 / R0 ** 2); p = np.zeros_like(phi)

    def force(phi, Pi):
        Px = 0.5 * (Pi[1:, :] + Pi[:-1, :]); Py = 0.5 * (Pi[:, 1:] + Pi[:, :-1])
        fx = Px * (phi[1:, :] - phi[:-1, :]) / dx; fy = Py * (phi[:, 1:] - phi[:, :-1]) / dx
        div = np.zeros_like(phi)
        div[1:-1, :] += (fx[1:, :] - fx[:-1, :]) / dx; div[:, 1:-1] += (fy[:, 1:] - fy[:, :-1]) / dx
        return div - Pi * np.sin(phi)
    p += 0.5 * dt * force(phi, np.exp(Lat(0.0)))  # half step for p
    nb = int(round(T / 0.5))
    # per 0.5 slab, as stored by f57_passive_dev: (sum w x, sum w) for V and phi^2 over r_B < 5 and < 3, each
    # weighted by the order's realised event density exp(-L); then the energy density over r_B < 5 and < 3
    S = np.zeros((nb, 12))
    m5, m3 = RB < 5.0, RB < 3.0
    n = int(round(T / dt))
    for s in range(1, n + 1):
        phi_old = phi
        phi = phi + dt * np.exp(Lat((s - 0.5) * dt)) * p
        t = s * dt
        L = Lat(t)
        b = min(int(t / 0.5), nb - 1)
        wd = np.exp(-L); V = 1 - np.cos(phi); P2 = phi * phi
        gx, gy = np.gradient(phi, dx); pt = (phi - phi_old) / dt
        E = 0.5 * pt * pt * np.exp(-2 * L) + 0.5 * (gx * gx + gy * gy) + V
        row = []
        for mm in (m5, m3):
            for W in (V * wd, P2 * wd):
                row += [(W[mm] * Xg[mm]).sum(), W[mm].sum()]
        for mm in (m5, m3):
            row += [(E[mm] * Xg[mm]).sum(), E[mm].sum()]
        S[b] += row
        p += dt * force(phi, np.exp(L))
    return (np.arange(nb) + 0.5) * 0.5, S


NAMES = ["V r<5", "phi2 r<5", "V r<3", "phi2 r<3", "E r<5", "E r<3"]


def drift(S1, S0, win):
    """Centroid drift (kappa minus kappa 0) per readout over running windows of `win` slabs, ratio of sums."""
    out = []
    for i in range(S1.shape[0] - win + 1):
        a, b = S1[i:i + win].sum(0), S0[i:i + win].sum(0)
        out.append([a[2 * k] / a[2 * k + 1] - b[2 * k] / b[2 * k + 1] for k in range(S1.shape[1] // 2)])
    return np.array(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, default=12.0); ap.add_argument("--kappa", type=float, default=0.01)
    ap.add_argument("--Q", type=float, default=40.0); ap.add_argument("--d", type=float, default=5.0)
    ap.add_argument("--dx", type=float, default=0.1); ap.add_argument("--win", type=int, default=7)
    a = ap.parse_args()
    t, S1 = run(a.T, a.kappa, a.Q, a.d, a.dx)
    _, S0 = run(a.T, 0.0, a.Q, a.d, a.dx)
    D = drift(S1, S0, a.win); tw = t[:D.shape[0]] + (a.win - 1) * 0.25
    print(f"window {a.win * 0.5:g}; centre t  " + "  ".join(f"{n:>9s}" for n in NAMES))
    for i in range(D.shape[0]):
        print(f"  {tw[i]:5.2f}   " + "  ".join(f"{v:+9.4f}" for v in D[i]))
