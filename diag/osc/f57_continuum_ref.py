"""F5.7 development (decides nothing): continuum reference for the passive fall of an extended oscillon.

The sine-Gordon field on the 2+1 metric ds^2 = -Pi^2 dt^2 + Pi^(2b) (dx^2 + dy^2), Pi = exp(L(t, r)), L the continuum
field of the inserted static load (F5.radial_L of kappa q_ext, the same as in f57_passive_dev), solved on a 2D grid.
b = -1 is the grown order's metric: its cone test d^2 < Pi^4 dt^2 and proper time Pi^2 dt^2 - d^2 / Pi^2 (f55_growth),
with realised coordinate density rho / Pi = sqrt(g) rho. b = 0 keeps space flat (the first version of this reference).
    p = Pi^(2b-1) phi_t,   p_t = div(Pi grad phi) - Pi^(1+2b) sin phi,   phi_t = Pi^(1-2b) p     (staggered leapfrog)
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


def run(T, kappa, Q, d, dx=0.1, A=3.0, R0=3.0, a=1.5, half=22.0, flat_phi0=False, b=-1.0):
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
        return div - Pi ** (1 + 2 * b) * np.sin(phi)
    if flat_phi0:
        # order-like equation phi = phi0 - G_curved * sin phi with phi0 the FLAT free wave (as in the grown-order
        # runs): the curved operator acting on phi0 is an extra source, Pi box_c phi0 =
        # (Pi - 1/Pi) lap phi0 + grad Pi . grad phi0 + Pi_t phi0_t / Pi^2   (phi0_tt = lap phi0)
        from diag.osc import osc_2p1_order as OO
        tf, rf, fr0 = OO.radial_solution(A, R0, T + 0.1, False, rmax=RB.max() + 2)
        drf = rf[1] - rf[0]; dtf = tf[1] - tf[0]
        f_r = np.gradient(fr0, drf, axis=1); f_t = np.gradient(fr0, dtf, axis=0)
        f_lap = np.gradient(f_t, dtf, axis=0)
        Lr_tab = np.gradient(Ls, 0.02, axis=1); Lt_tab = np.gradient(Ls, 0.02, axis=0)
        cB = np.where(RB > 0, (Xg - d) / np.maximum(RB, 1e-9), 0.0); c0 = np.where(R > 0, Xg / np.maximum(R, 1e-9), 0.0)
        sB = np.where(RB > 0, Yg / np.maximum(RB, 1e-9), 0.0); s0 = np.where(R > 0, Yg / np.maximum(R, 1e-9), 0.0)
        dotdir = cB * c0 + sB * s0

        def at_load(tab, t):
            i = min(int(t / 0.02), tg.size - 2); w = t / 0.02 - i
            Lr = (1 - w) * tab[i] + w * tab[i + 1]
            return (1 - fr) * Lr[ir] + fr * Lr[ir + 1]

        def src(t, Pi):
            tt = np.full(RB.shape, t)
            lap = OO.interp(tf, rf, f_lap, tt, RB); fr_ = OO.interp(tf, rf, f_r, tt, RB); ft_ = OO.interp(tf, rf, f_t, tt, RB)
            return ((Pi - Pi ** (2 * b - 1)) * lap + Pi * at_load(Lr_tab, t) * dotdir * fr_
                    - (2 * b - 1) * Pi ** (2 * b - 1) * at_load(Lt_tab, t) * ft_)
    else:
        def src(t, Pi):
            return 0.0
    p += 0.5 * dt * (force(phi, np.exp(Lat(0.0))) - src(0.0, np.exp(Lat(0.0))))  # half step for p
    nb = int(round(T / 0.5))
    # per 0.5 slab, as stored by f57_passive_dev: (sum w x, sum w) for V and phi^2 over r_B < 5 and < 3, each
    # weighted by the order's realised event density exp(-L); then the energy density over r_B < 5 and < 3
    S = np.zeros((nb, 12))
    m5, m3 = RB < 5.0, RB < 3.0
    n = int(round(T / dt))
    for s in range(1, n + 1):
        phi_old = phi
        phi = phi + dt * np.exp((1 - 2 * b) * Lat((s - 0.5) * dt)) * p
        t = s * dt
        L = Lat(t)
        ib = min(int(t / 0.5), nb - 1)
        wd = np.exp(-L); V = 1 - np.cos(phi); P2 = phi * phi
        gx, gy = np.gradient(phi, dx); pt = (phi - phi_old) / dt
        E = 0.5 * pt * pt * np.exp(-2 * L) + 0.5 * np.exp(2 * b * L) * (gx * gx + gy * gy) + V
        row = []
        for mm in (m5, m3):
            for W in (V * wd, P2 * wd):
                row += [(W[mm] * Xg[mm]).sum(), W[mm].sum()]
        for mm in (m5, m3):
            row += [(E[mm] * Xg[mm]).sum(), E[mm].sum()]
        S[ib] += row
        Pi = np.exp(L)
        p += dt * (force(phi, Pi) - src(t, Pi))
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
    ap.add_argument("--flat-phi0", action="store_true", help="the order-like equation with the flat free wave phi0")
    ap.add_argument("--b", type=float, default=-1.0, help="spatial metric exponent (-1: the grown order)")
    a = ap.parse_args()
    t, S1 = run(a.T, a.kappa, a.Q, a.d, a.dx, flat_phi0=a.flat_phi0, b=a.b)
    _, S0 = run(a.T, 0.0, a.Q, a.d, a.dx, flat_phi0=a.flat_phi0, b=a.b)
    D = drift(S1, S0, a.win); tw = t[:D.shape[0]] + (a.win - 1) * 0.25
    print(f"window {a.win * 0.5:g}; centre t  " + "  ".join(f"{n:>9s}" for n in NAMES))
    for i in range(D.shape[0]):
        print(f"  {tw[i]:5.2f}   " + "  ".join(f"{v:+9.4f}" for v in D[i]))
