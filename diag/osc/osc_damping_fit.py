"""B4-O step 1c (decides nothing): does a damped continuum oscillon (phi_tt + g phi_t = lap phi - m2 sin phi) describe
the order's mean field better than the bare or softened one? Uses a saved meanfield pickle."""
import sys, math, pickle
import numpy as np
from diag.osc import osc_2p1_order as O


def radial(A, R0, T, m2, g, dr=0.02, rmax=30.0):
    N = int(rmax / dr); r = (np.arange(N) + 0.5) * dr; dt = 0.4 * dr
    p = A * np.exp(-r * r / (R0 * R0)); v = np.zeros(N); rp, rm = r + 0.5 * dr, r - 0.5 * dr
    def acc(p, v):
        pm = np.concatenate([[p[0]], p[:-1]]); pp = np.concatenate([p[1:], [p[-1]]])
        return (rp * (pp - p) - rm * (p - pm)) / (r * dr * dr) - m2 * np.sin(p) - g * v
    ts, out = [0.0], [p.copy()]; every = int(round(0.02 / dt))
    for s in range(1, int(round(T / dt)) + 1):
        a = acc(p, v); v = v + dt * a; p = p + dt * v
        if s % every == 0:
            ts.append(s * dt); out.append(p.copy())
    return np.array(ts), r, np.array(out)


if __name__ == "__main__":
    d = pickle.load(open(sys.argv[1], "rb"))
    tb, rb, mean = d["tb"], d["rb"], d["mean"]
    tc, rc = 0.5 * (tb[1:] + tb[:-1]), 0.5 * (rb[1:] + rb[:-1]); core = rc < 4.0; T = tb[-1]
    for m2 in (1.0, 1.05, 1.10):
        for g in (0.0, 0.01, 0.02, 0.04):
            tg, rg, tab = radial(3.0, 3.0, T, m2, g)
            pred = np.array([[O.interp(tg, rg, tab, np.array([a]), np.array([b]))[0] for b in rc] for a in tc])
            dd = (mean - pred)[:, core]
            print(f"m2 {m2:.2f} damping {g:.3f}: rms overall {np.sqrt(np.nanmean(dd**2)):.3f}; last 4 slabs {np.sqrt(np.nanmean(dd[-4:]**2)):.3f}", flush=True)
