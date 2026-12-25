"""B4-O step 1b (decides nothing): is the order's oscillon the oscillon of its own noise-softened theory?
Runs osc_2p1_order on one sprinkling, measures s^2(t) (within-bin variance of phi - phi_exact in the core), and compares
the binned mean field with radial continuum solutions of phi_tt = lap phi - m2 sin phi for m2 = 1 (bare) and
m2 = exp(-<s^2>/2) (Gaussian noise softening <sin phi> = e^(-s^2/2) sin <phi>), on the same (t, r) bins."""
import sys, math, pickle
import numpy as np
from core.order.sprinkle import derive_seed
from diag.osc import osc_2p1_order as O


def radial_m2(A, R0, T, m2, dr=0.02, rmax=30.0):
    N = int(rmax / dr); r = (np.arange(N) + 0.5) * dr; dt = 0.4 * dr
    p = A * np.exp(-r * r / (R0 * R0)); v = np.zeros(N); rp, rm = r + 0.5 * dr, r - 0.5 * dr
    def acc(p):
        pm = np.concatenate([[p[0]], p[:-1]]); pp = np.concatenate([p[1:], [p[-1]]])
        return (rp * (pp - p) - rm * (p - pm)) / (r * dr * dr) - m2 * np.sin(p)
    ts, out = [0.0], [p.copy()]; a = acc(p); every = int(round(0.02 / dt))
    for s in range(1, int(round(T / dt)) + 1):
        v += 0.5 * dt * a; p = p + dt * v; a = acc(p); v += 0.5 * dt * a
        if s % every == 0:
            ts.append(s * dt); out.append(p.copy())
    return np.array(ts), r, np.array(out)


if __name__ == "__main__":
    rho, T = float(sys.argv[1]), float(sys.argv[2])
    out = O.run(rho, T, derive_seed(48000, "B4O2", rho, 0))
    pickle.dump(out, open(f"diag/osc/meanfield_rho{rho:g}_T{T:g}.pkl", "wb"))
    tb, rb, mean, s2 = out["tb"], out["rb"], out["mean"], out["s2"]
    tc, rc = 0.5 * (tb[1:] + tb[:-1]), 0.5 * (rb[1:] + rb[:-1])
    print(f"rho {rho:g} T {T:g}: N {out['N']}, {out['sec']:.0f} s; s^2 per slab:", np.round(s2, 3))
    s2m = float(np.nanmean(s2[tc > 1.0]))
    core = rc < 4.0
    for label, m2 in (("bare m2 = 1", 1.0), (f"softened m2 = e^(-{s2m:.3f}/2) = {math.exp(-s2m / 2):.4f}", math.exp(-s2m / 2))):
        tg, rg, tab = radial_m2(3.0, 3.0, T, m2)
        pred = np.array([[O.interp(tg, rg, tab, np.array([a]), np.array([b]))[0] for b in rc] for a in tc])
        d = (mean - pred)[:, core]
        rms = np.sqrt(np.nanmean(d ** 2, axis=1))
        print(f"  {label}: rms(mean field - continuum) per slab", np.round(rms, 3), f"overall {np.sqrt(np.nanmean(d**2)):.3f}")
