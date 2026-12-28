"""F5.7 development in 2+1, passive side (decides nothing): does a prepared oscillon fall in the field of an inserted
static load of the grown order as the theory says?
The growth of f55_growth (gravity on from t = 0, c = 0, the initial-surface term), with an inserted static ball load
q_ext = Q (2/pi a^2)(1 - r^2/a^2) at the origin (a 1) besides the oscillon's own load; the oscillon (A 3, R0 3) at
(d, 0). Readout: the centroid of V = 1 - cos(phi) over |X - X_B| < 5 per slab, on the run with the load (kappa) and on the
same candidates and marks with kappa = 0; the drift D(t) = x(kappa) - x(0) against the continuum test-body fall
x''(t) = -dL_s/dr(t, x) of the inserted load's own field (radial 2+1 solve of L_tt - lap L = -kappa q_ext, from t = 0)."""
import argparse, math, time
import numpy as np
from core.order.sprinkle import derive_seed
from diag import b0_chain_field as B0, b3_growth as B3
from diag.osc import f55_growth as FG, f55_dev as F5, osc_2p1_order as O


def run(rho, T, kappa, Q, d, seed, A=3.0, R0=3.0, Lmin=-1.2, a=1.5, own=1.0, geo=3):
    X = T + d + 6.0
    t, x, y = B3.sprinkle_pyramid(rho * math.exp(-Lmin), X, X, T, seed)
    mark = np.random.default_rng(derive_seed(seed, "marks")).uniform(0, 1, t.size)
    rB = np.hypot(x - d, y)
    tgf, rgf, free = O.radial_solution(A, R0, T, False, rmax=2 * X + 2)
    phi0 = O.interp(tgf, rgf, free, t, rB)
    rr = (np.arange(int((2 * X + 2) / 0.02)) + 0.5) * 0.02
    f0 = -0.5 * (A * np.exp(-rr ** 2 / R0 ** 2)) ** 2
    tff, rff, ffree = F5.free_wave(f0, rr, T)
    r0 = np.hypot(x, y)
    qext = np.where(r0 < a, Q * 2 / (math.pi * a * a) * (1 - r0 ** 2 / a ** 2), 0.0)
    wL = B0.weight_table("B", rho, B3.CALIB)
    tc = 1.15 * (12.0 * 25.0 / (math.pi * rho)) ** (1.0 / 3.0)
    out = {}
    for kap in (kappa, 0.0):
        Lextra = own * 0.5 * kap * O.interp(tff, rff, ffree, t, rB)
        a0 = time.time()
        real, phi, L, Pi, q, ls, le, links, over = FG.grow(t, x, y, mark, phi0, float(rho), 1.0, float(kap), wL, tc * tc,
                                                           Lmin, -2.0, -1.0, X, X, 0.25, 0.5, 0.5, True, 0.0, Lextra, qext, float(own), int(geo))
        cen, sums, hist = [], [], []
        for s0 in np.arange(0.0, T - 0.5 + 1e-9, 0.5):
            sl = real & (t >= s0) & (t < s0 + 0.5)
            m = sl & (rB < 5.0)
            V = 1 - np.cos(phi[m]); cen.append(float(np.sum(V * x[m]) / np.sum(V)))
            row = []
            for rw in (5.0, 3.0):  # per slab sums (numerator, denominator) of V and phi^2 over r_B < rw
                mm = sl & (rB < rw); Vm = 1 - np.cos(phi[mm]); P2 = phi[mm] ** 2
                row += [float(np.sum(Vm * x[mm])), float(np.sum(Vm)), float(np.sum(P2 * x[mm])), float(np.sum(P2))]
            sums.append(row)
            mh = sl & (np.abs(y) < 2.5) & (np.abs(x - d) < 6.0)  # V profile along the axis, bins of 0.5 in x - d
            Vh = 1 - np.cos(phi[mh])
            hist.append(np.histogram(x[mh] - d, bins=24, range=(-6.0, 6.0), weights=Vh)[0])
        out[kap] = {"cen": np.array(cen), "sums": np.array(sums), "hist": np.array(hist), "sec": time.time() - a0, "over": int(over),
                    "minL": float(L[real].min())}
    # continuum test-body fall in the inserted load's field
    rg = (np.arange(int((2 * X + 8) / 0.02)) + 0.5) * 0.02
    tg = np.arange(0, T + 1e-9, 0.02)
    qs = np.where(rg < a, Q * 2 / (math.pi * a * a) * (1 - rg ** 2 / a ** 2), 0.0)
    Ls = F5.radial_L(tg, rg, np.tile(kappa * qs, (tg.size, 1)))
    xb, vb, dt = d, 0.0, 0.02
    fall = [0.0]
    for i in range(tg.size - 1):
        j = int(xb / 0.02)
        gr = (Ls[i, j + 1] - Ls[i, j - 1]) / 0.04
        vb += -gr * dt; xb += vb * dt; fall.append(xb - d)
    tc_ = np.arange(0.25, T - 0.25 + 1e-9, 0.5)
    out["fall_cont"] = np.interp(tc_, tg, np.array(fall))
    out["t"] = tc_
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--rho", type=float, default=10.0); ap.add_argument("--T", type=float, default=10.0)
    ap.add_argument("--kappa", type=float, default=0.01); ap.add_argument("--Q", type=float, default=200.0)
    ap.add_argument("--d", type=float, default=5.0); ap.add_argument("--seeds", type=int, default=1)
    a = ap.parse_args()
    D = []
    for s in range(a.seeds):
        o = run(a.rho, a.T, a.kappa, a.Q, a.d, derive_seed(49100, "F57pdev", a.rho, s))
        D.append(o[a.kappa]["cen"] - o[0.0]["cen"])
        print(f"seed {s}: {o[a.kappa]['sec']:.0f}+{o[0.0]['sec']:.0f} s, overflow {o[a.kappa]['over']}, min L {o[a.kappa]['minL']:+.3f}", flush=True)
    D = np.array(D); t = o["t"]; fc = o["fall_cont"]
    print("   t     drift(order)   +- SE     continuum test body")
    for i in range(0, t.size, 2):
        se = D[:, i].std(ddof=1) / math.sqrt(D.shape[0]) if D.shape[0] > 1 else float("nan")
        print(f"  {t[i]:5.2f}   {D[:, i].mean():+.4f}      {se:.4f}      {fc[i]:+.4f}")
    late = t > a.T - 3
    num = (D[:, late] * fc[late]).sum(axis=1) / (fc[late] ** 2).sum()
    print(f"late ratio drift/continuum per sprinkling: {np.round(num, 3)}; mean {num.mean():.3f}")
