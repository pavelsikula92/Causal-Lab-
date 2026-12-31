"""F5.7a step 2 (development, decides nothing): the response of the B-rule retarded sum to a PRESCRIBED source on the
static-well order, against the exact continuum Green solution in the same metric.

The source J(t, x) = g(r_s) [static] or cos(omega t) g(r_s) [osc], g = exp(-r_s^2 / w^2) / (pi w^2), centred at (xs, 0),
on from t = 0, enters as q_ext with a tiny kappa (1e-4), so the order's geometry stays the static well (or flat). With
own = 0 and phi0 = 0, the order gives psi = (L - L_extra) / kappa = -(1/rho) sum w(n) J(u) exactly.
Continuum: box_g psi = J, i.e. p = Pi^(2b-1) psi_t, p_t = div(Pi grad psi) - Pi^(1+2b) J, psi_t = Pi^(1-2b) p (b = -1,
the order's metric; Pi = 1 for flat), on a 2D grid. Readout: psi averaged in bins along the axis (|y| < 1) per slab.
    python diag/osc/f57_diag/kernel_response.py order GEOM KIND XS SEED [GEO [RHO]]   (GEOM well|flat, KIND static|osc; GEO 7 diag.; RHO default 8)
    python diag/osc/f57_diag/kernel_response.py cont  GEOM KIND XS [B]   (B: spatial metric exponent, default -1)
"""
import sys, math, pickle
import numpy as np
sys.path.insert(0, ".")
from diag.osc import f57_passive_dev as P, f57_continuum_ref as CR
B3, FG, B0, derive_seed = P.B3, P.FG, P.B0, P.derive_seed
RHO, T, X, Lmin, KAP, W, OMEGA = 8.0, 10.0, 18.0, -1.2, 1e-4, 1.0, 0.8
XB = np.arange(-8.0, 8.01, 0.5); SL = np.arange(0.0, T + 1e-9, 0.5)
tgL, rgL, LsL = CR.load_L(12.0, 0.01, 40.0, 1.5, 2 * X + 8)
Lstat = LsL[-1]


def J(t, x, y, kind, xs):
    g = np.exp(-((x - xs) ** 2 + y ** 2) / W ** 2) / (math.pi * W ** 2)
    return g if kind == "static" else np.cos(OMEGA * t) * g


def bin_psi(t, x, y, psi):
    out = np.full((SL.size - 1, XB.size - 1), np.nan)
    m = np.abs(y) < 1.0
    for i in range(SL.size - 1):
        mi = m & (t >= SL[i]) & (t < SL[i + 1])
        s_, _ = np.histogram(x[mi], bins=XB, weights=psi[mi]); c_, _ = np.histogram(x[mi], bins=XB)
        out[i] = np.where(c_ > 0, s_ / np.maximum(c_, 1), np.nan)
    return out


mode, geom, kind, xs = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
if mode == "order":
    s = int(sys.argv[5]); GEO = int(sys.argv[6]) if len(sys.argv) > 6 else 3
    RHO = float(sys.argv[7]) if len(sys.argv) > 7 else RHO
    seed = derive_seed(49100, "F57a_kernel", RHO, s)
    t, x, y = B3.sprinkle_pyramid(RHO * math.exp(-Lmin), X, X, T, seed)
    mark = np.random.default_rng(derive_seed(seed, "marks")).uniform(0, 1, t.size)
    Lx = np.interp(np.hypot(x, y), rgL, Lstat) if geom == "well" else np.zeros(t.size)
    wL = B0.weight_table("B", RHO, B3.CALIB); tc = 1.15 * (12.0 * 25.0 / (math.pi * RHO)) ** (1.0 / 3.0)
    real, phi, L, Pi, q, ls, le, links, over = FG.grow(t, x, y, mark, np.zeros(t.size), RHO, 1.0, KAP, wL, tc * tc, Lmin,
                                                       -2.0, -1.0, X, X, 0.25, 0.5, 0.5, True, 0.0, Lx,
                                                       J(t, x, y, kind, xs), 0.0, GEO)
    psi = (L - Lx) / KAP
    B = bin_psi(t[real], x[real], y[real], psi[real])
    fn = (f"diag/out/f57_diag/kresp_order_{geom}_{kind}_x{xs:g}" + ("" if GEO == 3 else f"_g{GEO}")
          + ("" if RHO == 8.0 else f"_rho{RHO:g}") + f"_s{s}.pkl")
else:
    b, dx, half = float(sys.argv[5]) if len(sys.argv) > 5 else -1.0, 0.1, X
    xs_ = np.arange(-half, half + 1e-9, dx); Xg, Yg = np.meshgrid(xs_, xs_, indexing="ij")
    Lg = np.interp(np.hypot(Xg, Yg), rgL, Lstat) if geom == "well" else np.zeros_like(Xg)
    Pi = np.exp(Lg); dt = 0.4 * dx
    Px = 0.5 * (Pi[1:, :] + Pi[:-1, :]); Py = 0.5 * (Pi[:, 1:] + Pi[:, :-1])
    psi = np.zeros_like(Xg); p = np.zeros_like(Xg)
    def force(psi, t):
        fx = Px * (psi[1:, :] - psi[:-1, :]) / dx; fy = Py * (psi[:, 1:] - psi[:, :-1]) / dx
        div = np.zeros_like(psi); div[1:-1, :] += (fx[1:, :] - fx[:-1, :]) / dx; div[:, 1:-1] += (fy[:, 1:] - fy[:, :-1]) / dx
        return div - Pi ** (1 + 2 * b) * J(t, Xg, Yg, kind, xs)
    p += 0.5 * dt * force(psi, 0.0)
    strip = np.abs(Yg) < 1.0
    jb = np.clip(((Xg[strip] - XB[0]) / 0.5).astype(int), 0, XB.size - 2); inx = (Xg[strip] >= XB[0]) & (Xg[strip] < XB[-1])
    wgt = np.exp(-Lg[strip])   # event density e^-L, as the order's realised events
    S = np.zeros((SL.size - 1, XB.size - 1)); C = np.zeros_like(S)
    for k in range(1, int(round(T / dt)) + 1):
        psi = psi + dt * Pi ** (1 - 2 * b) * p; t = k * dt
        i = min(int(t / 0.5), SL.size - 2)
        S[i] += np.bincount(jb[inx], weights=(psi[strip] * wgt)[inx], minlength=XB.size - 1)
        C[i] += np.bincount(jb[inx], weights=wgt[inx], minlength=XB.size - 1)
        p += dt * force(psi, t)
    B = S / C
    fn = f"diag/out/f57_diag/kresp_cont_{geom}_{kind}_x{xs:g}" + ("" if b == -1.0 else f"_b{b:g}") + ".pkl"
pickle.dump(B, open(fn, "wb")); print("done", fn, flush=True)
