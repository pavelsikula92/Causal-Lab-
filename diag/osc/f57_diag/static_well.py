"""F5.7 diagnosis (decides nothing): the field in a STATIC potential well L(r) (the continuum field of the load at t = 12,
held fixed in time, entering as Lextra with kappa = 0: cones, proper time and thinning from it) vs no well, same
candidates; A small (linear) or 3. Readout: the axial V profile per slab (as f57_passive_dev).
    python diag/osc/f57_diag/static_well.py A SEED [GEO [RHO]]   (RHO default 6)"""
import sys, math, pickle, numpy as np
sys.path.insert(0, ".")
from diag.osc import f57_passive_dev as P
B3, O, F5, FG, B0, derive_seed = P.B3, P.O, P.F5, P.FG, P.B0, P.derive_seed
A, s = float(sys.argv[1]), int(sys.argv[2]); GEO = int(sys.argv[3]) if len(sys.argv) > 3 else 3
RHO_ARG = float(sys.argv[4]) if len(sys.argv) > 4 else 6.0
rho, T, d, Lmin, Q, a, kap = RHO_ARG, 12.0, 5.0, -1.2, 40.0, 1.5, 0.01
X = T + d + 6.0
seed = derive_seed(49100, "F57decomp", 6, s)
t, x, y = B3.sprinkle_pyramid(rho * math.exp(-Lmin), X, X, T, seed)
mark = np.random.default_rng(derive_seed(seed, "marks")).uniform(0, 1, t.size)
rB = np.hypot(x - d, y); r0 = np.hypot(x, y)
tgf, rgf, free = O.radial_solution(A, 3.0, T, False, rmax=2 * X + 2)
phi0 = O.interp(tgf, rgf, free, t, rB)
rg = (np.arange(int((2 * X + 8) / 0.02)) + 0.5) * 0.02; tg = np.arange(0, T + 1e-9, 0.02)
qs = np.where(rg < a, Q * 2 / (math.pi * a * a) * (1 - rg ** 2 / a ** 2), 0.0)
Lstat = F5.radial_L(tg, rg, np.tile(kap * qs, (tg.size, 1)))[-1]
wL = B0.weight_table("B", rho, B3.CALIB); tc = 1.15 * (12.0 * 25.0 / (math.pi * rho)) ** (1.0 / 3.0)
out = {}
for name, Lx in (("well", np.interp(r0, rg, Lstat)), ("flat", np.zeros(t.size))):
    real, phi, L, Pi, q, ls, le, links, over = FG.grow(t, x, y, mark, phi0, rho, 1.0, 0.0, wL, tc * tc, Lmin, -2.0, -1.0, X, X,
                                                       0.25, 0.5, 0.5, True, 0.0, Lx, np.zeros(t.size), 0.0, GEO)
    H = []
    for s0 in np.arange(0.0, T - 0.5 + 1e-9, 0.5):
        mh = real & (t >= s0) & (t < s0 + 0.5) & (np.abs(y) < 2.5) & (np.abs(x - d) < 6.0)
        H.append(np.histogram(x[mh] - d, bins=24, range=(-6.0, 6.0), weights=1 - np.cos(phi[mh]))[0])
    out[name] = np.array(H)
out["Lstat_at"] = {r: float(np.interp(r, rg, Lstat)) for r in (0.0, 1.0, 2.0, 3.0, 5.0, 8.0)}
pickle.dump(out, open(f"diag/out/f57_diag/static_A{A:g}" + ("" if GEO == 3 else f"_g{GEO}") + ("" if rho == 6.0 else f"_rho{rho:g}")
                      + f"_s{s}.pkl", "wb")); print("done", A, s, out["Lstat_at"], flush=True)
