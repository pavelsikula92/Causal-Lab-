import sys, math, pickle, numpy as np
sys.path.insert(0, ".")
from diag.osc import f57_passive_dev as P
B3, O, FG, B0, derive_seed = P.B3, P.O, P.FG, P.B0, P.derive_seed
L0, s = float(sys.argv[1]), int(sys.argv[2])
rho, T, d, Lmin = 6.0, 12.0, 5.0, -1.2
X = T + d + 6.0
seed = derive_seed(49100, "F57unif", rho, s)
t, x, y = B3.sprinkle_pyramid(rho * math.exp(-Lmin), X, X, T, seed)
mark = np.random.default_rng(derive_seed(seed, "marks")).uniform(0, 1, t.size)
rB = np.hypot(x - d, y)
tgf, rgf, free = O.radial_solution(3.0, 3.0, T, False, rmax=2 * X + 2)
phi0 = O.interp(tgf, rgf, free, t, rB)
wL = B0.weight_table("B", rho, B3.CALIB); tc = 1.15 * (12.0 * 25.0 / (math.pi * rho)) ** (1.0 / 3.0)
real, phi, L, Pi, q, ls, le, links, over = FG.grow(t, x, y, mark, phi0, rho, 1.0, 0.0, wL, tc * tc, Lmin, -2.0, -1.0, X, X,
                                                   0.25, 0.5, 0.5, True, 0.0, np.full(t.size, L0), np.zeros(t.size), 0.0, 3)
out = []
for s0 in np.arange(0, T, 0.25):
    m = real & (t >= s0) & (t < s0 + 0.25) & (rB < 5)
    V = 1 - np.cos(phi[m]); out.append([V.sum(), (V * rB[m] ** 2).sum()])
pickle.dump(np.array(out), open(f"diag/out/f57_diag/unif_{L0:g}_s{s}.pkl", "wb")); print("done", L0, s, flush=True)
