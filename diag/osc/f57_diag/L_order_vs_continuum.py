import math, time, numpy as np, sys
sys.path.insert(0, ".")
from diag.osc import f57_passive_dev as P
src = open("diag/osc/f57_passive_dev.py").read()
# reuse module globals
B3, O, F5, FG, B0, derive_seed = P.B3, P.O, P.F5, P.FG, P.B0, P.derive_seed
rho, T, kap, Q, d, a, Lmin = 6.0, 12.0, 0.01, 40.0, 5.0, 1.5, -1.2
X = T + d + 6.0
seed = derive_seed(49100, "F57pdev", rho, 0)
t, x, y = B3.sprinkle_pyramid(rho * math.exp(-Lmin), X, X, T, seed)
mark = np.random.default_rng(derive_seed(seed, "marks")).uniform(0, 1, t.size)
rB = np.hypot(x - d, y); r0 = np.hypot(x, y)
phi0 = np.zeros(t.size)  # no oscillon: only the load's field
qext = np.where(r0 < a, Q * 2 / (math.pi * a * a) * (1 - r0 ** 2 / a ** 2), 0.0)
wL = B0.weight_table("B", rho, B3.CALIB); tc = 1.15 * (12.0 * 25.0 / (math.pi * rho)) ** (1.0 / 3.0)
t0 = time.time()
real, phi, L, Pi, q, ls, le, links, over = FG.grow(t, x, y, mark, phi0, rho, 1.0, kap, wL, tc * tc, Lmin, -2.0, -1.0, X, X,
                                                   0.25, 0.5, 0.5, True, 0.0, np.zeros(t.size), qext, 0.0)
print("grow", time.time() - t0, "s; overflow", over)
rg = (np.arange(int((2 * X + 8) / 0.02)) + 0.5) * 0.02; tg = np.arange(0, T + 1e-9, 0.02)
qs = np.where(rg < a, Q * 2 / (math.pi * a * a) * (1 - rg ** 2 / a ** 2), 0.0)
Ls = F5.radial_L(tg, rg, np.tile(kap * qs, (tg.size, 1)))
print(" t     r    L_order(mean of candidates)   L_cont")
for tt in (4.0, 8.0, 11.0):
    for rr in (0.5, 2.0, 3.0, 5.0, 7.0, 9.0):
        m = (np.abs(t - tt) < 0.25) & (np.abs(r0 - rr) < 0.25)
        print(f" {tt:4.1f}  {rr:4.1f}   {L[m].mean():+.4f} (n {m.sum()})   {Ls[int(tt/0.02), int(rr/0.02)]:+.4f}")
