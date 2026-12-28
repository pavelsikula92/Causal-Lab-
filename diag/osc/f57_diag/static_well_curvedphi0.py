"""F5.7 diagnosis (decides nothing): as static_well.py ("well" case), but with the free part phi0 of the field rule
taken as the free massless wave of the same initial data in the CURVED static metric (continuum,
ds^2 = -Pi^2 dt^2 + Pi^-2 dx^2, 2D grid), instead of the flat free wave. Separates the flat-phi0 inconsistency from the
order's retarded sum.
    python diag/osc/f57_diag/static_well_curvedphi0.py A SEED"""
import sys, math, pickle, numpy as np
sys.path.insert(0, ".")
from diag.osc import f57_passive_dev as P, f57_continuum_ref as CR
B3, FG, B0, derive_seed = P.B3, P.FG, P.B0, P.derive_seed
A, s = float(sys.argv[1]), int(sys.argv[2])
rho, T, d, Lmin = 6.0, 12.0, 5.0, -1.2
X = T + d + 6.0
seed = derive_seed(49100, "F57decomp", 6, s)
t, x, y = B3.sprinkle_pyramid(rho * math.exp(-Lmin), X, X, T, seed)
mark = np.random.default_rng(derive_seed(seed, "marks")).uniform(0, 1, t.size)
r0 = np.hypot(x, y)
# curved free wave on a grid covering the candidates
dx = 0.1; xs = np.arange(-X - 1, X + 1 + 1e-9, dx); Xg, Yg = np.meshgrid(xs, xs, indexing="ij"); R = np.hypot(Xg, Yg)
tg, rg, Ls = CR.load_L(T, 0.01, 40.0, 1.5, R.max() + 8.0)
Lg = np.interp(R, rg, Ls[-1]); Pi = np.exp(Lg); dt = 0.4 * dx
f = A * np.exp(-((Xg - d) ** 2 + Yg ** 2) / 9.0); pm = np.zeros_like(f)
Px = 0.5 * (Pi[1:, :] + Pi[:-1, :]); Py = 0.5 * (Pi[:, 1:] + Pi[:, :-1])
def lap(f):
    fx = Px * (f[1:, :] - f[:-1, :]) / dx; fy = Py * (f[:, 1:] - f[:, :-1]) / dx
    div = np.zeros_like(f); div[1:-1, :] += (fx[1:, :] - fx[:-1, :]) / dx; div[:, 1:-1] += (fy[:, 1:] - fy[:, :-1]) / dx
    return div
frames = [f.astype(np.float32)]; every = int(round(0.1 / dt))
pm += 0.5 * dt * lap(f)
for k in range(1, int(round((T + 0.2) / dt)) + 1):
    f = f + dt * Pi ** 3 * pm
    pm += dt * lap(f)
    if k % every == 0:
        frames.append(f.astype(np.float32))
frames = np.array(frames)
it = np.clip((t / 0.1).astype(int), 0, frames.shape[0] - 2); wt = t / 0.1 - it
ix = np.clip(((x - xs[0]) / dx).astype(int), 0, xs.size - 2); wx = (x - xs[0]) / dx - ix
iy = np.clip(((y - xs[0]) / dx).astype(int), 0, xs.size - 2); wy = (y - xs[0]) / dx - iy
phi0 = np.zeros(t.size)
for a_, wa in ((0, 1 - wt), (1, wt)):
    for b_, wb in ((0, 1 - wx), (1, wx)):
        for c_, wc in ((0, 1 - wy), (1, wy)):
            phi0 += wa * wb * wc * frames[it + a_, ix + b_, iy + c_]
del frames
wL = B0.weight_table("B", rho, B3.CALIB); tc = 1.15 * (12.0 * 25.0 / (math.pi * rho)) ** (1.0 / 3.0)
Lx = np.interp(r0, rg, Ls[-1])
real, phi, L, Pi_, q, ls, le, links, over = FG.grow(t, x, y, mark, phi0, rho, 1.0, 0.0, wL, tc * tc, Lmin, -2.0, -1.0, X, X,
                                                    0.25, 0.5, 0.5, True, 0.0, Lx, np.zeros(t.size), 0.0, 3)
H = []
for s0 in np.arange(0.0, T - 0.5 + 1e-9, 0.5):
    mh = real & (t >= s0) & (t < s0 + 0.5) & (np.abs(y) < 2.5) & (np.abs(x - d) < 6.0)
    H.append(np.histogram(x[mh] - d, bins=24, range=(-6.0, 6.0), weights=1 - np.cos(phi[mh]))[0])
pickle.dump({"well_curved_phi0": np.array(H)}, open(f"diag/out/f57_diag/static_curved_A{A:g}_s{s}.pkl", "wb"))
print("done", A, s, flush=True)
