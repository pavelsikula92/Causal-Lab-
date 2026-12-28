import sys, numpy as np
sys.path.insert(0, ".")
from diag.osc import osc_2p1_order as OO
def run(L0, b, flat, T=12.0, dx=0.1, A=3.0, R0=3.0, half=20.0):
    xs = np.arange(-half, half + 1e-9, dx); Xg, Yg = np.meshgrid(xs, xs, indexing="ij"); R = np.hypot(Xg, Yg)
    Pi = np.exp(L0); dt = 0.4 * dx
    phi = A * np.exp(-R ** 2 / R0 ** 2); p = np.zeros_like(phi)
    if flat:
        tf, rf, f0 = OO.radial_solution(A, R0, T + 0.1, False, rmax=R.max() + 2)
        f_t = np.gradient(f0, tf[1] - tf[0], axis=0); f_lap = np.gradient(f_t, tf[1] - tf[0], axis=0)
    def force(phi, t):
        fx = Pi * (phi[1:, :] - phi[:-1, :]) / dx; fy = Pi * (phi[:, 1:] - phi[:, :-1]) / dx
        div = np.zeros_like(phi); div[1:-1, :] += (fx[1:, :] - fx[:-1, :]) / dx; div[:, 1:-1] += (fy[:, 1:] - fy[:, :-1]) / dx
        F = div - Pi ** (1 + 2 * b) * np.sin(phi)
        if flat:
            F = F - (Pi - Pi ** (2 * b - 1)) * OO.interp(tf, rf, f_lap, np.full(R.shape, t), R)
        return F
    p += 0.5 * dt * force(phi, 0.0); m = R < 5; out = np.zeros((int(T / 0.25), 2))
    for s in range(1, int(round(T / dt)) + 1):
        phi = phi + dt * Pi ** (1 - 2 * b) * p; t = s * dt
        V = (1 - np.cos(phi))[m]; out[min(int(t / 0.25), out.shape[0] - 1)] += [V.sum(), (V * R[m] ** 2).sum()]
        p += dt * force(phi, t)
    return out
import pickle
for L0 in (0.0, -0.15):
    for flat in (False, True):
        pickle.dump(run(L0, -1.0, flat), open(f"diag/out/f57_diag/ucont_{L0:g}_{int(flat)}.pkl", "wb"))
print("ok")
