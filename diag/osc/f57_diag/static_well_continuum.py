"""Continuum counterpart of static_well.py (decides nothing): sine-Gordon on ds^2 = -Pi^2 dt^2 + Pi^-2 dx^2, Pi = e^L,
L the load's continuum field at t = 12 held static; axial V profile (|y| < 2.5, weighted by the event density e^-L).
    python diag/osc/f57_diag/static_well_continuum.py A"""
import sys, math, pickle, numpy as np
sys.path.insert(0, ".")
from diag.osc import f57_continuum_ref as CR
A = float(sys.argv[1]); T, d, dx, half, b = 12.0, 5.0, 0.1, 22.0, -1.0
xs = np.arange(d - half, d + half + 1e-9, dx); ys = np.arange(-half, half + 1e-9, dx)
Xg, Yg = np.meshgrid(xs, ys, indexing="ij"); R = np.hypot(Xg, Yg); RB = np.hypot(Xg - d, Yg)
tg, rg, Ls = CR.load_L(T, 0.01, 40.0, 1.5, R.max() + 8.0)
out = {}
for name, L in (("well", np.interp(R, rg, Ls[-1])), ("flat", np.zeros_like(R))):
    Pi = np.exp(L); dt = 0.4 * dx
    phi = A * np.exp(-RB ** 2 / 9.0); p = np.zeros_like(phi)
    Px = 0.5 * (Pi[1:, :] + Pi[:-1, :]); Py = 0.5 * (Pi[:, 1:] + Pi[:, :-1])
    def force(phi):
        fx = Px * (phi[1:, :] - phi[:-1, :]) / dx; fy = Py * (phi[:, 1:] - phi[:, :-1]) / dx
        div = np.zeros_like(phi); div[1:-1, :] += (fx[1:, :] - fx[:-1, :]) / dx; div[:, 1:-1] += (fy[:, 1:] - fy[:, :-1]) / dx
        return div - Pi ** (1 + 2 * b) * np.sin(phi)
    p += 0.5 * dt * force(phi)
    strip = (np.abs(Yg) < 2.5) & (np.abs(Xg - d) < 6.0); jb = ((Xg[strip] - d + 6.0) / 0.5).astype(int).clip(0, 23)
    H = np.zeros((24, 24))
    for s in range(1, int(round(T / dt)) + 1):
        phi = phi + dt * Pi ** (1 - 2 * b) * p; t = s * dt
        H[min(int(t / 0.5), 23)] += np.bincount(jb, weights=((1 - np.cos(phi)) * np.exp(-L))[strip], minlength=24)
        p += dt * force(phi)
    out[name] = H
pickle.dump(out, open(f"diag/out/f57_diag/static_cont_A{A:g}.pkl", "wb"))
t = np.arange(0.25, 12, 0.5); late = t > 8; W, F = out["well"], out["flat"]
print(f"A {A}: late profile well/flat by x-d:", " ".join(f"{-6+0.25+0.5*j:+.1f}:{W[late, j].sum() / F[late, j].sum():.2f}" for j in range(0, 24, 2)))
print("   total V well/flat late:", round(W[late].sum() / F[late].sum(), 3))
