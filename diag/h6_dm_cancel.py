"""
H6 / F6.13 mixed (development, decides nothing): where the rounding noise of the F6.8b2 null comes from.
At k = 0 the spheroid average Dm = mean[(L/dt) D_xy - broken] of F6.8b2's spheroid_pieces is L^2/dt - L <sigma>, with
<sigma> over the prolate spheroid (weight sigma^2 - te^2) in closed form; compared here in 50 digits (mpmath).
Usage: PYTHONPATH=. python3 diag/h6_dm_cancel.py
"""
import mpmath as mp
import numpy as np

from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S

mp.mp.dps = 50
L2 = S._L2
print("RS, s, Dm (float64 code), Dm (exact), relative error, (dt/tau)^2 * 1e-16")
for RS in (10.0, 100.0, 300.0):
    for s in (1e-8, 1e-4, 1e-1, 3.0):
        dt = np.sqrt(RS * RS + s / L2)
        Dm, Qm, Dxy = S.spheroid_pieces(0.0, 0.3, np.array([[RS]]), np.array([[dt]]), 4, 16, 8)
        L = mp.mpf(RS)
        d = mp.sqrt(L * L + mp.mpf(s) / mp.mpf(L2))
        Sx = d / L
        ex = L * L / d - L * (Sx ** 4 / 2 - Sx ** 2 / 3 - mp.mpf(1) / 6) / (2 * Sx ** 3 / 3 - 2 * Sx / 3)
        amp = float(d * d / (mp.mpf(s) / mp.mpf(L2))) * 1e-16
        print(f"{RS:6.0f} {s:7.0e}  {float(Dm.real[0, 0]):+.12e}  {float(ex):+.12e}  "
              f"{abs(float(Dm.real[0, 0]) / float(ex) - 1):.1e}  {amp:.1e}")
