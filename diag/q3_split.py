"""Q.3 development D1b: E[I3] split into I3 of the mean amplitudes and the covariance part (card Q3 draft 1, section 6)."""
import sys, math, time, numpy as np
sys.path.insert(0, '.')
from diag.q3_dev import measures
ts, tdv = 1.0, 2.2
strips = [(-0.34, -0.26), (-0.04, 0.04), (0.26, 0.34)]
xd = np.array([0.0]); td = np.full(1, tdv)

# I3 = ABC - AB - BC - AC + A + B + C ; SETS order A,B,C,AB,BC,AC,ABC
w = np.array([1, 1, 1, -1, -1, -1, 1.0])
h = float(sys.argv[1]); R = int(sys.argv[2])
for rho in [float(a) for a in sys.argv[3].split(",")]:
    a0 = time.time(); K = []
    for r in range(R):
        N, kd = measures(5.0, rho, ts, h, strips, td, xd, 9000 + r)
        K.append(kd[0])
    K = np.array(K)                       # (R, 7)
    I3 = (K**2) @ w
    Kb = K.mean(0); V = K.var(0, ddof=1)
    I3mean_amp = (Kb**2 - V / R) @ w      # unbiased I3 of E K
    cov_part = V @ w                      # E I3 - I3(E K)
    # bootstrap SE of the two parts
    rng = np.random.default_rng(1); bs1 = []; bs2 = []
    for _ in range(300):
        Kr = K[rng.integers(0, R, R)]
        bs1.append(((Kr.mean(0)**2 - Kr.var(0, ddof=1)/R) @ w)); bs2.append(Kr.var(0, ddof=1) @ w)
    print(f"h {h} rho {rho} N~{N} R {R}: E I3 {I3.mean():+.3e} +- {I3.std()/math.sqrt(R):.1e}; "
          f"I3(E K) {I3mean_amp:+.3e} +- {np.std(bs1):.1e}; cov part {cov_part:+.3e} +- {np.std(bs2):.1e}; "
          f"E K_ABC {Kb[6]:+.4f}  ({time.time()-a0:.0f} s)", flush=True)
