"""Q.2 development: the exact mean of the chain propagator through a screen opening (1+1, Mecke), crossing classes.

K = aC(1 - abC)^-1, a = 1/2, b = -m^2/rho; E K(x, y) = J0(m tau)/2 (Johnston; Q.1). Every chain from x (below the screen
line t = t_s) to y (above) has exactly one relation whose straight segment crosses t_s; its crossing point x_c labels
the class. E K_A(x, y) = sum of four terms (rho b = -m^2):
  T0 = a [x -> y crosses in A]
  T1 = a (rho b) int dw  J0(m tau_wy)/2 [x -> w crosses in A]         (first element above the screen is w)
  T2 = a (rho b) int dz  J0(m tau_xz)/2 [z -> y crosses in A]         (last element below is z)
  T3 = a (rho b)^2 int dz dw J0(m tau_xz)/2 J0(m tau_wy)/2 [z -> w crosses in A]
The relation z -> w is parametrised by its crossing point x_c, velocity v, and the times alpha (below) and beta (above):
z = (t_s - alpha, x_c - alpha v), w = (t_s + beta, x_c + beta v), dz dw = (alpha + beta) dalpha dbeta dv dx_c.
Check: with the opening = the whole line, E K = J0(m tau_xy)/2.
"""
import math
import numpy as np
from scipy.special import j0

A_AMP = 0.5


def _gl(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def _h(tau2, m):
    return 0.5 * j0(m * np.sqrt(np.maximum(tau2, 0.0)))


def mean_class(m, ts, td, xy, lo, hi, n_xc=48, n_v=96, n_ab=48):
    """E K over chains whose crossing point lies in [lo, hi]; source (0, 0), detector (td, xy)."""
    D = td - ts
    # T0
    xc_dir = xy * ts / td
    T0 = A_AMP if (lo <= xc_dir <= hi and abs(xy) < td) else 0.0
    # x_c panels split at the direct crossing point (the T1/T2 limits switch branch there)
    xcut = sorted({lo, hi, *[c for c in (xc_dir, xy - D, xy + D, -ts, ts) if lo < c < hi]})
    xp = [_gl(a_, b_, n_xc // 2) for a_, b_ in zip(xcut[:-1], xcut[1:])]
    xcs = np.concatenate([p_[0] for p_ in xp]); wxc = np.concatenate([p_[1] for p_ in xp])
    T1 = T2 = T3 = 0.0
    rb = -m * m
    for xc, wx in zip(xcs, wxc):
        if abs(xc) >= ts:
            continue
        # T1: w on the ray x -> (ts, xc), w = (ts + beta, (xc/ts)(ts + beta)), dw = (ts + beta)/ts dbeta dxc
        v = xc / ts
        d = xy - xc
        if abs(d) < D:
            bmax = min((D - d) / (1 - v), (D + d) / (1 + v))
            bb, wb = _gl(0.0, bmax, n_ab)
            tw, xw = ts + bb, xc + bb * v
            T1 += wx * np.sum(wb * (ts + bb) / ts * _h((td - tw) ** 2 - (xy - xw) ** 2, m))
        # T2: z on the ray y -> (ts, xc), z = (ts - alpha, xc - alpha u), u = (xy - xc)/D, dz = (D + alpha)/D
        u = (xy - xc) / D
        if abs(u) < 1:
            amax = min((ts - xc) / (1 - u), (ts + xc) / (1 + u))
            aa, wa = _gl(0.0, amax, n_ab)
            tz, xz = ts - aa, xc - aa * u
            T2 += wx * np.sum(wa * (D + aa) / D * _h(tz ** 2 - xz ** 2, m))
        # T3
        # v panels split where the alpha and beta limits switch branch (v = xc/ts, v = d/D): smooth panels
        cuts = sorted({-1.0, 1.0, *[c for c in (xc / ts, d / D) if -1.0 < c < 1.0]})
        parts = [_gl(a_, b_, n_v // 2) for a_, b_ in zip(cuts[:-1], cuts[1:])]
        vs = np.concatenate([p_[0] for p_ in parts]); wv = np.concatenate([p_[1] for p_ in parts])
        for vv, wvv in zip(vs, wv):
            if abs(d) >= D:
                break
            amax = min((ts - xc) / (1 - vv), (ts + xc) / (1 + vv))
            bmax = min((D - d) / (1 - vv), (D + d) / (1 + vv))
            if amax <= 0 or bmax <= 0:
                continue
            aa, wa = _gl(0.0, amax, n_ab)
            bb, wb = _gl(0.0, bmax, n_ab)
            fz = wa * _h((ts - aa) ** 2 - (xc - aa * vv) ** 2, m)
            gw = wb * _h((D - bb) ** 2 - (d - bb * vv) ** 2, m)
            F0, F1 = fz.sum(), (fz * aa).sum()
            G0, G1 = gw.sum(), (gw * bb).sum()
            T3 += wx * wvv * (F1 * G0 + F0 * G1)
    return T0 + A_AMP * rb * (T1 + T2) + A_AMP * rb * rb * T3, (T0, T1, T2, T3)


if __name__ == "__main__":
    import sys
    m = float(sys.argv[1]) if len(sys.argv) > 1 else 5.0
    ts, td = 1.0, 2.0
    for xy in (0.0, 0.3):
        full, _ = mean_class(m, ts, td, xy, -ts, ts, n_xc=96)
        print(f"check m {m} xy {xy}: full-line class {full:+.6f}  J0/2 {0.5 * j0(m * math.sqrt(td * td - xy * xy)):+.6f}")
