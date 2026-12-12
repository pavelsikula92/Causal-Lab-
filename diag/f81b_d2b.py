"""
F8.1b-dev, step D2b (development, decides nothing): the BD moments acting on the needle of a point lens.
docs/derivations/f81b_dev.md section 11; decision 71 (D2: no exponent assumed).

The age term of one pair, as for the plane wave (f68i_dev, J = int ds g0(s^2 A(gamma s))), with the point-lens needle
A(c, Y) of f81b_d2. Part 1 (this file): exact alignment, Y = 0, where A = a c^-1/2 for small c. The moments of g0
remove the powers G(1/2) = G(1) = G(3/2) = 0, but not G(2/3); the scaling then predicts

    J(gamma; Y = 0) -> (2/3) a^(-2/3) G(2/3) gamma^(1/3).

At Y = 0 the field is axisymmetric, so the X-integral needs one azimuth and a fine radial grid.
Usage:  python -m diag.f81b_d2b
"""
from __future__ import annotations

import math
import os

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline

from diag import f81b_d2 as D2
from diag.f68i_d2b_nf import G_mellin, g0


def A_axis(c, sl=0.5, n_rho=40000):
    return float(D2.A([c], [0.0, 0.0], sl=sl, n_rho=n_rho, n_phi=1)[0])


def needle_table(cs, sl=0.5):
    return np.array([A_axis(c, sl) for c in cs])


def J_of(gam, logc, logA, slope_lo):
    """int_0^inf ds g0(s^2 A(gamma s)); A from the spline in log c, power law below the table
    (gamma >= 1e-5 keeps the s-range that matters inside the table)."""
    sp = CubicSpline(logc, logA)
    lc0 = logc[0]

    def A(c):
        lc = math.log(c)
        if lc < lc0:
            return math.exp(logA[0] + slope_lo * (lc - lc0))
        if lc > logc[-1]:
            raise ValueError("c above the table")
        return math.exp(float(sp(lc)))

    # s where s^2 A(gamma s) passes 80 (g0 < 1e-30 beyond), from the table; it must lie inside the table
    s_top = math.exp(logc[-1]) / gam
    if s_top ** 2 * A(gam * s_top * (1 - 1e-12)) < 80.0:
        raise ValueError("needle table ends before s^2 A reaches 80")
    lo, hi = 0.0, s_top
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid > 0 and mid * mid * A(gam * mid) >= 80.0:
            hi = mid
        else:
            lo = mid
    smax = min(1.5 * hi, s_top * (1 - 1e-12))
    f = lambda s: float(g0(s * s * A(gam * s)))
    edges = np.concatenate([[0.0], np.geomspace(smax * 1e-6, smax, 60)])
    return sum(quad(f, edges[i], edges[i + 1], limit=200, epsabs=0, epsrel=1e-11)[0] for i in range(len(edges) - 1))


def main():
    print("F8.1b-dev D2b part 1: the aligned point lens under the BD moments (development, decides nothing)\n")
    print(f"G(1/2) {G_mellin(0.5):.2e}  G(1) {G_mellin(1.0):.2e}  G(3/2) {G_mellin(1.5):.2e}  "
          f"G(2/3) {G_mellin(2 / 3):.8f}  G(2) {G_mellin(2.0):.6f}\n")
    cs = np.geomspace(1e-7, 1e-1, 31)
    a = needle_table(cs)
    loc = np.diff(np.log(a)) / np.diff(np.log(cs))
    print("c, A(c, Y=0), A c^1/2:")
    for c, v in zip(cs[::3], a[::3]):
        print(f"  {c:9.2e}  {v:12.6f}  {v * math.sqrt(c):.6f}")
    print(f"local slopes, smallest c: {np.round(loc[:5], 5)}; largest c: {np.round(loc[-3:], 4)}")
    amp = float(np.median((a * np.sqrt(cs))[cs <= 1e-4]))
    print(f"a = median of A c^1/2 over c <= 1e-4: {amp:.6f}")
    # flat check of the fine grid
    print(f"M = 0 check at c 1e-4: {float(D2.A([1e-4], [0.0, 0.0], M=0.0, n_rho=40000, n_phi=1)[0]):.6f}\n")
    print("gamma, J, prediction (2/3) a^-2/3 G(2/3) gamma^1/3, ratio:")
    for gam in (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5):
        J = J_of(gam, np.log(cs), np.log(a), -0.5)
        pred = (2 / 3) * amp ** (-2 / 3) * G_mellin(2 / 3) * gam ** (1 / 3)
        print(f"  {gam:7.0e}  {J: .8e}  {pred: .8e}  {J / pred:.6f}", flush=True)




# ------------------------------------------------------------------------------------------------ part 2: off the axis

def image_radii(s, sl, y):
    """|X| of the two image rays at slice s (source at distance y off the axis, the mass on it)."""
    D = 1 / sl + 1 / (1 - sl)
    u = y / (1 - sl)
    out = []
    for sg in (1.0, -1.0):
        w = (u + sg * math.sqrt(u * u + 8 * D)) / (2 * D)
        x = w * s / sl if s < sl else w + (y - w) * (s - sl) / (1 - sl)
        out.append(abs(x))
    return min(out), max(out)


def A_ann(cs, y, sl=0.5, n_rho=600, n_phi=16000, n_s=D2.N_S):
    """A(c, Y = (y, 0)) on a polar annulus that holds both image rays at every slice."""
    cs = np.atleast_1d(np.asarray(cs, float))
    xs, ws = np.polynomial.legendre.leggauss(n_s)
    sn, wn = 0.5 * (xs + 1), 0.5 * ws
    tot = np.zeros(cs.size)
    phis = (np.arange(n_phi) + 0.5) * 2 * math.pi / n_phi
    Y = np.array([y, 0.0])
    for s, w in zip(sn, wn):
        r1, r2 = image_radii(s, sl, y)
        mg = 6 * math.sqrt(2 * cs.max() * s * (1 - s)) + 1e-9
        r0, r3 = max(0.0, r1 - mg), r2 + mg
        dr = (r3 - r0) / n_rho
        rho = r0 + (np.arange(n_rho) + 0.5) * dr
        R, P = np.meshgrid(rho, phis, indexing="ij")
        X = np.stack([R * np.cos(P), R * np.sin(P)], axis=-1)
        Ph = D2.phi_field(s, X, Y, sl)
        dA = R * dr * (2 * math.pi / n_phi)
        for i, c in enumerate(cs):
            tot[i] += w * np.sum(np.maximum(c - Ph, 0.0) * dA)
    return 6 / math.pi * tot / cs ** 2


N_DEC = 25   # needle values per decade of c: the threshold where the second image enters needs them


def table_off(y, c_lo, c_hi):
    """A(c, y) on a log grid, one annulus per decade (the margin follows the largest c of the call)."""
    edges = np.geomspace(c_lo, c_hi, int(round(math.log10(c_hi / c_lo))) + 1)
    cs, As = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        cc = np.geomspace(a, b, N_DEC + 1)[:-1] if b < edges[-1] else np.geomspace(a, b, N_DEC + 1)
        cs.append(cc)
        As.append(A_ann(cc, y))
    return np.concatenate(cs), np.concatenate(As)


def j_job(arg):
    gam, x = arg
    y = x * gam ** (4 / 3)
    c_hi = 6.0 * gam if gam >= 1e-2 else 3.0 * gam
    c_lo = 1e-4 * gam
    fn = os.path.join("diag", "out", "f81b_d2b_cache", f"off{N_DEC}_{gam:.0e}_{x:g}.npz")
    if os.path.exists(fn):
        d = np.load(fn)
        cs, As = d["cs"], d["As"]
    else:
        cs, As = table_off(y, c_lo, c_hi)
        os.makedirs(os.path.dirname(fn), exist_ok=True)
        np.savez(fn, cs=cs, As=As)
    J = J_of(gam, np.log(cs), np.log(As), 0.0)
    return gam, x, y, J, J / gam ** (1 / 3), As[0], As[-1]


def main2():
    from multiprocessing import Pool
    print("F8.1b-dev D2b part 2: the scaling J(Y, gamma) = gamma^1/3 j(Y / gamma^4/3) near alignment "
          "(development, decides nothing)\n")
    gams = [float(g) for g in os.environ.get("D2B_GAMMAS", "1e-2,1e-3").split(",")]
    jobs = [(g, x) for x in (0.3, 1.0, 3.0, 10.0) for g in gams]
    with Pool(2) as pool:
        res = pool.map(j_job, jobs)
    print("x, gamma, Y, J, j = J / gamma^1/3, A(c_lo), A(c_hi):")
    for g, x, y, J, j, a0, a1 in res:
        print(f"  {x:5.1f}  {g:7.0e}  {y:9.3e}  {J: .6e}  {j: .6e}  {a0:9.4f}  {a1:9.4f}", flush=True)


if __name__ == "__main__":
    import sys
    main2() if "--part2" in sys.argv else main()
