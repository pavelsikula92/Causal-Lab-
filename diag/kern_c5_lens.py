"""
Development (decides nothing): the point-lens age term with the five-layer kernel C5 (G(2) = 0).
docs/derivations/age_T_review.md section 8.

The kernel table of F6.8a is changed in place for this process (the same dict object is used by g0 and G_mellin of
diag/f68i_d2b_nf), so the point-lens tools of F8.1b (f81b_d2c ring model, f81b_d3b closed-form order M^2) run with C5.
Computed:
1. G(2/3), G(2), G(5/2) for BD and C5;
2. the ring model j(x) (near alignment) with C5, its tail and int x j dx (logarithm or not);
3. off the caustic, order M^2: J against -(5/4) G(5/2) a_4 gamma^4 (C5) by direct BD integral of the series;
4. the ratio of the C5 and BD off-caustic age terms in physical units.
Usage: python -m diag.kern_c5_lens
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import quad

import phases.F6_order_dynamics.F6_08a_bd_action_conformal as F68A
from diag import f68i_d2b_nf as NF
from diag import f81b_d2c as RING
from diag import f81b_d3b as W

BD = (-1.0, 9.0, -16.0, 8.0)
C5 = (-2.0, 28.0, -82.0, 88.0, -32.0)


def use(C):
    F68A.BD_COEFFS[4] = C           # in place: NF.BD_COEFFS is the same dict


def j_ring(x, hfun):
    f = lambda t: float(NF.g0(t ** 1.5 * hfun(x / t))) if t > 0 else float(NF.g0(0.0))
    tmax = max((90 / hfun(x / 50.0)) ** (2 / 3) * 2 if x > 0 else 50.0, 50.0)
    edges = np.concatenate([[0.0], np.geomspace(1e-6, tmax, 120)])
    return sum(quad(f, edges[i], edges[i + 1], epsabs=0, epsrel=1e-12, limit=200)[0] for i in range(len(edges) - 1))


def main():
    print("Point-lens age term with the five-layer kernel C5 (development, decides nothing)\n")
    for name, C in (("BD", BD), ("C5", C5)):
        use(C)
        print(f"  {name}: G(2/3) {NF.G_mellin(2/3):+.6e}  G(2) {NF.G_mellin(2.0):+.3e}  G(5/2) {NF.G_mellin(2.5):+.6e}  "
              f"g0(0) {float(NF.g0(0.0)):+.1f}")
    XE, g, Is, H, rho = RING.ring(0.5)
    hfun = lambda z: 8 * math.sqrt(2) / math.pi * Is * RING.psi(g * z)
    print("\nnear alignment, ring model (s_l 1/2): j(x), x^2 j, x^3 j")
    res = {}
    for name, C in (("BD", BD), ("C5", C5)):
        use(C)
        for x in (0.0, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0):
            v = j_ring(x, hfun)
            res[(name, x)] = v
            print(f"  {name} x {x:6.1f}  j {v:+.6e}  x^2 j {x * x * v:+.4e}  x^3 j {x ** 3 * v:+.4e}", flush=True)
    print("\noff the caustic, order M^2 (Y 4, s_l 1/2): series a_0..a_5, BD integral against the first surviving term")
    aks = [W.a_k(k, 4.0) for k in range(6)]
    for name, C, kk in (("BD", BD, 3), ("C5", C5, 4)):
        use(C)
        A = lambda c: sum(a * c ** k for k, a in enumerate(aks))
        pred = lambda gm: -((kk + 1) / 4) * NF.G_mellin((kk + 1) / 2) * aks[kk] * gm ** kk
        for gm in ((3e-3, 1e-3) if kk == 3 else (3e-2, 1e-2, 3e-3)):
            f = lambda s: float(F68A.kernel_derivs(s * s)[1]) * A(gm * s) if s > 0 else 0.0
            e = np.linspace(0, 12, 25)
            J2 = sum(quad(f, a, b, epsabs=0, epsrel=1e-13, limit=200)[0] for a, b in zip(e[:-1], e[1:]))
            print(f"  {name} gamma {gm:7.0e}  J2 {J2:+.8e}  first survivor (k={kk}) {pred(gm):+.8e}  ratio {J2 / pred(gm):.5f}",
                  flush=True)
    # physical ratio C5/BD off the caustic: [-(5/4) G5(5/2) a4 gamma^4] / [-a3 gamma^3] with a_k = F_k w0^-(2k+4)
    use(C5)
    G52 = NF.G_mellin(2.5)
    F3 = W.a_k(3, 1.0) * 0.5 ** 10
    F4 = W.a_k(4, 1.0) * 0.5 ** 12
    l2 = math.sqrt(math.pi / 24)
    coef = (5 / 4) * G52 * F4 / F3 / (2 * l2)
    print(f"\nC5/BD off the caustic = (5/4) G_C5(5/2) (F4/F3) l_k^2/(2 l2 b^2) = {coef:+.4f} (l_k/b)^2  "
          f"(F3 {F3:.4e}, F4 {F4:.4e} at s_l 1/2)")
    use(BD)


if __name__ == "__main__":
    main()
