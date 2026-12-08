"""
F6.8i-dev, step D6 (development, decides nothing): the exact needle at large eps.
docs/derivations/f68i_dev.md section 11.

D5 (section 10) found that the needle of f68i_d2d fails at eps >= 200 at every q: the guide rays change N'(q) by
40-230 %. Diagnosis (section 11): the ray families are too coarse. With NV_FAM = 8001 rays per family the lower envelope
of the action has errors of 2.5e-5 to 1.8e-3 at eps 200 (min Phi < 0), comparable with c = q^2/2; with 32001 rays the
envelope error is ~1e-9 and the guides agree. f68f_1b_exact.family keeps the whole RK trajectory (N_RK + 1) x 7 x N_V
in memory (3.6 GB at N_V = 32001), which limits N_V.

This module:
- family(): the same RK4 and the same 7-point Lagrange interpolation as f68f_1b_exact.family, but it keeps only the RK
  steps that the interpolation at the nodes uses (24 nodes x 7 steps); the result is bitwise identical, the memory is
  ~1/12;
- Needle: f68i_d2d.Needle with these families and a free number of rays per family (nv);
- nprime(): N'(q) = A(c) c^(1/4) at one phase, for the guide and nv checks.
f68f_1b_exact and f68i_d2d are not changed (frozen F6.8j imports them).
"""
from __future__ import annotations

import math

import numpy as np

from diag import f68f_1b as B
from diag import f68f_1b_exact as EX
from diag import f68i_d2d as D2D

DENSE_SPAN = 1.0      # half-width of the dense cluster of slopes around a ray
DENSE_N = 4000        # points per side
DENSE_MIN = 1e-12     # smallest offset


def _needed_steps(sn, n_rk):
    sg = np.linspace(0, 1, n_rk + 1)
    idx = np.clip(np.searchsorted(sg, sn) - 3, 0, n_rk - 6)
    need = set()
    for i0 in idx:
        need.update(range(int(i0), int(i0) + 7))
    return sg, idx, need


def family(eps, p, th, vmax, sn, backward=False, nv=None, n_rk=None, vgrid=None):
    """As f68f_1b_exact.family (same arithmetic), storing only the RK steps needed at the nodes sn. vgrid: an explicit,
    sorted grid of slopes instead of the uniform one (dense near the rays, see Needle)."""
    n_rk = n_rk or EX.N_RK
    if vgrid is None:
        v = np.linspace(-vmax, vmax, nv or EX.N_V)
    else:
        v = np.asarray(vgrid, float)
    nv = v.size
    y = np.zeros((7, nv))
    y[1] = v
    y[3] = 1.0
    h = (-1.0 if backward else 1.0) / n_rk

    def f(s, y):
        ph = p * s + th + y[0]
        sn_, cs = np.sin(ph), np.cos(ph)
        f1 = -eps * cs
        return np.stack([y[1], -eps * sn_, y[3], f1 * y[2], y[5], f1 * y[4] + eps * sn_ * y[2] ** 2,
                         0.5 * y[1] ** 2 + eps * cs])

    sg, idx, need = _needed_steps(sn, n_rk)
    # RK step i (0 = start) sits at grid index k = i forward, k = n_rk - i backward
    store = {}
    s = 1.0 if backward else 0.0
    k0 = n_rk if backward else 0
    if k0 in need:
        store[k0] = y.copy()
    for i in range(n_rk):
        k1 = f(s, y)
        k2 = f(s + h / 2, y + h / 2 * k1)
        k3 = f(s + h / 2, y + h / 2 * k2)
        k4 = f(s + h, y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        s += h
        k = n_rk - (i + 1) if backward else i + 1
        if k in need:
            store[k] = y.copy()
    if backward:
        for k in store:
            store[k] = store[k].copy()
            store[k][6] = -store[k][6]
            store[k][1] = -store[k][1]
            store[k][3] = -store[k][3]
    res = {}
    for name, j in (("psi", 0), ("P", 1), ("E", 2), ("dP", 3), ("F", 4), ("S", 6)):
        vals = np.empty((len(sn), nv))
        for m, (s0, i0) in enumerate(zip(sn, idx)):
            xs = sg[i0:i0 + 7]
            ys = np.stack([store[int(i0) + a][j] for a in range(7)])
            w = np.ones(7)
            for a in range(7):
                for b in range(7):
                    if a != b:
                        w[a] *= (s0 - xs[b]) / (xs[a] - xs[b])
            vals[m] = (w[:, None] * ys).sum(0)
        res[name] = vals
    res["v"] = v
    return res


def ray_slopes(eps, p, th, cmax):
    """Initial and final slopes psi'(0), psi'(1) of the stationary rays within cmax of S_min (as f68i_d2d.rays_row)."""
    B.N_V = D2D.NV_RAYS
    roots = B.branches(eps, p, np.array([th]), 1000)[0]
    vv = B.newton(roots, eps, p, np.full(roots.size, th), 4000)
    _, _, S = B.end_state(vv, eps, p, np.full(vv.size, th), 4000)
    near = vv[S - S.min() < cmax]
    end = B.integrate(near, eps, p, np.full(near.size, th), 4000)[-1, 1, :]
    return near.tolist(), end.tolist()


def dense_grid(vmax, nv, centres, span=DENSE_SPAN, nd=DENSE_N, dmin=DENSE_MIN):
    """The uniform grid on [-vmax, vmax] plus, around each centre, offsets +-geomspace(dmin, span, nd)."""
    parts = [np.linspace(-vmax, vmax, nv)]
    off = np.geomspace(dmin, span, nd)
    for c in centres:
        parts += [c + off, c - off, np.array([c])]
    v = np.unique(np.concatenate(parts))
    return v[(v >= -vmax) & (v <= vmax)]


class Needle(D2D.Needle):
    """f68i_d2d.Needle with the memory-light families and nv rays per family; dense=True adds a geometric cluster of
    slopes around each stationary ray (forward: psi'(0), backward: psi'(1))."""

    def __init__(self, eps, p, th, cmax, guide=0.0, pre=None, nv=32001, dense=False, split=False):
        self.eps, self.p, self.th, self.cmax, self.guide = eps, p, th, cmax, guide
        self.Smin, self.rays, self.nray, self.gaps = pre if pre is not None else D2D.rays_row(eps, p, [th], cmax)[0]
        xs, wsg = np.polynomial.legendre.leggauss(EX.N_S)
        self.sn = 0.5 * (xs + 1.0)
        self.ws = 0.5 * wsg
        sn = self.sn
        Wtop = (3.0 * math.sqrt(2 * cmax) + 0.1) * np.sqrt(sn * (1 - sn))
        allr = self.rays + ([r + k * guide * Wtop for r in self.rays for k in (-1.0, 1.0)] if guide > 0 else [])
        vmax = eps + 2.0 * math.sqrt(eps) + 2.0 + max((max(abs(r[m]) for r in allr) + 4.0 * Wtop[m])
                                                       / min(sn[m], 1 - sn[m]) for m in range(EX.N_S))
        self.vmax, self.nv = vmax, nv
        if dense:
            v0, v1 = ray_slopes(eps, p, th, cmax)
            self.fx = family(eps, p, th, vmax, sn, vgrid=dense_grid(vmax, nv, v0))
            self.fy = family(eps, p, th, vmax, sn, backward=True, vgrid=dense_grid(vmax, nv, v1))
        else:
            self.fx = family(eps, p, th, vmax, sn, nv=nv)
            self.fy = family(eps, p, th, vmax, sn, backward=True, nv=nv)
        self.worst = 0.0
        self.widen = 0
        self.shift = 0.0
        self.split = split

    def A(self, cs, npsi=None):
        """A(c) as f68i_d2d.Needle.A (decades, renorm, no floor), but with split=True one psi window per ray (merged
        where they overlap) instead of one window spanning all rays. With rays far apart (several W), one spanning
        window leaves too few points across each needle at small c: at eps 200, p_c - 0.043, A(c) then differs
        between guides by 1e-4 ... 1e-3 at c < 1e-6 and J by 6 % (f68i_dev section 15)."""
        if not self.split:
            return super().A(cs, npsi=npsi)
        npsi = npsi or D2D.NPSI
        cs = np.asarray(cs, float)
        cref = self.cmax
        k = np.floor(np.log10(cref / cs) + 1e-12).astype(int)
        sn, ws, fx, fy = self.sn, self.ws, self.fx, self.fy
        A = np.empty(cs.size)
        for kk in np.unique(k):
            idx = np.nonzero(k == kk)[0]
            cg = cref * 10.0 ** (-kk)
            Wg = 3.0 * math.sqrt(2 * cg) * np.sqrt(sn * (1 - sn))
            tot = np.zeros(idx.size)
            cc = cs[idx]
            for m in range(EX.N_S):
                s = sn[m]
                W = Wg[m]
                centres = sorted(r[m] for r in self.rays)
                if self.guide > 0:
                    centres = sorted(centres + [c + d * self.guide * W for c in centres for d in (-1.0, 1.0)])
                ivs = [[c - W, c + W] for c in centres]
                ext = [[W, W] for _ in ivs]
                for t in range(D2D.MAX_WIDEN + 1):
                    # merge overlapping windows
                    order = np.argsort([iv[0] for iv in ivs])
                    ivs = [ivs[i] for i in order]
                    ext = [ext[i] for i in order]
                    mi, me = [ivs[0][:]], [ext[0][:]]
                    for iv, e in zip(ivs[1:], ext[1:]):
                        if iv[0] <= mi[-1][1]:
                            if iv[1] > mi[-1][1]:
                                mi[-1][1], me[-1][1] = iv[1], e[1]
                        else:
                            mi.append(iv[:])
                            me.append(e[:])
                    ivs, ext = mi, me
                    grids, phis, again = [], [], False
                    for j, iv in enumerate(ivs):
                        x = np.linspace(iv[0], iv[1], npsi)
                        G1 = EX.envelope(fx["psi"][m], fx["S"][m], fx["P"][m], fx["E"][m], fx["dP"][m], x)
                        G2 = EX.envelope(fy["psi"][m], fy["S"][m], fy["P"][m], fy["E"][m], fy["dP"][m], x)
                        Phi = G1 + G2 - self.Smin
                        if not (np.isfinite(Phi[0]) and np.isfinite(Phi[-1])):
                            raise RuntimeError("window outside the families (coverage)")
                        if Phi[0] <= cg:
                            ext[j][0] *= 2.0
                            iv[0] -= ext[j][0]
                            again = True
                        if Phi[-1] <= cg:
                            ext[j][1] *= 2.0
                            iv[1] += ext[j][1]
                            again = True
                        grids.append(x)
                        phis.append(Phi)
                    if not again:
                        break
                    self.widen += 1
                else:
                    raise RuntimeError(f"window: Phi <= c at the edge after widening {D2D.MAX_WIDEN} times")
                allmin = min(float(np.nanmin(P)) for P in phis)
                self.worst = min(self.worst, allmin)
                # per-node zero (as f68i_d2d): the parabola through the grid minimum of the window holding it
                jm = int(np.argmin([np.nanmin(P) for P in phis]))
                P = phis[jm]
                i = int(np.nanargmin(P))
                if 0 < i < P.size - 1:
                    y0, y1, y2 = P[i - 1], P[i], P[i + 1]
                    den = y0 - 2 * y1 + y2
                    pmin = y1 - 0.125 * (y2 - y0) ** 2 / den if den > 0 else y1
                else:
                    pmin = P[i]
                self.shift = max(self.shift, abs(float(pmin)))
                for x, P in zip(grids, phis):
                    P = P - pmin
                    dx = x[1] - x[0]
                    g = np.maximum(cc[:, None] - P[None, :], 0.0) ** 1.5
                    g[~np.isfinite(g)] = 0.0
                    tot += ws[m] * math.sqrt(s * (1 - s)) * dx * (g.sum(1) - 0.5 * (g[:, 0] + g[:, -1]))
            A[idx] = 32 * math.sqrt(2) / (math.pi * 4.0 * cc ** 2) * tot
        return A


def nprime(eps, p, th, qs, guide=0.0, nv=32001, pre=None, dense=False):
    """N'(q) = A(q^2/2) (q^2/2)^(1/4) at one phase; also the envelope error (min Phi before the zero shift)."""
    qs = np.asarray(qs, float)
    cs = qs ** 2 / 2
    N = Needle(eps, p, th, float(cs.max()), guide, pre=pre, nv=nv, dense=dense)
    A = N.A(cs)
    return {"N": (A * cs ** 0.25).tolist(), "worst": N.worst, "shift": N.shift, "widen": N.widen, "nray": N.nray,
            "vmax": N.vmax}
