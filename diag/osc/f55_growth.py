"""F5.5 development: a copy of diag/b3_growth.grow (which stays unchanged: F5.2d keys its cache on it) with the
constant c of the identity X = (c - phi) box phi - box f, f = c phi - phi^2/2, as a parameter. B3 uses c = pi, so that
f vanishes on both vacua of the kink (0 and 2 pi); for an oscillon about the vacuum 0, c = 0 keeps every term of the load
quadratic in phi (with c = pi the linear pieces pi phi of the load and of the local term must cancel).
Lextra (per candidate) carries the initial-surface term when gravity is on from t = 0: G * box f = -f + f_free, f_free
the free massless wave of the initial data (f(0), f_t(0)), so L gets + kappa f_free / 2 (computed, like phi0, from the
initial data alone). qext (per candidate): an inserted static load added to q (for the passive test).
own (1 or 0): the field's own load and its local term on or off (0: the field is a pure test field, for the passive
test; the caller then drops its Lextra too).
geo (development switch, 3 = the model): bit 1 thins the candidates by L (realised density rho e^-L), bit 2 uses the
cone and proper time of Pi = e^L; a cleared bit uses the flat value instead. Bit 4 (diagnosis only, valid when L =
L_extra, i.e. kappa ~ 0 in a prescribed static well): the cone's Pi^2 = exp(L_extra(u) + L_extra(v)) from the two ends,
instead of the binned midpoint with the parent fallback. Bit 8 (development, the cone-construction test): variant S,
see _links; geo 3 (B3a) is its control.
"""
import math
import numpy as np
from diag import b3_growth as B3

_nb = B3._nb
if _nb is not None:
    @_nb.njit(cache=True)
    def _links(v, nr, rl, t, x, y, Pi, Lv, Lsum, Lcnt, X, Y, bt, bx, by, mid, geo, tc2, Lextra, mode, Lbar, cand, maxi):
        """The links (maximal elements of the shell tau <= tau_cut) of candidate v among the realised events.
        mode 0: the B3a cone (binned midpoint, parent fallback; geo bits 2, 4 as documented); mode 1: variant S,
        Pi^2 = exp(L(u) + Lbar) for (u, v) and exp(L(k) + L(m)) between two realised events."""
        m = 0
        for a in range(nr - 1, -1, -1):
            u = rl[a]
            dt = t[v] - t[u]
            if dt <= 0.0:
                continue
            d2 = (x[v] - x[u]) ** 2 + (y[v] - y[u]) ** 2
            if d2 >= dt * dt:
                continue
            if mode == 1:
                c2 = math.exp(Lv[u] + Lbar)
            else:
                c2 = B3._c2(t[u], x[u], y[u], t[v], x[v], y[v], Pi[u], Lsum, Lcnt, X, Y, bt, bx, by) if mid else Pi[u] * Pi[u]
                if geo // 2 % 2 == 0:
                    c2 = 1.0
                elif geo // 4 % 2 == 1:
                    c2 = math.exp(Lextra[u] + Lextra[v])
            if d2 < c2 * c2 * dt * dt:
                if c2 * dt * dt - d2 / c2 <= tc2:
                    cand[m] = u
                    m += 1
        nm = 0
        for i in range(m):
            k = cand[i]
            dead = False
            for j in range(nm):
                mm = maxi[j]
                dt = t[mm] - t[k]
                if dt > 0.0:
                    d2 = (x[mm] - x[k]) ** 2 + (y[mm] - y[k]) ** 2
                    if mode == 1:
                        c2 = math.exp(Lv[k] + Lv[mm])
                    else:
                        c2 = B3._c2(t[k], x[k], y[k], t[mm], x[mm], y[mm], Pi[k], Lsum, Lcnt, X, Y, bt, bx, by) if mid \
                            else Pi[k] * Pi[k]
                        if geo // 2 % 2 == 0:
                            c2 = 1.0
                        elif geo // 4 % 2 == 1:
                            c2 = math.exp(Lextra[k] + Lextra[mm])
                    if d2 < c2 * c2 * dt * dt:
                        dead = True
                        break
            if not dead:
                maxi[nm] = k
                nm += 1
        return nm


if _nb is not None:
    @_nb.njit(cache=True)
    def grow(t, x, y, mark, phi0, rho, mu, kappa, wL, tc2, Lmin, t1, t2, X, Y, bt, bx, by, mid, cvac, Lextra, qext, own, geo):
        N = t.size
        nt = int(t[N - 1] / bt) + 2
        Lsum = np.zeros((nt, int(2 * X / bx) + 1, int(2 * Y / by) + 1))
        Lcnt = np.zeros((nt, int(2 * X / bx) + 1, int(2 * Y / by) + 1), np.int64)
        real = np.zeros(N, np.bool_)
        Pi = np.ones(N)
        phi = np.zeros(N)
        Lv = np.zeros(N)
        q = np.zeros(N)
        rl = np.empty(N, np.int64)
        nr = 0
        ls = np.zeros(N, np.int64)
        le = np.zeros(N, np.int64)
        cap = 64 * N
        links = np.empty(cap, np.int64)
        tot = 0
        best = np.zeros(N, np.int64)
        stamp = np.full(N, -1, np.int64)
        cand = np.empty(N, np.int64)
        maxi = np.empty(N, np.int64)
        over = 0
        for v in range(N):
            nm = _links(v, nr, rl, t, x, y, Pi, Lv, Lsum, Lcnt, X, Y, bt, bx, by, mid, geo, tc2, Lextra, 0, 0.0, cand, maxi)
            if geo // 8 % 2 == 1:
                # variant S (development, cone-construction test; B3a = geo 3 stays the control): the far end of each
                # pair is represented by the mean L of v's provisional parents (its maximal past, already realised);
                # the cone of (u, v) is then symmetric, Pi^2 = exp(L(u) + Lbar); no coordinate bins. Two passes.
                for it in range(2):
                    if nm == 0:
                        break
                    Lbar = 0.0
                    for j in range(nm):
                        Lbar += Lv[maxi[j]]
                    Lbar /= nm
                    nm = _links(v, nr, rl, t, x, y, Pi, Lv, Lsum, Lcnt, X, Y, bt, bx, by, mid, geo, tc2, Lextra, 1, Lbar,
                                cand, maxi)
            S1 = 0.0
            S2 = 0.0
            for j in range(nm):
                best[maxi[j]] = 1
                stamp[maxi[j]] = v
            for a in range(nr - 1, -1, -1):
                u = rl[a]
                if stamp[u] != v:
                    continue
                b = best[u]
                S1 += wL[b] * mu * math.sin(phi[u])
                S2 += wL[b] * q[u]
                for e in range(ls[u], le[u]):
                    p = links[e]
                    if stamp[p] != v or best[p] < b + 1:
                        best[p] = b + 1
                        stamp[p] = v
            ph = phi0[v] - S1 / rho
            s, s1, s2 = B3._ramp(t[v], t1, t2)
            fv = cvac * ph - 0.5 * ph * ph
            L = -kappa * S2 / rho - 0.5 * kappa * own * s * fv + Lextra[v]
            Lv[v] = L
            phi[v] = ph
            if L < Lmin:
                over += 1
            if mark[v] < math.exp(Lmin - (L if geo % 2 == 1 else 0.0)):
                real[v] = True
                Pi[v] = math.exp(L)
                V = mu * (1.0 - math.cos(ph))
                q[v] = own * (s * (3.0 * V + 0.5 * (cvac - ph) * mu * math.sin(ph)) - 0.5 * s2 * fv) + s * qext[v]
                if tot + nm > cap:
                    new = np.empty(2 * cap, np.int64)
                    new[:tot] = links[:tot]
                    links = new
                    cap *= 2
                ls[v] = tot
                for j in range(nm):
                    links[tot] = maxi[j]
                    tot += 1
                le[v] = tot
                rl[nr] = v
                nr += 1
                it = int(t[v] / bt)
                ix = int((x[v] + X) / bx)
                iy = int((y[v] + Y) / by)
                Lsum[it, ix, iy] += L
                Lcnt[it, ix, iy] += 1
        return real, phi, Lv, Pi, q, ls, le, links[:tot], over

