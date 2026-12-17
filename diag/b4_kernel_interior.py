"""B4 development (17 Dec, decides nothing): the expected static linear response of the C0 instrument (Poisson-mean MV8
weight over the past shell + counterterm ctd q) inside and around the ball load, against the continuum 1/(4 pi d)
convolution. Explains the clock deficit of F5.2e development: the order's potential at r < 0.5 is deeper by
-0.061 kQ at rho 30 (measured on the grown orders: -0.065 kQ), a linear resolution effect that falls as rho^-0.65."""
import sys, math, numpy as np
sys.path.insert(0, '.')
from scipy.integrate import quad
from scipy.stats import poisson
from diag import b4_growth as G, b4_dev as D
P = dict(D.D1); rho = P["rho"]
W, ctd, c, tc2 = G.kernel(rho, P["mv"]); tc = math.sqrt(tc2)
print("ctd", ctd, "c", c, "tc", tc)
kk = np.arange(P["kmax"] + 1)
wbar = lambda s: float(np.sum(W[:kk.size] * poisson.pmf(kk, rho * math.pi * s ** 4 / 24.0)))
ds = np.linspace(0.0, 8.0, 1601)
gs = np.array([c * rho * quad(lambda s: wbar(s) * s / math.sqrt(s * s + d * d), 0, tc, limit=200)[0] for d in ds])
a = 1.0; A = 105 / (32 * math.pi)
q = lambda r: np.where(r < a, A * (1 - r * r) ** 2, 0.0)
xp = np.linspace(0, a, 401); mu = np.linspace(-1, 1, 801)
def Ldisc(r):
    v = 0.0
    f = []
    for x in xp:
        d = np.sqrt(r * r + x * x - 2 * r * x * mu)
        f.append(q(x) * x * x * np.trapezoid(np.interp(d, ds, gs), mu))
    return -(2 * math.pi * np.trapezoid(f, xp)) + ctd * float(q(r))
def Lcont(r):
    if r == 0:
        return -quad(lambda x: q(x) * x, 0, a)[0]
    return -(quad(lambda x: q(x) * x * x, 0, min(r, a))[0] / r + (quad(lambda x: q(x) * x, r, a)[0] if r < a else 0))
for r in (0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0):
    ld, lc = Ldisc(r), Lcont(r)
    print(f"r {r:4.2f}: L_disc/kQ {ld:+.4f}  L_cont/kQ {lc:+.4f}  diff {ld-lc:+.4f}  ratio {ld/lc:.3f}  (ctd term {ctd*float(q(r)):+.4f})")
# volume-average over r<0.5 and 3..3.5
for (r0, r1) in ((0, 0.5), (3, 3.5)):
    rs = np.linspace(r0, r1, 11); w = rs ** 2
    print(r0, r1, "mean diff", np.sum(w * np.array([Ldisc(x) - Lcont(x) for x in rs])) / np.sum(w))
