"""Summary of the F5.7 passive development batch (decides nothing): mean paired drift (kappa minus kappa = 0 on the
same sprinkling) of the oscillon centroid against the continuum test-body fall, a one-parameter fit
drift = r * fall_cont over the late window, and its bootstrap error over sprinklings.

    python -m diag.osc.f57_passive_summary "diag/out/f57p/rho10_T12_*_own0_s*.pkl"
"""
import glob, math, os, pickle, sys
import numpy as np

pat = sys.argv[1] if len(sys.argv) > 1 else os.path.join("diag", "out", "f57p", "rho10_T12_*_d5_s*.pkl")
if os.path.isdir(pat):
    pat = os.path.join(pat, "*.pkl")
O = [pickle.load(open(f, "rb")) for f in sorted(glob.glob(pat))]
a = O[0]["args"]; k = a["kappa"]
D = np.array([o[k]["cen"] - o[0.0]["cen"] for o in O]); t = O[0]["t"]; fc = O[0]["fall_cont"]
n = D.shape[0]
print(f"{n} sprinklings, rho {a['rho']:g} T {a['T']:g} kappa {k:g} Q {a['Q']:g} d {a['d']:g}")
print(f"overflow max {max(o[k]['over'] for o in O)}, min L {min(o[k]['minL'] for o in O):+.3f}")
print("   t    drift(order)  +- SE    continuum   cen(kappa 0) sd")
for i in range(t.size):
    print(f"  {t[i]:5.2f}  {D[:, i].mean():+.4f}  {D[:, i].std(ddof=1) / math.sqrt(n):.4f}   {fc[i]:+.4f}"
          f"     {np.std([o[0.0]['cen'][i] for o in O], ddof=1):.3f}")
rng = np.random.default_rng(5)
for lo in (6.0, 8.0, 9.0):
    m = t > lo
    def fit(Dm): return (Dm[:, m].mean(0) * fc[m]).sum() / (fc[m] ** 2).sum()
    r = fit(D); bs = [fit(D[rng.integers(0, n, n)]) for _ in range(4000)]
    print(f"fit t > {lo:g}: r = drift/continuum = {r:.3f} +- {np.std(bs):.3f}")
# robust: median of per-sprinkling ratios, t > 8
m = t > 8
per = (D[:, m] * fc[m]).sum(1) / (fc[m] ** 2).sum()
print(f"per-sprinkling ratio t > 8: median {np.median(per):.3f}, mean {per.mean():.3f}, sd {per.std(ddof=1):.3f}")

# breathing-robust readouts (ratio of sums over running windows of 7 slabs = 3.5, one breathing period of V),
# against the continuum field in the same potential with the same readouts (f57_continuum_ref)
if "sums" in O[0][k]:
    from diag.osc import f57_continuum_ref as CR
    W = 7
    S1 = np.array([o[k]["sums"] for o in O]); S0 = np.array([o[0.0]["sums"] for o in O])
    Dw = np.array([CR.drift(S1[i], S0[i], W) for i in range(n)])          # (n, windows, 4)
    tc_, C1 = CR.run(a["T"], k, a["Q"], a["d"]); _, C0 = CR.run(a["T"], 0.0, a["Q"], a["d"])
    Cw = CR.drift(C1, C0, W)                                               # (windows, 6)
    tw = t[:Dw.shape[1]] + (W - 1) * 0.25
    fw = np.array([fc[i:i + W].mean() for i in range(Dw.shape[1])])
    print("\nwindow 3.5 (ratio of sums); order mean +- SE | continuum field, same readout | test body (window mean)")
    for j, nm in enumerate(CR.NAMES[:4]):
        print(f"  {nm}")
        for i in range(0, Dw.shape[1], 2):
            print(f"    {tw[i]:5.2f}  {Dw[:, i, j].mean():+.4f} +- {Dw[:, i, j].std(ddof=1) / math.sqrt(n):.4f}"
                  f"   |  {Cw[i, j]:+.4f}   |  {fw[i]:+.4f}")
    late = tw > 7.5
    for j, nm in enumerate(CR.NAMES[:4]):
        def fr(Dm): return (Dm[:, late, j].mean(0) * Cw[late, j]).sum() / (Cw[late, j] ** 2).sum()
        r = fr(Dw); bs = [fr(Dw[rng.integers(0, n, n)]) for _ in range(4000)]
        print(f"  {nm}: order / continuum field over windows centred t > 7.5: {r:.3f} +- {np.std(bs):.3f}")
    print(f"  E r<5 continuum / test body over the same windows: "
          f"{(Cw[late, 4] * fw[late]).sum() / (fw[late] ** 2).sum():.3f}")
