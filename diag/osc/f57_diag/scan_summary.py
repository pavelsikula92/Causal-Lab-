"""F5.7 diagnosis (decides nothing): scan_run outputs against the continuum field (cont_*.pkl, f57_continuum_ref with
the order's metric): one-period V r<5 drift; and the late axial V profile, paired difference against a rigid shift.
    python diag/osc/f57_diag/scan_summary.py"""
import glob, pickle, re, sys
import numpy as np
sys.path.insert(0, ".")
from diag.osc import f57_continuum_ref as CR
OUT = "diag/out/f57_diag"
cases = sorted({re.sub(r"_s\d+\.pkl$", "", f) for f in glob.glob(f"{OUT}/scan_*_s*.pkl")})
xc = -6 + 0.25 + 0.5 * np.arange(24)
for c in cases:
    O = [pickle.load(open(f, "rb")) for f in sorted(glob.glob(c + "_s*.pkl"))]
    a = O[0]["args"]; k = a["kappa"]; n = len(O)
    Dw = np.array([CR.drift(o[k]["sums"], o[0.0]["sums"], 7)[:, 0] for o in O])
    t = O[0]["t"]; tw = t[:Dw.shape[1]] + 1.5
    cf = f"{OUT}/cont_Q{a['Q']:g}_d{a['d']:g}_A{a.get('A', 3.0):g}.pkl"
    try:
        _, S1, S0 = pickle.load(open(cf, "rb")); Cw = CR.drift(S1, S0, 7)[:, 0]
    except FileNotFoundError:
        Cw = np.full(Dw.shape[1], np.nan)
    print(f"\n{c.split('/')[-1]} (n {n}): window-3.5 V r<5 drift, order | continuum")
    for i in range(0, Dw.shape[1], 3):
        print(f"   t {tw[i]:5.2f}: {Dw[:, i].mean():+.3f} +- {Dw[:, i].std(ddof=1) / np.sqrt(n) if n > 1 else 0:.3f}  |  {Cw[i]:+.4f}")
    if "hist" in O[0][k]:
        late = (t > 8)
        H1 = np.mean([o[k]["hist"][late].sum(0) for o in O], 0); H0 = np.mean([o[0.0]["hist"][late].sum(0) for o in O], 0)
        dH = H1 - H0
        # rigid shift D: H1(x) ~ H0(x - D) ~ H0 - D H0'; least squares for D and a normalisation change
        g = np.gradient(H0, 0.5)
        M = np.vstack([-g, H0]).T; (D, s), *_ = np.linalg.lstsq(M, dH, rcond=None)
        res = dH - M @ np.array([D, s])
        print(f"   late axial profile t > 8: rigid-shift fit D = {D:+.3f}, amplitude change {s:+.3f}; "
              f"residual / signal {np.linalg.norm(res) / np.linalg.norm(dH):.2f}")
        print("   x-d :", " ".join(f"{v:+5.1f}" for v in xc[::2]))
        print("   H0  :", " ".join(f"{v / H0.max():5.2f}" for v in H0[::2]))
        print("   dH  :", " ".join(f"{v / H0.max():+5.2f}" for v in dH[::2]))
