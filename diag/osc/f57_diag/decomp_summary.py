import sys, glob, pickle, numpy as np
sys.path.insert(0, ".")
from diag.osc import f57_continuum_ref as CR
for g in (3, 1, 2, 0):
    fs = sorted(glob.glob(f"diag/out/f57_diag/g{g}_s*.pkl"))
    if not fs: continue
    O = [pickle.load(open(f, "rb")) for f in fs]
    Dw = np.array([CR.drift(o[0.01]["sums"], o[0.0]["sums"], 7) for o in O])
    t = O[0]["t"]; tw = t[:Dw.shape[1]] + 1.5
    n = len(O); m = Dw[:, :, 0]
    print(f"geo {g} (n {n}): V r<5 window-3.5 drift at t", " ".join(f"{tw[i]:.2f}:{m[:, i].mean():+.3f}" for i in range(0, Dw.shape[1], 3)),
          f"| sd at last {m[:, -1].std(ddof=1) if n > 1 else 0:.3f}")
