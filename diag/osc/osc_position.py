"""B4-O development for F5.7 (decides nothing): how precisely does the order fix the oscillon's position? The
centroid of V = 1 - cos(phi) over r < 5 per slab, on the order and (same events) for the exact field; the scatter
over sprinklings of the order's centroid minus the exact one."""
import sys, math
import numpy as np
from core.order.sprinkle import derive_seed
from diag.osc import osc_2p1_order as O

rho, T, n = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
D = []
for s in range(n):
    out = O.run(rho, T, derive_seed(48100, "B4Opos", rho, s))
    c = np.array(out["cen"]); D.append(c[:, 1:3] - c[:, 3:5])
    print(f"seed {s}: {out['sec']:.0f} s; late dx {np.mean(c[-6:, 1] - c[-6:, 3]):+.4f} dy {np.mean(c[-6:, 2] - c[-6:, 4]):+.4f}", flush=True)
D = np.array(D); tt = c[:, 0]
sd = D.std(axis=0, ddof=1).mean(axis=1)
print("t:", np.round(tt, 2)); print("sd of the order's centroid (per axis, over sprinklings):", np.round(sd, 4))
late = D[:, -6:, :].mean(axis=1)
print(f"late-window mean (t > {tt[-6]-0.25:g}): sd per axis {late.std(ddof=1):.4f}")
