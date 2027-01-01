"""Summary of b3a_rho_scan.py (decides nothing): against rho, for the frozen B3a rule (geo 3):
link cones (share of links reading the parent, share outside the metric's cone in the well); kernel response in the
well / continuum at x -1.75, -0.75, +0.25 (late t 8-10) and the same on the flat order; the linear packet's late V
near the load (x - d < -3), well / flat, against the continuum's.
    python diag/osc/f57_diag/b3a_rho_scan_summary.py [GEO]   (3: B3a, default; 11: variant S)"""
import glob, os, pickle, re, sys
import numpy as np
D = os.path.join("diag", "out", "f57_diag")
GEO = int(sys.argv[1]) if len(sys.argv) > 1 else 3; GT = "" if GEO == 3 else f"_g{GEO}"
XB = np.arange(-8.0, 8.01, 0.5); xc = 0.5 * (XB[1:] + XB[:-1]); tc = np.arange(0.25, 10, 0.5); late = tc > 8
J = [int(np.argmin(abs(xc - v))) for v in (-1.75, -0.75, 0.25)]
cw = np.nanmean(pickle.load(open(os.path.join(D, "kresp_cont_well_static_x5.pkl"), "rb"))[late], 0)
cf = np.nanmean(pickle.load(open(os.path.join(D, "kresp_cont_flat_static_x5.pkl"), "rb"))[late], 0)
K = pickle.load(open(os.path.join(D, "static_cont_A0.3.pkl"), "rb")); t12 = np.arange(0.25, 12, 0.5); l12 = t12 > 8
kref = K["well"][l12, 0:6].sum() / K["flat"][l12, 0:6].sum()
rhos = sorted({float(m.group(1)) for f in glob.glob(os.path.join(D, f"linkcones_rho*_g{GEO}.pkl"))
               for m in [re.search(rf"rho([\d.]+)_g{GEO}", f)]})
print(f"geo {GEO} " + ("(B3a, control)" if GEO == 3 else "(variant S)" if GEO == 11 else ""))
print("rho | links: dt_mean  parent-read  well:>1  >1.05 | kernel well/cont at x -1.75 -0.75 +0.25 (sd) | flat/cont same"
      f" | packet near load well/flat (continuum {kref:.2f})")
for r in rhos:
    L = pickle.load(open(os.path.join(D, f"linkcones_rho{r:g}_g{GEO}.pkl"), "rb"))
    tg = "" if r == 8 else f"_rho{r:g}"
    def kr(g, c):
        fs = sorted(glob.glob(os.path.join(D, f"kresp_order_{g}_static_x5{GT}{tg}_s*.pkl")))
        if not fs: return None
        A = np.array([np.nanmean(pickle.load(open(f, "rb"))[late], 0)[J] / c[J] for f in fs])
        return A.mean(0), (A.std(0, ddof=1) / np.sqrt(len(fs)) if len(fs) > 1 else 0 * A[0]), len(fs)
    w, f = kr("well", cw), kr("flat", cf)
    ts = "" if r == 6 else f"_rho{r:g}"
    P = [pickle.load(open(fn, "rb")) for fn in sorted(glob.glob(os.path.join(D, f"static_A0.3{GT}{ts}_s*.pkl")))]
    pk = (np.mean([p["well"][l12, 0:6].sum() / p["flat"][l12, 0:6].sum() for p in P]), len(P)) if P else None
    ks = " ".join(f"{m:5.2f}({e:.2f})" for m, e in zip(*w[:2])) + f" n{w[2]}" if w else "-"
    fs_ = " ".join(f"{m:5.2f}" for m in f[0]) if f else "-"
    print(f"{r:4g} | {L['dt_mean']:5.2f}  {L['empty']:5.2f}  {L['well_gt1']:5.2f}  {L['well_gt105']:5.2f} | {ks} | {fs_} | "
          + (f"{pk[0]:5.2f} n{pk[1]}" if pk else "-"))
