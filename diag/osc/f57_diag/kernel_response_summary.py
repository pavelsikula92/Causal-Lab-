"""Summary of kernel_response.py (decides nothing): order / continuum per geometry, kind and source position.
Static: late psi (t 8-10) along the axis. Osc: rms of psi over t 6-10 along the axis.
    python diag/osc/f57_diag/kernel_response_summary.py"""
import glob, pickle, numpy as np
D = "diag/out/f57_diag"; XB = np.arange(-8.0, 8.01, 0.5); xc = 0.5 * (XB[1:] + XB[:-1]); SL = np.arange(0, 10.01, 0.5)
tc = 0.5 * (SL[1:] + SL[:-1])
for kind in ("static", "osc"):
    for xs in (0, 5):
        print(f"\n{kind}, source at x = {xs}:  x  | " + " | ".join(f"{g}: order (sd) cont ratio" for g in ("well", "flat")))
        rows = {}
        for g in ("well", "flat"):
            O = [pickle.load(open(f, "rb")) for f in sorted(glob.glob(f"{D}/kresp_order_{g}_{kind}_x{xs}_s*.pkl"))]
            C = pickle.load(open(f"{D}/kresp_cont_{g}_{kind}_x{xs}.pkl", "rb"))
            if kind == "static":
                m = tc > 8
                o = np.array([np.nanmean(a[m], 0) for a in O]); c = np.nanmean(C[m], 0)
            else:
                m = tc > 6
                o = np.array([np.sqrt(np.nanmean(a[m] ** 2, 0)) for a in O]); c = np.sqrt(np.nanmean(C[m] ** 2, 0))
            rows[g] = (o.mean(0), o.std(0, ddof=1) if len(O) > 1 else 0 * c, c, len(O))
        for j in range(0, xc.size, 2):
            print(f"   {xc[j]:+5.2f} | " + " | ".join(f"{rows[g][0][j]:+.3f} ({rows[g][1][j]:.3f}) {rows[g][2][j]:+.3f} {rows[g][0][j] / rows[g][2][j]:5.2f}" for g in ("well", "flat")))
