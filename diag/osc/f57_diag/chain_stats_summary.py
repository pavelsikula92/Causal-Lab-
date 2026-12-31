"""Summary of chain_stats.py outputs (decides nothing).  python diag/osc/f57_diag/chain_stats_summary.py RHO"""
import sys, glob, pickle, numpy as np
rho = float(sys.argv[1])
D = [pickle.load(open(f, "rb")) for f in sorted(glob.glob(f"diag/out/f57_diag/chainstats_rho{rho:g}_s*.pkl"))]
tb = D[0]["tb"]; keys = list(D[0]["res"].keys())
def merged(k):
    n = [np.concatenate([d["res"][k]["n"][i] for d in D]) for i in range(tb.size - 1)]
    cnt = sum(d["res"][k]["cnt"] for d in D); w = sum(d["res"][k]["wsum"] for d in D); vol = sum(d["res"][k]["vol"] for d in D)
    return n, cnt, w, vol
print(f"rho {rho:g}, {len(D)} sprinklings; per tau bin: mean n (sd) | ancestors / (rho * proper volume) | kernel density (1/rho) sum w / volume")
for reg in ("r<1.5", "2.5-4", ">7"):
    W, F = merged(("well", reg)), merged(("flat", reg))
    print(f"\nregion {reg}:   tau   | well: <n> (sd)  dens  kern |  flat: <n> (sd)  dens  kern | well/flat: <n>  dens  kern")
    for i in range(0, tb.size - 1):
        if len(W[0][i]) < 5 or len(F[0][i]) < 5: continue
        a = (W[0][i].mean(), W[0][i].std(), W[1][i] / (rho * W[3][i]), W[2][i] / W[3][i])
        b = (F[0][i].mean(), F[0][i].std(), F[1][i] / (rho * F[3][i]), F[2][i] / F[3][i])
        print(f"  {tb[i]:4.2f}-{tb[i+1]:4.2f} | {a[0]:5.2f} ({a[1]:4.2f}) {a[2]:5.3f} {a[3]:6.3f} | {b[0]:5.2f} ({b[1]:4.2f}) {b[2]:5.3f} {b[3]:6.3f}"
              f" | {a[0]/b[0]:5.3f} {a[2]/b[2]:5.3f} {a[3]/b[3]:5.3f}")
