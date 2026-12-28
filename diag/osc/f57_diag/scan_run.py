"""F5.7 diagnosis (decides nothing): rho 6, T 12, own 0, geo 3; the inserted load Q at distance d; kappa 0.01 vs 0.
    python diag/osc/f57_diag/scan_run.py Q D SEED [A]   (A: oscillon amplitude, default 3; 0.3 is the linear regime)"""
import os, sys, pickle
sys.path.insert(0, ".")
from diag.osc import f57_passive_dev as P
Q, d, seed = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
A = float(sys.argv[4]) if len(sys.argv) > 4 else 3.0
o = P.run(6.0, 12.0, 0.01, Q, d, P.derive_seed(49100, "F57decomp", 6, seed), own=0.0, geo=3, A=A)
o["args"] = dict(rho=6.0, T=12.0, kappa=0.01, Q=Q, d=d, own=0.0, geo=3, seed=seed, A=A)
os.makedirs("diag/out/f57_diag", exist_ok=True)
pickle.dump(o, open(f"diag/out/f57_diag/scan_Q{Q:g}_d{d:g}" + ("" if A == 3.0 else f"_A{A:g}") + f"_s{seed}.pkl", "wb"))
print("done", Q, d, seed, o[0.01]["over"], flush=True)
