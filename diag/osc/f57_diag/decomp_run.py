import sys, pickle, numpy as np
sys.path.insert(0, ".")
from diag.osc import f57_passive_dev as P
geo, seed = int(sys.argv[1]), int(sys.argv[2])
o = P.run(6.0, 12.0, 0.01, 40.0, 5.0, P.derive_seed(49100, "F57decomp", 6, seed), own=0.0, geo=geo)
o["args"] = dict(rho=6.0, T=12.0, kappa=0.01, Q=40.0, d=5.0, own=0.0, geo=geo, seed=seed)
pickle.dump(o, open(f"diag/out/f57_diag/g{geo}_s{seed}.pkl", "wb"))
print("done", geo, seed, o[0.01]["over"], flush=True)
