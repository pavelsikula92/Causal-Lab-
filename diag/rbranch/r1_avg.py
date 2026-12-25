"""R1a continued: average the diamond estimate over K choices of w per target; density scaling."""
import sys, math
import numpy as np
sys.path.insert(0, 'diag/rbranch')
import r1_reconstruct as R

rng = np.random.default_rng(7)
for rho in (30.0, 60.0):
    t, X = R.sprinkle(rho, 4.0, 6.0, rng)
    F = R.phi(t, X)
    tg = np.flatnonzero((t > 4.0) & (t < 5.5) & (np.max(np.abs(X), axis=1) < 1.0))
    tg = rng.choice(tg, 60, replace=False)
    for K in (1, 10, 40):
        errs, nev = [], []
        for iv in tg:
            est = [R.reconstruct(t, X, F, iv, (2.5 * 0.95, 2.5 * 1.05), 0.8, 1.25, rng) for _ in range(K)]
            est = [e for e in est if e is not None]
            if not est:
                continue
            errs.append(np.mean([e[0] for e in est]) - F[iv]); nev.append(sum(e[2] for e in est))
        errs = np.array(errs)
        print(f"rho {rho:g} K {K}: error mean {errs.mean():+.4f} +- {errs.std()/math.sqrt(errs.size):.4f}, sd {errs.std():.4f}; events used {np.mean(nev):.0f}", flush=True)
