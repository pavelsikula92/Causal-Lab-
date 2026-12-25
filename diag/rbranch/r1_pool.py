"""R1a: pool the shell events of K diamonds per target (one fit), thin shells, linear or quadratic in s."""
import sys, math
import numpy as np
sys.path.insert(0, 'diag/rbranch')
import r1_reconstruct as R
rng = np.random.default_rng(11)
rho = float(sys.argv[1]); K = int(sys.argv[2]); vmax = float(sys.argv[3])
t, X = R.sprinkle(rho, 4.0, 6.0, rng); F = R.phi(t, X)
tg = np.flatnonzero((t > 4.0) & (t < 5.5) & (np.max(np.abs(X), axis=1) < 1.0)); tg = rng.choice(tg, 50, replace=False)
for tau_m in (0.35,):
    for dsf in (0.3, 0.5):
        for quad in (False, True):
            errs = []; nev = []
            for iv in tg:
                xs, Fs = [], []
                for _ in range(K):
                    r = R.reconstruct(t, X, F, iv, (2.5 * 0.95, 2.5 * 1.05), tau_m, dsf * 2.5, rng, ret_raw=True, vmax=vmax)
                    if r is None: continue
                    xs.append(r[0]); Fs.append(r[1])
                if not xs: continue
                x = np.concatenate(xs); Fu = np.concatenate(Fs)
                A = np.vstack([x, np.ones_like(x)] + ([x * x] if quad else [])).T
                errs.append(np.linalg.lstsq(A, Fu, rcond=None)[0][0] - F[iv]); nev.append(x.size)
            e = np.array(errs)
            print(f"rho {rho:g} K {K} tau_m {tau_m} ds {dsf*2.5:.2f} {'quad' if quad else 'lin '}: error {e.mean():+.4f} +- {e.std()/math.sqrt(e.size):.4f}, sd {e.std():.4f}, events {np.mean(nev):.0f}", flush=True)
