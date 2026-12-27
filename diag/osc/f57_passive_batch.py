"""F5.7 passive development, batch for the author's PC (decides nothing): the prepared oscillon at distance d from an
inserted static load in the grown 2+1 order, with kappa and with kappa = 0 on the same candidates; one process per
sprinkling; each result saved at once to diag/out/f57p/rho<rho>_s<seed>.pkl (finished ones are skipped).

    python -m diag.osc.f57_passive_batch --rho 10 --seeds 40 --workers 10 [--own 0]
"""
import argparse, os, pickle, time
from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from diag.osc import f57_passive_dev as P

OUT = os.path.join("diag", "out", "f57p")


def job(rho, T, kappa, Q, d, own, s):
    tag = "" if own == 1 else f"_own{own:g}"
    fn = os.path.join(OUT, f"rho{rho:g}_T{T:g}_k{kappa:g}_Q{Q:g}_d{d:g}{tag}_s{s}.pkl")
    if os.path.exists(fn):
        return fn, "cached"
    t0 = time.time()
    o = P.run(rho, T, kappa, Q, d, derive_seed(49100, "F57pdev", rho, s), own=own)
    o["args"] = dict(rho=rho, T=T, kappa=kappa, Q=Q, d=d, own=own, seed=s)
    pickle.dump(o, open(fn + ".tmp", "wb")); os.replace(fn + ".tmp", fn)
    return fn, f"{time.time() - t0:.0f} s"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--rho", type=float, default=10.0); ap.add_argument("--T", type=float, default=12.0)
    ap.add_argument("--kappa", type=float, default=0.01); ap.add_argument("--Q", type=float, default=40.0)
    ap.add_argument("--d", type=float, default=5.0); ap.add_argument("--seeds", type=int, default=40)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--own", type=float, default=1.0, help="1: the oscillon's own gravity on; 0: a pure test field")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    jobs = [(a.rho, a.T, a.kappa, a.Q, a.d, a.own, s) for s in range(a.seeds)]
    res = parallel_map(job, jobs, a.workers, lambda m: print(m, flush=True),
                       lambda i, r, dn, n: f"[f57p] {dn}/{n}: {os.path.basename(r[0])} {r[1]} ({time.time() - t0:.0f}s)")
    print("done:", len(res))
