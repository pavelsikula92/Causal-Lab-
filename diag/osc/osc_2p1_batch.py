"""B4-O step 1, batch for the author's PC (decides nothing): the prepared oscillon (A 3, R0 3) on flat 2+1 orders at
several densities over two periods; one process per sprinkling; each result saved at once to
diag/out/osc2p1/rho<rho>_T<T>_s<seed>.pkl (a run that is stopped keeps what it finished; finished ones are skipped).

    python -m diag.osc.osc_2p1_batch --rhos 10,20,30 --T 16 --seeds 4 --workers 10
"""
import argparse, os, pickle, time
from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
from diag.osc import osc_2p1_order as O

OUT = os.path.join("diag", "out", "osc2p1")


def job(rho, T, s):
    fn = os.path.join(OUT, f"rho{rho:g}_T{T:g}_s{s}.pkl")
    if os.path.exists(fn):
        return fn, "cached"
    t0 = time.time()
    out = O.run(rho, T, derive_seed(48000, "B4O2", rho, s))
    out["rho"], out["T"], out["seed"] = rho, T, s
    pickle.dump(out, open(fn + ".tmp", "wb"))
    os.replace(fn + ".tmp", fn)
    return fn, f"{time.time() - t0:.0f} s"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--rhos", default="10,20,30")
    ap.add_argument("--T", type=float, default=16.0)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    rhos = [float(x) for x in a.rhos.split(",")]
    jobs = [(rho, a.T, s) for rho in sorted(rhos, reverse=True) for s in range(a.seeds)]   # the longest first
    t0 = time.time()
    res = parallel_map(job, jobs, a.workers, lambda m: print(m, flush=True),
                       lambda i, r, d, n: f"[osc2p1] {d}/{n}: {os.path.basename(r[0])} {r[1]} ({time.time() - t0:.0f}s)")
    print("done:", len(res))
