"""
perf_q -- performance tests for the quantum instruments (development, decides nothing; 29 Nov 2026)
==================================================================================================
The cost of Q.1c is the dense linear algebra of one order: K_R = aC(1 - abC)^(-1) and |Delta| = (Delta^T Delta)^(1/2)
(Re Q = |Delta|/2 at a few probe pairs). Three ways to make it faster are measured against the method of the frozen
test (np.linalg.solve + SVD) on the same orders, for accuracy at the probe entries and for time:

  --bench algo     the algorithm: (a) SVD (Q.1c), (b) eigh of Delta^T Delta (squares the condition: ~1e-8),
                   (c) Lanczos for |Delta| e_p (only the probe columns, k steps), plus solve_triangular for K_R
                   (C is strictly upper triangular in the order of u)
  --bench threads  BLAS threads per process: throughput (realisations per hour) of the |Delta| step for
                   (processes x threads) in {8x1, 4x2, 2x4, 1x8} (or as given), all processes running together
  --bench gpu      CuPy on an NVIDIA card: eigh of Delta^T Delta in float64 and float32, time and accuracy against the
                   CPU SVD; needs  pip install cupy-cuda12x --no-deps  and  pip install fastrlock  (--no-deps keeps
                   numpy at 2.2.6)

Orders: the light-cone square of Q.1c, m = 10 (b = -m^2/rho), N_exp as given, 4 probe points in the centre; the error
is max |Re Q_method - Re Q_SVD| over the probe pairs, in units of the amplitude 1/4.

Rev 2 (30 Nov): --bench threads sets the BLAS thread count through the environment of the spawned processes
(OPENBLAS/OMP/MKL/BLIS_NUM_THREADS) before numpy is imported there; rev 1 limited the threads with threadpoolctl
before numpy was loaded, which had no effect, and needed threadpoolctl. The thread count seen by BLAS is reported
when threadpoolctl happens to be installed.

Usage (after Q.1c has finished, so that the machine is idle):
  python -m diag.perf_q --bench algo --n 1000,2000,4000,8000
  python -m diag.perf_q --bench threads --n 4000 --configs 8x1,4x2,2x4,1x8 --tasks 16
  python -m diag.perf_q --bench gpu --n 2000,4000,8000
"""

from __future__ import annotations

import argparse
import json
import os
import time
from datetime import datetime, timezone
from pathlib import Path

NAME = "perf_q"


def make_order(n_exp, m=10.0, seed=1):
    import numpy as np
    rng = np.random.default_rng(seed)
    n = int(n_exp)
    pts = [(0.47, 0.455), (0.53, 0.545), (0.462, 0.537), (0.538, 0.463)]          # general position
    u = np.concatenate([rng.random(n), [p[0] for p in pts]])
    v = np.concatenate([rng.random(n), [p[1] for p in pts]])
    o = np.argsort(u, kind="stable"); u = u[o]; v = v[o]
    inv = np.empty_like(o); inv[o] = np.arange(o.size)
    probes = [int(inv[n + i]) for i in range(len(pts))]
    C = ((u[:, None] < u[None, :]) & (v[:, None] < v[None, :])).astype(float)
    return C, -m * m / (2.0 * n_exp), probes


def kr_solve(C, b):
    import numpy as np
    N = C.shape[0]
    return 0.5 * np.linalg.solve((np.eye(N) - 0.5 * b * C).T, C.T).T


def kr_triangular(C, b):
    import numpy as np
    import scipy.linalg as sl
    N = C.shape[0]
    # K_R (1 - abC) = aC  <=>  (1 - abC)^T K_R^T = a C^T, lower triangular in this order
    return 0.5 * sl.solve_triangular((np.eye(N) - 0.5 * b * C).T, C.T, lower=True, unit_diagonal=True).T


def absd_svd(D, probes):
    import numpy as np
    _, s, Vt = np.linalg.svd(D)
    V = Vt[:, probes]
    return (V.T * s) @ V


def absd_eigh(D, probes):
    import numpy as np
    lam, E = np.linalg.eigh(D.T @ D)
    W = E[probes]
    return (W * np.sqrt(np.clip(lam, 0.0, None))) @ W.T


def absd_lanczos(D, probes, k):
    import numpy as np
    n = D.shape[0]
    cols = []
    for p in probes:
        V = np.zeros((k + 1, n)); al = np.zeros(k); be = np.zeros(k)
        V[0, p] = 1.0
        kk = k
        for j in range(k):
            w = -(D @ (D @ V[j]))
            al[j] = V[j] @ w
            w -= V[:j + 1].T @ (V[:j + 1] @ w)
            w -= V[:j + 1].T @ (V[:j + 1] @ w)
            be[j] = np.linalg.norm(w)
            if be[j] < 1e-13:
                kk = j + 1
                break
            V[j + 1] = w / be[j]
        T = np.diag(al[:kk]) + np.diag(be[:kk - 1], 1) + np.diag(be[:kk - 1], -1)
        lam, S = np.linalg.eigh(T)
        cols.append(V[:kk].T @ (S @ (np.sqrt(np.clip(lam, 0.0, None)) * S[0])))
    X = np.array(cols)
    return X[:, probes]


def bench_algo(ns, ks):
    import numpy as np
    L = ["perf_q algo: Re Q at 4 probe points (6 pairs + 4 diagonal), error against the SVD in units of 1/4; times in s"]
    for n in ns:
        C, b, pr = make_order(n)
        t = time.time(); KR = kr_solve(C, b); t_solve = time.time() - t
        t = time.time(); KR2 = kr_triangular(C, b); t_tri = time.time() - t
        L.append(f"  N {n}: K_R solve {t_solve:.1f}  solve_triangular {t_tri:.1f}  (max diff {np.max(np.abs(KR - KR2)):.1e})")
        D = KR - KR.T
        del KR, KR2, C
        t = time.time(); ref = absd_svd(D, pr); t_svd = time.time() - t
        t = time.time(); x = absd_eigh(D, pr); t_e = time.time() - t
        L.append(f"    |Delta| SVD {t_svd:.1f}   eigh(Delta^T Delta) {t_e:.1f}  err {np.max(np.abs(x - ref)) / 2 / 0.25:.1e}")
        for k in ks:
            t = time.time(); x = absd_lanczos(D, pr, k); t_l = time.time() - t
            L.append(f"    Lanczos k {k:4d}: {t_l:.1f}  err {np.max(np.abs(x - ref)) / 2 / 0.25:.1e}")
        print("\n".join(L[-2 - len(ks):]), flush=True)
    return L


_THREAD_VARS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")


def _thread_worker(args):
    # The BLAS thread count is fixed by the environment of the spawned process (set by bench_threads before the pool
    # starts), read by numpy's BLAS when numpy is first imported here. No threadpoolctl is needed.
    n, threads, seed, method = args
    import numpy as np
    seen = None
    try:
        from threadpoolctl import threadpool_info
        seen = sorted({d.get("num_threads") for d in threadpool_info() if d.get("user_api") == "blas"})
    except ImportError:
        pass
    C, b, pr = make_order(n, seed=seed)
    KR = kr_triangular(C, b)
    D = KR - KR.T
    del KR, C
    t = time.time()
    (absd_svd if method == "svd" else absd_eigh)(D, pr)
    return time.time() - t, seen


def bench_threads(n, configs, tasks, method):
    from multiprocessing import get_context
    L = [f"perf_q threads: N {n}, the |Delta| step ({method}), {tasks} realisations per configuration"]
    saved = {k: os.environ.get(k) for k in _THREAD_VARS}
    try:
        for cfg in configs:
            procs, threads = (int(x) for x in cfg.split("x"))
            for k in _THREAD_VARS:
                os.environ[k] = str(threads)
            t0 = time.time()
            with get_context("spawn").Pool(procs) as P:
                res = P.map(_thread_worker, [(n, threads, 100 + i, method) for i in range(tasks)])
            wall = time.time() - t0
            times = [r[0] for r in res]
            seen = sorted({str(r[1]) for r in res})
            L.append(f"  {procs} processes x {threads} threads: wall {wall:.0f} s, {tasks / wall * 3600:.0f} "
                     f"realisations per hour (one realisation {sum(times) / len(times):.0f} s; BLAS threads seen "
                     f"{', '.join(seen)})")
            print(L[-1], flush=True)
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    return L


def bench_gpu(ns):
    L = ["perf_q gpu: eigh of Delta^T Delta on the GPU (CuPy), against the CPU SVD; error in units of 1/4"]
    try:
        import cupy as cp
    except Exception as e:                                   # noqa: BLE001
        L.append(f"  CuPy not available ({type(e).__name__}: {e}); install: pip install cupy-cuda12x --no-deps ; "
                 f"pip install fastrlock")
        print(L[-1]); return L
    import numpy as np
    L.append(f"  device: {cp.cuda.runtime.getDeviceProperties(0)['name'].decode()}")
    for n in ns:
        C, b, pr = make_order(n)
        KR = kr_triangular(C, b); D = KR - KR.T
        del KR, C
        t = time.time(); ref = absd_svd(D, pr); t_cpu = time.time() - t
        line = f"  N {n}: CPU SVD {t_cpu:.1f} s"
        for dt in ("float64", "float32"):
            Dg = cp.asarray(D, dtype=dt)
            cp.cuda.Stream.null.synchronize()
            t = time.time()
            lam, E = cp.linalg.eigh(Dg.T @ Dg)
            W = E[pr]
            x = (W * cp.sqrt(cp.clip(lam, 0.0, None))) @ W.T
            cp.cuda.Stream.null.synchronize()
            tg = time.time() - t
            err = float(np.max(np.abs(cp.asnumpy(x).astype(float) - ref))) / 2 / 0.25
            line += f" | GPU eigh {dt} {tg:.1f} s, err {err:.1e}"
            del Dg, lam, E
            cp.get_default_memory_pool().free_all_blocks()
        L.append(line); print(line, flush=True)
    return L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", choices=["algo", "threads", "gpu"], required=True)
    ap.add_argument("--n", default="1000,2000,4000")
    ap.add_argument("--k", default="200,400,800")
    ap.add_argument("--configs", default="8x1,4x2,2x4,1x8")
    ap.add_argument("--tasks", type=int, default=16)
    ap.add_argument("--method", choices=["svd", "eigh"], default="svd")
    a = ap.parse_args()
    ns = [int(x) for x in a.n.split(",")]
    t0 = time.time()
    if a.bench == "algo":
        L = bench_algo(ns, [int(x) for x in a.k.split(",")])
    elif a.bench == "threads":
        L = bench_threads(ns[0], a.configs.split(","), a.tasks, a.method)
    else:
        L = bench_gpu(ns)
    L.append(f"total {time.time() - t0:.0f} s; cpu_count {os.cpu_count()}")
    out = Path(__file__).resolve().parent / "out"; out.mkdir(exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    (out / f"{NAME}_{a.bench}_{stamp}.txt").write_text("\n".join(L) + "\n")
    print(L[-1]); print(f"saved diag/out/{NAME}_{a.bench}_{stamp}.txt")


if __name__ == "__main__":
    main()
