"""F5.7a step 3 (development, decides nothing): density scaling of the FROZEN B3a growth rule (geo 3: binned midpoint
cone with the parent fallback, unchanged). Per rho: the link cones in the static well (link_cones.py), the kernel
response to a static source at x = 5 in the well and on the flat order (kernel_response.py), and the linear packet
(A 0.3) in the static well vs flat (static_well.py). No diagnostic cone switch is used. One process per job; finished
outputs are skipped. Summary: diag/osc/f57_diag/b3a_rho_scan_summary.py.

    python -m diag.osc.f57_diag.b3a_rho_scan --rhos 6 8 15 30 --seeds 3 --workers 10
    python -m diag.osc.f57_diag.b3a_rho_scan --rhos 60 --seeds 3 --workers 7 --kernel-only
    python -m diag.osc.f57_diag.b3a_rho_scan --geo 11 ...   (the cone-construction test: variant S against B3a)
"""
import argparse, os, subprocess, sys, time
from core.stats.parallel import parallel_map

OUT = os.path.join("diag", "out", "f57_diag")
S = os.path.join("diag", "osc", "f57_diag")


def tag(r):
    return f"{r:g}"


def jobs(rhos, seeds, kernel_only=False, geo=3):
    G = str(geo); gt = "" if geo == 3 else f"_g{geo}"
    J = []
    for r in sorted(rhos, reverse=True):          # the slow ones first
        J.append(([os.path.join(S, "link_cones.py"), tag(r), G], os.path.join(OUT, f"linkcones_rho{tag(r)}_g{geo}.pkl")))
        for s in range(seeds):
            for g in ("well", "flat"):
                fn = f"kresp_order_{g}_static_x5" + gt + ("" if r == 8 else f"_rho{tag(r)}") + f"_s{s}.pkl"
                J.append(([os.path.join(S, "kernel_response.py"), "order", g, "static", "5", str(s), G, tag(r)],
                          os.path.join(OUT, fn)))
            if kernel_only:
                continue
            fn = "static_A0.3" + gt + ("" if r == 6 else f"_rho{tag(r)}") + f"_s{s}.pkl"
            J.append(([os.path.join(S, "static_well.py"), "0.3", str(s), G, tag(r)], os.path.join(OUT, fn)))
    return J


def run(args, out):
    if os.path.exists(out):
        return out, "cached"
    t0 = time.time()
    p = subprocess.run([sys.executable] + args, capture_output=True, text=True)
    if p.returncode != 0:
        return out, "FAILED: " + p.stderr.strip().splitlines()[-1] if p.stderr.strip() else "FAILED"
    return out, f"{time.time() - t0:.0f} s"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--rhos", type=float, nargs="+", default=[6.0, 8.0, 15.0, 30.0])
    ap.add_argument("--seeds", type=int, default=3); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--kernel-only", action="store_true", help="link cones and kernel response only (no packet)")
    ap.add_argument("--geo", type=int, default=3, help="3: the frozen B3a rule (control); 11: variant S (cone test)")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time(); J = jobs(a.rhos, a.seeds, a.kernel_only, a.geo)
    res = parallel_map(run, J, a.workers, lambda m: print(m, flush=True),
                       lambda i, r, dn, n: f"[b3a-rho] {dn}/{n}: {os.path.basename(r[0])} {r[1]} ({time.time() - t0:.0f}s)")
    print("done:", len(res))
