"""development check of F5.2g: its own task/evaluate on cached development orders (16 'B4dev', 32 F5.2e, 8 base-7
F5.2f smoke orders) with 400 development references (base 43000)."""
import os, pickle, sys, time, importlib
sys.path.insert(0, '/home/claude/causal-lab-'); os.chdir('/home/claude/causal-lab-')
from core.order.sprinkle import derive_seed
from core.stats.parallel import parallel_map
import phases.F5_gravity.F5_02g_chain_fall_3p1 as T
p = dict(T.TEST["params"]); nref = int(sys.argv[1])
seeds = [derive_seed(41000, "B4dev", s) for s in range(16)] + [derive_seed(0, "F5.2e", 30.0, s) for s in range(32)] + \
        [derive_seed(7, "F5.2f", 30.0, s) for s in range(8)]
T.run_seed = lambda base, rho, k: seeds[k]
fn = "diag/out/dev/f52g_dev_rows.pkl"
if os.path.exists(fn):
    pairs, refs = pickle.load(open(fn, "rb"))
else:
    pairs = parallel_map(T.task, [("pair", p, k, -1) for k in range(len(seeds))], 2, lambda m: None, lambda *a: None)
    refs = parallel_map(T.task, [("ref", p, k, 43000) for k in range(nref)], 2, lambda m: None, lambda *a: None)
    pickle.dump((pairs, refs), open(fn, "wb"))
res = T.evaluate(p, pairs, refs, -1, time.time())
print(res.status)
for l in res.lines:
    print(l)
