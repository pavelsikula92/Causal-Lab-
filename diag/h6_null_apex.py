"""H6 / F6.13 mixed: the k = 0 null J_ab with the far rows on the frozen panels (apex s < 0.2 dropped, stop at s = 12)
and on the full panel set, BD and C5, T 160 and 320, level 1. Development; decides nothing.
Usage: PYTHONPATH=. python3 diag/h6_null_apex.py"""
import time, numpy as np
from concurrent.futures import ProcessPoolExecutor
from phases.F6_order_dynamics import F6_08a_bd_action_conformal as F68A
from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S
C5=[-2.0,28.0,-82.0,88.0,-32.0]; BD=list(F68A.BD_COEFFS[4])
ORIG=S._s_nodes
def full_nodes(s_max,n_s,far):
    return ORIG(s_max,n_s,False)          # far rows on the full panel set (apex panels kept, no s=12 stop)
def task(a):
    name,T,variant=a
    F68A.BD_COEFFS[4]=list(C5 if name=="C5" else BD)
    if variant=="full": S._s_nodes=full_nodes
    t=time.time(); r=S.mixed_row(0.0,T,1.0,(4,16,0.8,8,16),32)
    return a,r["J_ab"],r["J_c"],time.time()-t
jobs=[(n,T,v) for n in ("C5","BD") for T in (160.0,320.0) for v in ("frozen","full")]
with ProcessPoolExecutor(4) as ex:
    for a,J,Jc,dt in ex.map(task,jobs): print(a,f"J_ab {J:+.4e} J_c {Jc:+.4e} ({dt:.0f}s)",flush=True)
