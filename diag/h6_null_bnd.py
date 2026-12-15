"""H6 / F6.13 mixed: the boundary term of the age cut against its s_top cut-off and node count, BD and C5. Development; decides nothing.
Usage: PYTHONPATH=. python3 diag/h6_null_bnd.py"""
import sys, time
from phases.F6_order_dynamics import F6_08a_bd_action_conformal as F68A
from phases.F6_order_dynamics import F6_08b2_bd_action_mixed_rev as S
C5=[-2.0,28.0,-82.0,88.0,-32.0]
BD=list(F68A.BD_COEFFS[4])
print("edges", S._s_edges_extended(4,1.0)[:40])
for name,C in (("BD",BD),("C5",C5)):
    F68A.BD_COEFFS[4]=list(C)
    for T in (40.0,160.0,320.0):
        for k in (0.0,0.05):
            cos,wa=S.angle_nodes(k,T,1.0)
            row=[]
            for st,npr in ((16.0,32),(16.0,64),(24.0,64),(32.0,64),(48.0,96)):
                b=sum(float(wa[a])*S._boundary_term(k,float(cos[a]),T,npr,st) for a in range(cos.size))
                row.append(f"{st:.0f}/{npr}:{b:+.4e}")
            print(name,"T",T,"k",k," ".join(row),flush=True)
