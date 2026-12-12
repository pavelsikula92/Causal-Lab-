"""Development (decides nothing): mixed and optical K_hat rows with BD and the five-layer kernel C5 (docs/derivations/age_T_review.md section 6). Usage: python diag/kern_c5_mo.py {BD|C5s} {mixed|optical}"""
import time, sys
import phases.F6_order_dynamics.F6_08a_bd_action_conformal as F
from phases.F6_order_dynamics.F6_08b2_bd_action_mixed_rev import mixed_row
from phases.F6_order_dynamics.F6_08c_bd_action_optical import optical_row
BD=(-1.0,9.0,-16.0,8.0); C5s=(-2.0,28.0,-82.0,88.0,-32.0)
name, sector = sys.argv[1], sys.argv[2]
F.BD_COEFFS={4:{'BD':BD,'C5s':C5s}[name]}
fn = {'mixed': mixed_row, 'optical': optical_row}[sector]
for k, Ts in ((0.12, (33.3, 66.7)), (0.06, (66.7, 133.3))):
    for T in Ts:
        t=time.time(); r=fn(k, T)
        keys=[x for x in ('Kab','Kbb','Kc') if x in r]
        print(name, sector, k, T, {x: round(r[x],6) for x in keys}, f"{time.time()-t:.0f}s", flush=True)
