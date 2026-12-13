import sys, time
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, '.')
from phases.F6_order_dynamics.F6_08c_bd_action_optical import optical_row
def f(eps):
    t=time.time(); r=optical_row(0.12, (8/0.12)*(1+eps)); return eps, r['Kbb'], r['Kc'], time.time()-t
if __name__=='__main__':
    with ProcessPoolExecutor(3) as ex:
        for eps,kbb,kc,dt in ex.map(f,[0.0,1e-13,-1e-13]):
            print(f"eps {eps:+.0e}: Kbb {kbb:.16f}  Kc {kc:.16f}  ({dt:.0f}s)", flush=True)
