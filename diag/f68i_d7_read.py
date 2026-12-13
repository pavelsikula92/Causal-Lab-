"""
Development (decides nothing): read the author's D7 cache rows for one (eps, gamma) from a read-only copy and sum them
with f68i_d7.summarise / f68i_d2d.patch_sum unchanged; prints the row integrals exact / near-field and the core
|sig_hat| <= 6 (F6.8i card draft section 8). f68i_dev sections 19-22.
Usage: python diag/f68i_d7_read.py EPS GAMMA [CACHE_DIR]
"""
import json,glob,math,sys
import numpy as np
from diag import f68i_d7 as D7
from diag import f68i_d2d as D2D
eps,gam=float(sys.argv[1]),float(sys.argv[2])
CACHE=sys.argv[3] if len(sys.argv)>3 else "/mnt/user-data/uploads/causality_lab/diag/out/f68i_d7_cache"
vals={}
for f in glob.glob(CACHE+"/*.json"):
    d=json.load(open(f)); a=d['args']
    if len(a)==5 and a[0]==eps and a[1]==gam: vals[a[2]]=d['value']
V=[vals[i] for i in range(30)]
s=D7.summarise(eps,gam,V)
print({k:s[k] for k in ('Q','Q_core','Q_nf','pred','R','R_nf','R_q','guides','max_nray','nv','max_check')})
print('tails',s['tails'])
D7._with_const(eps); rows=D2D.patch_nodes(eps,gam,D2D.NS,D2D.NT)
nfs=D2D.patch_sum([dict(r,J_nf=v['J_nf']) for r,v in zip(rows,V)],'J_nf')
print('nf tails',nfs['tails'], 'nf core', nfs['core'])
c6=[0,0]
for r,v in zip(rows,V):
    ex=2*np.dot(r['w_tau'],v['J']); nf=2*np.dot(r['w_tau'],v['J_nf'])
    if abs(r['sig_hat'])<=6: c6[0]+=r['w_sig']*ex*r['jac']; c6[1]+=r['w_sig']*nf*r['jac']
    print(f"sig_hat {r['sig_hat']:+7.2f}  ex {ex:+.4e}  nf {nf:+.4e}  ratio {ex/nf:7.3f}  check {v['check'].get('rel',float('nan')):.1e}  maxJ {max(abs(x) for x in v['J']):.1e}")
print(f"core |sig_hat|<=6: ex {c6[0]/2/math.pi:+.5e} nf {c6[1]/2/math.pi:+.5e} ratio {c6[0]/c6[1]:.4f}")
