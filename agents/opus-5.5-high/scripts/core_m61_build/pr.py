# ruff: noqa
import full; from full import *; import sys
from a2cubed_5_proton import LIMIT
z,k3,kd,seeds=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
put('S40',z); s=At('S40'); S=cf.T; t0=time.time()
for seed in range(100,100+seeds):
    s.draw(seed); l,inv=s.l,np.linalg.pinv(s.C['d'],rcond=1e-14); O={}
    def g(*b):
        A,o=cf.block(s,[S[k] for k in b[:-1]],b[-1]); O[' '.join(b[:-1])]=(int(o.min()),int((o<99).sum())); return A
    ue,ud=np.einsum('abh,bj->ajh',g('u','e','db',k3),l['e']),np.einsum('abh,bj->ajh',g('u','d','d',k3),l['d'])
    qq,ql=np.einsum('abh,ai,bj->ijh',g('Q','Q','db',k3),l['Q'],l['Q']),np.einsum('abh,ai,bj->ijh',g('Q','L','d',k3),l['Q'],l['L'])
    r=np.einsum('ijh,hg,klg->ijkl',ue,inv.T,ud); d=np.einsum('abcd,ck,dl->albk',g('u','u','d','e',kd),l['d'],l['e']) if kd>=0 else 0*r
    r=r+d; r=(r-r.transpose(2,1,0,3))/2; w=np.einsum('ijh,hg,klg->ijkl',qq,inv.T,ql); k=float(max(abs(r).max(),abs(w).max()))
    print('zero',z,'K',k3,kd,seed,'uude',f'{abs(r).max():.2g}','QQQL',f'{abs(w).max():.2g}','direct',f'{abs(d).max():.2g}',O,f'm_S>= {(k*3e3/cf.MS/LIMIT/16/np.pi**2)**.5:.1e}',round(time.time()-t0,1),flush=True)
