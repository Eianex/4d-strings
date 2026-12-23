"""5D sums: one-loop masses of the brane scalars at leading order in m_3/2."""
import sys, numpy as np, sympy as sp, e6_model_p as mp, e6_parent_first as pf, verify_610_hamiltonian as vh
from collections import defaultdict, Counter
from planes import shifted
PI=np.pi
c,W=mp.get('/tmp/valley-p')
def ends(S):
    e=[[],[]]
    for i,s in enumerate(S.S):
        r=s["L"][20:]
        if s["k"]==(1,0) or s["k"]==(3,0) and r[0]<0: e[0].append(i)
        if s["k"]==(5,1) or s["k"]==(3,1) and r[0]>0: e[1].append(i)
    return e
class Tower:
    def __init__(s,plane,point,mtop=1.0):
        s.S=S=mp.model(point); s.m=m=c.model(plane); s.point=point
        b=c.basis; inv=b.inv(); s.n=pf.num(sp.Matrix([list(map(int,c.null))])*c.nb*inv)[0]
        s.w1,s.w2=(pf.num(plane.row(k)*inv)[0] for k in (0,1))
        s.minus=sum((-1)**k*np.linalg.matrix_power(m.act,k) for k in range(6))/6
        inv6=sum(np.linalg.matrix_power(m.act,k) for k in range(6))/6
        s.pM=np.eye(28)-s.minus-inv6
        s.y2=-1/(s.w1@m.g@s.w1); s.m32=(2*s.y2)**.5
        s.ib=m.ib
        # classes of bosons: U and theta^2
        s.B={}
        for a in (0,2):
            basis=m.basis[2] if a==2 else np.eye(28)
            off=(2*m.h+c.odd*m.delta) if a==2 else np.zeros(28)
            s.B[a]=s.enum(basis,off,a,mtop)
    def enum(s,basis,off,a,mtop):
        """p with p.n=0, p_M=0, p^2=2, modulo 2n; use the degenerate limit frame: majorant without n direction"""
        m=s.m; g=m.g
        # sublattice / coset orthogonal to n and M: solve by enumeration with big radius along n (y small)
        if a==2: dual=np.linalg.inv(basis@g@basis.T)@basis
        else: dual=basis
        # majorant with a very large circle: p.w1 suppressed
        Pm=np.eye(28)
        # right part from w1,w2
        G=g+0.
        gw1,gw2=g@s.w1,g@s.w2; n1=-(s.w1@g@s.w1); n2=-(s.w2@g@s.w2)
        # choose frame w1' = w1 + t n with y small
        t=-(400-n1)/2; w1=s.w1+t*s.n; n1=-(w1@g@w1); assert n1>0, n1
        gw1=g@w1
        R=np.outer(gw1,gw1)/n1+np.outer(gw2,gw2)/n2 + -(s.pM@g@s.pM.T)
        maj=g+2*R; 
        f=dual@maj@dual.T; u=np.array(vh._lll(f).tolist(),float); d2=u@dual; f=d2@maj@d2.T
        cc=np.linalg.lstsq(d2.T,off,rcond=None)[0]; assert abs(cc@d2-off).max()<1e-7
        x=vh.short(f,cc-np.round(cc),2+2*mtop**2+.3); p=x@d2
        ok=(abs(p@g@s.n)<1e-6)&(abs(p@s.pM).max(1)<1e-6)&(abs(np.einsum('ni,ij,nj->n',p,g,p)-2)<1e-6)
        p=p[ok]
        assert abs(((p@g@m.delta)+.5)%1-.5).max()<1e-6
        out={}
        for v in p:
            q=tuple(np.round(6*v@g@s.ib.T).astype(int)); nn=v@s.minus
            pw=v@g@s.w1; pn=nn-round(pw/2)*2*s.n          # KK reduction by 2n (w1.n=1)
            ph=pn@g@s.w1; ph=(ph+1-1e-7)%2-1+1e-7
            y5=(nn@g@s.w2)**2/n2
            key=(q,round(ph,5),round(y5,6),tuple(np.round((pn-ph*s.n)@g,4)+0.))
            out[key]=(v,nn)
        res=[]
        for (q,ph,y5,_),(v,nn) in out.items():
            x2=nn@g@nn+y5
            selfc = abs(nn-round(nn@g@s.w1)*s.n).max()<1e-6
            om=(2*v@g@m.h)%1 if a==0 else 0
            res.append((q,ph,y5,x2,selfc,round(om,3)))
        return res
if __name__=="__main__":
    for pt in ("generic","valley"):
        t=Tower(W[pt],pt)
        for a in (0,2):
            r=t.B[a]; print(pt,a,len(r),Counter((round((2*z[2])**.5,3),z[4],z[5],round(z[1],3) if z[4] else None) for z in r if z[2]<.02 or z[4]))
