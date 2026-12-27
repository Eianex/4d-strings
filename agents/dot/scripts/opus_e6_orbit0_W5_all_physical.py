"""All 72 orbit0 W5 quark/adjoint multiplet couplings are physical.

One canonical kY=10/3 reading. For each of 6 up and 12 down theta1
triples, both family/weak adjoint insertions and both Q multiplets
have nonzero coefficients. Gauge Ward identities then fix the
component Clebsches; no assumptions of generic relative phases.
"""
from itertools import product,combinations
from functools import lru_cache
import sympy as sp

from opus_e6_orbit0_W5_physical import (
    frame,cuts,Z,current_coeffs,phase,csimp,cart,add,dot,sumv,
)
from opus_e6_orbit0_W5_light import spectrum,pick
from opus_e6_orbit5_local_pc_global import CARTAN,roots,char

RCO=lru_cache(None)(current_coeffs)


def right(M,mon,j,dist):
    p=[cart(tuple(map(sp.Rational,M[i]["p_D4"]))) for i in mon]
    a=[sp.Matrix([list(map(sp.Rational,M[i]["p_A2"]))]) for i in mon]
    h=[tuple(map(sp.Rational,M[i]["H"])) for i in mon];h0=h.copy()
    for i in (0,1):h[i]=tuple(t+sp.S.Half for t in h[i])
    target=tuple(-t for t in sumv(p));need=tuple(-1-t for t in sumv(h0))
    spin=sp.Matrix([[sp.S.Half,sp.S.Half],[-sp.S.Half,-sp.S.Half]]+[[0,0]]*3)
    ghost=sp.Matrix([[-sp.S.Half],[-sp.S.Half],[-1],[0],[0]])
    opts=[]
    for i in (3,4):
        rr=[]
        for r in roots():
            if any(r[:2]):continue
            v=cart(r[2:6]);hh=r[6:];k=next(k for k in range(3) if hh[k])
            dp=dot(p[i],v)+h0[i][k];assert dp>=-1
            if dp==-1:rr.append((v,hh))
        opts.append(rr)
    gg=[];aopt=[]
    for (v,w),(vv,ww) in product(*opts):
        if add(v,vv)!=target or add(w,ww)!=need:continue
        pp=p[:3]+[add(p[3],v),add(p[4],vv)]
        hh=h[:3]+[add(h[3],w),add(h[4],ww)]
        g=sp.Matrix(5,5,lambda i,k:dot(pp[i],pp[k])+dot(hh[i],hh[k])+
                    (a[i]*CARTAN[0].inv()*a[k].T)[0])+spin*spin.T-ghost*ghost.T
        gg.append(g);aopt.append(((v,w),(vv,ww)))
    assert len(gg)==3
    b=sp.Matrix(5,5,lambda i,k:0 if i==k else min(g[i,k] for g in gg))
    B=b.copy();B[3,4]+=1;B[4,3]+=1
    assert -2*sp.ones(5,1)-B*sp.ones(5,1)==sp.Matrix([int(i in (0,1,2,j)) for i in range(5)])
    u,v=[i for i in range(3) if i!=dist];P=(Z[u]-Z[v])*(Z[dist]-Z[j])
    assert B==B.extract([v if i==u else u if i==v else i for i in range(5)],
                         [v if i==u else u if i==v else i for i in range(5)])
    xx,yy,zz,tt=(Z[i] for i in (0,1,2,j))
    basis=[(xx-yy)*(zz-tt),(xx-zz)*(yy-tt),(xx-tt)*(yy-zz)]
    coeff=[]
    for sign,flip in product((1,-1),(False,True)):
        dic1,dic3=RCO(sign,flip);co=[]
        for aa in aopt:
            ps=[];hs=[];c=1
            for i in range(5):
                if i>=3:
                    vv,hh=aa[i-3];c*=(dic1 if hh[0] else dic3)[vv];ps.append(vv);hs.append(hh)
                ps.append(p[i]);hs.append(h[i])
            co.append(csimp(c*sp.exp(sp.I*sp.pi*(phase(ps)+phase(hs)))))
        assert all(co)
        pol=sum(csimp(c/co[0])*sp.prod((Z[i]-Z[k])**(g[i,k]-b[i,k])
                for i,k in combinations(range(5),2)) for c,g in zip(co,gg))
        rp,rem=sp.div(sp.expand(pol),Z[3]-Z[4],*Z)
        assert rem==0
        ap=sp.Poly(sp.expand((rp-rp.xreplace({Z[u]:Z[v],Z[v]:Z[u]}))/2),*Z)
        pp=sp.Poly(P,*Z);rr=csimp(ap.LC()/pp.LC())
        assert rr!=0 and (ap-rr*pp).is_zero
        coeff.append(rr)
        pols=[sp.Poly(q,*Z) for q in [*basis,rp]]
        keys=set(m for q in pols for m,c in q.terms())
        assert sp.Matrix([[q.coeff_monomial(m) for q in pols] for m in keys]).rank()==2
    for pairs in (((0,1),(2,j)),((0,2),(1,j)),((0,j),(1,2))):
        A=B.copy()
        for i,k in pairs:A[i,k]+=1;A[k,i]+=1
        assert min(2*A[i,k]+2 for i,k in combinations(range(5),2))>=sp.Rational(1,3)
    return B,coeff


def left(FR,M,mon,j,dist,B,tab):
    G,Q,H,Lf,Rf,K=FR
    if dist==2:
        ws=[(0,0,0,0,1,0),(0,0,-1,0,0,0),(-1,0,0,0,0,0),
            (2,-1,0,0,0,0),(-1,1,1,0,-1,0)]
    else:
        ws=[(0,0,0,0,1,0),(0,0,-1,0,0,0),(-1,0,0,0,0,0),
            (0,0,2,-1,0,0),(1,0,-1,1,-1,0)]
    if j==3:ws[3],ws[4]=ws[4],ws[3]
    for i,w in zip(mon,ws):
        assert all(w[2*k:2*k+2] in char(*M[i]["dynkin"][2*k:2*k+2]) for k in range(3))
    p=sp.Matrix([list(w)+list(map(sp.Rational,M[i]["u1"])) for i,w in zip(mon,ws)])*Lf
    r=sp.Matrix([list(map(sp.Rational,M[i]["p_A2"]+M[i]["p_D4"])) for i in mon])*Rf
    assert not any(sp.ones(1,5)*p) and all(t==1 for t in (p*G*p.T).diagonal())
    l=sp.zeros(5);sols={}
    for i,k in combinations(range(5),2):
        sec=(M[mon[i]]["sector"]+M[mon[k]]["sector"])%6
        pp=p.row(i)+p.row(k);rr=r.row(i)+r.row(k);norm=(pp*G*pp.T)[0]
        if sec%2:
            h=norm/2+sp.S.Half;x=B[i,k]+sp.ceiling(h-2-B[i,k])
        else:
            ss=tab[tuple((-x)%1 for x in pp+rr-sec*H)]
            n=min(t for t,a in ss);sols[i,k]=[a for t,a in ss if n==t];x=norm/2+n/2-2
        l[i,k]=l[k,i]=x
    diff=sp.zeros(5);diff[dist,j]=diff[j,dist]=1
    assert l==B+diff
    a,b=[i for i in range(3) if i!=dist]
    assert -2*sp.ones(5,1)-l*sp.ones(5,1)==sp.Matrix([int(i in (a,b)) for i in range(5)])
    # Unique conformal residue z_a-z_b; two nonzero antipodal fusions.
    mm=(tuple(sorted((a,dist))),tuple(sorted((b,3))))
    aa,bb=[sols[i] for i in mm]
    u=[v for n,v in tab[tuple((-x)%1 for x in p.row(4))] if n==1]
    assert list(map(len,(aa,bb,u)))==[2,2,2]
    neutral=[(v,w,k) for v,w,k in product(aa,bb,u) if not any(sumv((v,w,k)))]
    assert len(neutral)==2 and all(u==tuple(-t for t in v) for u,v in zip(*neutral))
    A=l.copy();A[a,b]+=1;A[b,a]+=1
    assert min(2*A[i,k]+2 for i,k in combinations(range(5),2))>=sp.Rational(1,3)


def verify_all(FR,M):
    F=spectrum(M);tab=cuts(FR[0],FR[5]);out=set()
    for y,h,expected in [("-2/3","1/2",6),("1/3","-1/2",12)]:
        a={F[i][0] for i in pick(F,(0,1),0,y) if M[F[i][0]]["sector"]==1}
        b={F[i][0] for i in pick(F,(0,0),1,h) if M[F[i][0]]["sector"]==1}
        f={F[i][0] for i in pick(F,(0,0),0,0)
           if M[F[i][0]]["dynkin"][:2]==[0,1] and M[F[i][0]]["sector"]==1}
        triples=[t for t in product(sorted(a),sorted(b),sorted(f))
                 if not any(sum(map(sp.Rational,v)) for v in zip(*(M[i]["u1"] for i in t)))]
        assert len(triples)==expected
        for t in triples:
            for j,adj,dist in [(4,53,2),(4,54,1),(3,15,2),(3,16,1)]:
                mon=(*t,adj,3) if j==4 else (*t,52,adj)
                B,co=right(M,mon,j,dist);left(FR,M,mon,j,dist,B,tab)
                out.add(mon);print("physical",mon,co,flush=True)
    assert len(out)==72
    return out


if __name__=="__main__":
    F=frame();verify_all(F[:6],F[-1])
