import sys,json,time
from quart2 import *
from planes import shifted
from collections import defaultdict
q=Q('/tmp/valley-p','valley'); S=q.states; w=q.w['valley']
Tn=S.gi@S.trace
def fields(k): return [i for i,s in enumerate(S.S) if s["k"]==k and s["L"][20]>0]
pairs=[(i,j) for a in (0,1) for i in fields((5,a)) for j in fields((3,1-a))]
def poles(top=1.0):
    m=q.m; H=defaultdict(list)
    p,l2,r2=m.momenta(2,1,2+1.6,1/3+top/2+.02)
    ok=abs(l2-r2-5/3)<1e-6; n=p[ok]@q.minus; qq=np.round(6*p[ok]@m.g@m.ib.T).astype(int)
    x2,y2=(np.einsum("ni,ij,nj->n",n,g,n) for g in (m.gl,m.gr))
    for c,x,y in zip(qq.tolist(),x2,y2): H[tuple(c)].append((2*y-2/3,x,y))
    return H
res={}; BD=float(__import__("os").environ.get("BD","12"))
for y2 in sys.argv[2:]:
    q.set(shifted(q.c,w,y2)); H=poles(); rows=[]
    for i,j in pairs:
        a,b=S.S[i],S.S[j]; dot=float(a["q"]@S.gi@b["q"]); cov=round((2*dot)%1,3)==.5
        hit=[]
        c=np.round(6*(a["q"]-b["q"])).astype(int)          # B with r1>0: psi_3 channel is A - B
        K=4**(1/3)/2 if cov else 1.
        for s in (1,-1): hit+=H.get(tuple(s*c),[])if s==1 else []
        kd=[z for z in hit if abs((z[1]-z[2]-2*dot+1/3+1)%2-1)<1e-3]
        e=-8*sum(K*z[2]/2*4**(-z[1]-z[2])/z[0] for z in kd)
        rows.append((e-dot,e,i,j,dot,min([z[0] for z in kd],default=None)))
    rows.sort()
    out=[]; seen=set()
    for r in rows[:40]:
        key=(round(r[0],3),S.S[r[2]]["k"])
        neu=r[2] in S.neutral and r[3] in S.neutral
        if (key,neu) in seen or len(out)>=int(sys.argv[1]): continue
        seen.add((key,neu)); t=time.time()
        try: l,d,M=lam(q,r[2],r[3],bound=BD)
        except IndexError: print("skip"); continue
        out.append(dict(A=[r[2],S.S[r[2]]["k"],S.S[r[2]]["Y"]],B=[r[3],S.S[r[3]]["k"],S.S[r[3]]["Y"]],dot=round(d,3),pole=round(r[1],3),mH2=r[5],lam=round(float(l),4),neutral=neu))
        print(y2,round((2*float(sp.Rational(y2)))**.5,4),out[-1],round(time.time()-t),flush=True)
