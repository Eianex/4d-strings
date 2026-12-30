# ruff: noqa
# W to K fields on a set, coefficients: table (3, 4), computed (5, 6), exact zeros, drawn; one number per invariant of the hidden SU(2) of 14, 40, 80
from pt import *
import re, ast, sys
from scipy.linalg import null_space
nm=J['names']; ixn={a:i for i,a in enumerate(nm)}; G=[J['generators'][0],J['generators'][3]]; UP=[{nm[a]:(nm[b],z) for a,b,z in g} for g in G]
LAM=2.235260532105804
comp=json.load(open(X+'/c56.json')); comp={tuple(sorted(k.split())):v[:2] for k,v in comp.items() if v[1]>0}
extra={'37.0 40.0 80.1 82.1 89.1':2**(-5/6),'37.0 40.1 80.0 82.1 89.1':-2**(-5/6),'112.2 101.0 15.0 15.0 17.1 89.1':-1.,'112.3 101.0 15.0 15.0 17.0 89.1':-1.,'104.0 10.1 52.0 53.1 54.0 58.0':-.1660,'104.0 14.2 17.1 40.0 80.1 89.1':.5015,'109.1 14.2 52.0 58.0 59.0 60.0':.1660,'31.0 52.0 58.0 59.0 60.0 82.1':.1664}
rule=pickle.load(open(X+'/rule6.pkl','rb')); zero={k for k,v in rule.items() if v=='zero'}|{tuple(sorted(w.split())) for w in ('38.0 40.0 40.1 80.1 59.0 86.0','38.0 40.1 40.1 80.0 59.0 86.0','38.1 40.0 40.0 80.1 59.0 86.0','38.1 40.0 40.1 80.0 59.0 86.0')}
known={k:v[0] for k,v in comp.items() if v[1]<.01 and len(k)<8}; known.update({tuple(sorted(k.split())):v for k,v in extra.items()}); known.update({k:0. for k in zero})
known={k:v for k,v in known.items() if k in extra or abs(v)<3}
def family(t):
    """monomials reached from t by the raising and lowering operators"""
    S={t}; todo=[t]
    while todo:
        q=todo.pop()
        for U in UP:
            for i,a in enumerate(q):
                for b,(c,z) in U.items():
                    if a==c:
                        r=tuple(sorted(q[:i]+(b,)+q[i+1:]))
                        if r not in S: S.add(r); todo.append(r)
                    if a==b:
                        r=tuple(sorted(q[:i]+(c,)+q[i+1:]))
                        if r not in S: S.add(r); todo.append(r)
    return sorted(S)
def invariant(F):
    """basis (columns) of coefficients of the plain polynomial that both operators leave alone"""
    at={t:i for i,t in enumerate(F)}; rows={}
    for u,U in enumerate(UP):
        for t in F:
            for i,a in enumerate(t):
                if a in U:
                    b,z=U[a]; r=tuple(sorted(t[:i]+(b,)+t[i+1:])); rows.setdefault((u,r),np.zeros(len(F)))[at[t]]+=z
    return null_space(np.array(list(rows.values()))) if rows else np.eye(len(F))
sym=lambda t: np.prod([factorial(v) for v in Counter(t).values()])
class W:
    def __init__(s,terms,draw=0):
        s.c,s.how={},{}; fam={}
        for k,x,r in terms:
            t=tuple(sorted([*([x] if x else []),*r]))
            if len(t)<5 or t in s.c: continue
            F=family(t); key=F[0]
            if key not in fam:
                B=invariant(F); kn=[(i,known[f]/sym(f)) for i,f in enumerate(F) if f in known]; rng=np.random.default_rng([draw,*(int(1e3*ixn[a]) for a in F[0])])
                a=.3*(rng.normal(size=B.shape[1])+1j*rng.normal(size=B.shape[1])); how='drawn'
                if B.shape[1]==0: how='no invariant'
                if kn and B.shape[1]:
                    I=[i for i,_ in kn]; v=np.array([q for _,q in kn]); p=np.linalg.pinv(B[I],rcond=1e-6); a=a-p@(B[I]@a)+p@v; rk=np.linalg.matrix_rank(B[I],tol=1e-6); how='computed' if rk==B.shape[1] else f'part {rk} of {B.shape[1]}'; s.misfit=max(getattr(s,'misfit',0),abs(B[I]@a-v).max())
                    if how=='computed' and not abs(v).max(): how='zero'
                fam[key]=dict(zip(F,B@a)) if B.shape[1] else dict.fromkeys(F,0),how
            s.c[t]=complex(fam[key][0][t]); s.how[t]=fam[key][1]
    def install(s):
        """into cf.W4 (core_fair1.Point): plain polynomial coefficients"""
        base=[(t,x*g/np.prod([factorial(v) for v in Counter(t).values()])) for tab,g in ((J['C3'],1.),(J['lam'],GST)) for t,x in tab if abs(x)>1e-6]
        cf.W4=base+[(tuple(ixn[a] for a in t),c*(GST*LAM)**(len(t)-3)) for t,c in s.c.items() if abs(c)>1e-9]
if __name__=='__main__':
    w=W(pickle.load(open(X+'/lst.pkl','rb'))); print('misfit',w.misfit)
    for t,c in sorted(w.c.items(),key=lambda z:(len(z[0]),z[0])):
        if len(t)<7: print(' '.join(t),np.round(c*sym(t),4),w.how[t])
