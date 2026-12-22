"""Refine High R6028/R6030/R6031 using exact *local* picture changes.

Read-only input: High orbit5 label table at 8902cb8. The optional
vacuum source is parsed as literal data, never executed. No assumption
of F flatness is needed for the global bounds. Right label table and
SM embedding are exactly High's, not an inferred match to Dot's Y.
"""
import argparse
import ast
import hashlib
import itertools as it
import json
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from math import factorial
from pathlib import Path
import sympy as sp

DEN=36
CARTAN=(sp.Matrix([[2,-1],[-1,2]]),sp.Matrix([[2,-1,0,0],[-1,2,-1,-1],[0,-1,2,0],[0,-1,0,2]]))
LABEL_SHA="3a4ec9ad00cd7dd0ba76f61af7f7d6e5ec5574050c7e09c9abe0d384221922a1"
VAC_SHA="c135f676ce40c2deac5ae92ef91aa4cb2199c7e1443df61b4adfefbd9efdbf65"
KINDS={"Q":((1,0),1,sp.Rational(1,6)),"u":((0,1),0,-sp.Rational(2,3)),
       "d":((0,1),0,sp.Rational(1,3)),"L":((0,0),1,-sp.S.Half),
       "e":((0,0),0,sp.S.One),"Hu":((0,0),1,sp.S.Half),
       "D":((1,0),0,-sp.Rational(1,3))}
TERMS={"up":"Q u Hu","uude":"u u d e","QQQL":"Q Q Q L","ueD":"u e D","QQD":"Q Q D"}


def add(*a):return tuple(map(sum,zip(*a)))


def prod(a,b):
    z=Counter()
    for x,n in a.items():
        for y,k in b.items():z[add(x,y)]+=n*k
    return z


def symfund(n,s):
    return Counter({(s*(a-b),s*(b-(n-a-b))):1 for a in range(n+1) for b in range(n-a+1)})


@lru_cache(None)
def char(p,q,k=1):
    w=prod(symfund(p,1),symfund(q,-1))
    if p and q:w-=prod(symfund(p-1,1),symfund(q-1,-1))
    return {(a*k,b*k):n for (a,b),n in w.items()}


def roots():
    out=[]
    for j,c in enumerate(CARTAN):
        n=c.rows
        for x in it.product(range(-2,3),repeat=n):
            v=sp.Matrix([x])
            if (v*c*v.T)[0]!=2:continue
            dyn=tuple(int(t) for t in v*c)
            for plane,height,order in (((1,1,3),) if j==0 else ((0,1,6),(2,3,6))):
                if (sum(x)-height)%order:continue
                h=tuple(int(a==plane) for a in range(3))
                out.append((dyn+(0,)*4 if j==0 else (0,0)+dyn)+h)
    assert len(out)==14
    return out


class Audit:
    def __init__(self,M):
        self.M=M
        self.labels=[tuple(int(DEN*sp.Rational(t)) for k in ("u1","p_A2","p_D4","H") for t in x[k])+(x["sector"],) for x in M]
        C=sp.diag(*CARTAN).inv()
        self.opts=[]
        for i,x in enumerate(M):
            p=sp.Matrix([list(map(sp.Rational,x["p_A2"]+x["p_D4"]))]);h=list(map(sp.Rational,x["H"]))
            assert sum(h)==-1
            oo=[]
            for r in roots():
                k=next(k for k in range(3) if r[6+k])
                dp=(p*C*sp.Matrix(r[:6]))[0]
                assert dp+h[k]>=-1
                if dp+h[k]==-1:oo.append(tuple(DEN*t for t in r))
            self.opts.append(tuple(oo))
        assert Counter(map(len,self.opts))=={5:22,6:14,3:5}
        self.st=[]
        self.N=[]
        for mi,x in enumerate(M):
            for w in it.product(*(char(*x["dynkin"][k:k+2]).items() for k in range(0,10,2))):
                flat=tuple(t for a,n in w for t in a);u=list(map(sp.Rational,x["u1"]))
                y=sp.Rational(flat[2]+2*flat[3],6)-sp.Rational(4,3)*u[0]-sp.Rational(2,3)*u[1]
                small=(*flat[:2],flat[2]+2*flat[3],*flat[6:],*u)
                q=tuple(int(DEN*t) for t in small)
                n=int(x["mult"])
                for _,k in w:n*=k
                self.st.append((mi,q,small,tuple(flat[4:6]),flat[2],y,n))
                if flat[4:6]==(0,0) and flat[2]==0 and y==0:self.N.append((mi,q,small))
        self.N=list(dict.fromkeys(self.N))
        self.B=sorted({m for m,q,w in self.N})
        assert len(self.N)==117 and len(self.B)==24

    def pick(self,c,t,y):
        return [i for i,s in enumerate(self.st) if s[3:6]==(c,t,sp.Rational(y))]

    @lru_cache(None)
    def possible(self,I,target):
        net=target[6:]
        cur={(0,)*9}
        for i in I:
            cur={add(a,b) for a in cur for b in self.opts[i]
                 if all(a[k]+b[k]<=net[k-6] for k in range(6,9))}
            if not cur:return False
        return target in cur

    @lru_cache(None)
    def allpc(self,mon,target):
        patterns={tuple(mon[k] for k in range(len(mon)) if k not in ix)
                  for ix in it.combinations(range(len(mon)),3)}
        return all(self.possible(b,target) for b in patterns)

    def global_terms(self,name,maxd):
        words=TERMS[name].split();m=len(words)
        ext={tuple(sorted(e)) for e in it.product(*[sorted({self.st[i][0] for i in self.pick(*KINDS[k])}) for k in words])}
        tar=defaultdict(list)
        for e in ext:
            L=add(*(self.labels[i] for i in e))
            tar[tuple(-x for x in L[:4]),-L[-1]%6].append((e,L[4:13]))
        for n in range(maxd-m+1):
            raw=0;good=[]
            for I in it.combinations_with_replacement(self.B,n):
                L=add(*(self.labels[i] for i in I)) if I else (0,)*14
                key=L[:4],L[-1]%6
                if key not in tar:continue
                for e,v in tar[key]:
                    target=tuple(-x-y for x,y in zip(L[4:10],v[:6]))+tuple(-DEN-x-y for x,y in zip(L[10:13],v[6:]))
                    if any(x<0 or x%DEN for x in target[6:]):continue
                    raw+=1;mon=tuple(sorted(e+I))
                    if self.allpc(mon,target):good.append((e,I))
            print(name,"global degree",m+n,"raw",raw,"all PC",len(good),flush=True)
            if good:return m+n,good
        return None,[]

    def supports(self,v):
        S=[]
        for mi,w,wt in v:
            w=tuple(map(int,w.split()))
            hit=[i for i,(m,q,small) in enumerate(self.N) if m==mi and small[:7]==w]
            assert len(hit)==1
            S.append(hit[0])
        return S

    def light_classes(self,S):
        Bq=sp.Matrix([self.N[k][1] for k in S])
        N=sp.Matrix.hstack(*Bq.nullspace()) if Bq.nullspace() else sp.zeros(11,0)
        def charge(i):return tuple(sp.Matrix([self.st[i][1]])*N)
        classes={}
        for name in ("Q","u","d","L","e"):
            c,t,y=KINDS[name]
            net=Counter()
            for i in self.pick(c,t,y):net[charge(i)]+=self.st[i][6]
            for i in self.pick(c[::-1],t,-y):net[tuple(-x for x in charge(i))]-=self.st[i][6]
            assert sum(n for n in net.values() if n>0)==3
            assert not any(n<0 for n in net.values())
            classes[name]={q for q,n in net.items() if n>0}
        return charge,classes

    def light_terms(self,name,S,maxd):
        charge,classes=self.light_classes(S)
        def light(c,t,y,k):return [i for i in self.pick(c,t,y) if charge(i) in classes[k]]
        if name=="up":
            ext=it.product(light((1,0),1,"1/6","Q"),light((-1,0),0,"-2/3","u"),self.pick((0,0),-1,"1/2"))
        elif name=="uude":
            ext=it.product(light((0,1),0,"-2/3","u"),light((1,-1),0,"-2/3","u"),
                           light((-1,0),0,"1/3","d"),light((0,0),0,"1","e"))
        else:
            assert name=="QQQL"
            ext=it.chain.from_iterable(it.product(*[light(c,t,"1/6","Q") for c,t in zip(((1,0),(-1,1),(0,-1)),spins[:3])],
                                                        light((0,0),spins[3],"-1/2","L"))
                for spins in it.product((-1,1),repeat=4) if not sum(spins))
        tar=defaultdict(list);m=len(TERMS[name].split())
        for e in ext:
            mi=tuple(self.st[i][0] for i in e);q=add(*(self.st[i][1] for i in e));L=add(*(self.labels[i] for i in mi))
            tar[tuple(-x for x in q),-L[-1]%6].append((e,mi,L[4:13]))
        for n in range(maxd-m+1):
            raw=0;good=[]
            for I in it.combinations_with_replacement(S,n):
                q=add(*(self.N[i][1] for i in I)) if I else (0,)*11
                mi=tuple(self.N[i][0] for i in I);L=add(*(self.labels[i] for i in mi)) if I else (0,)*14
                key=q,L[-1]%6
                if key not in tar:continue
                for e,mei,v in tar[key]:
                    target=tuple(-x-y for x,y in zip(L[4:10],v[:6]))+tuple(-DEN-x-y for x,y in zip(L[10:13],v[6:]))
                    if any(x<0 or x%DEN for x in target[6:]):continue
                    raw+=1;mon=tuple(sorted(mei+mi))
                    if self.allpc(mon,target):good.append((e,I))
            print(name,"light classes degree",m+n,"raw",raw,"all PC",len(good),flush=True)
            if good:return m+n,good
        return None,[]

    def fterms(self,S,maxd):
        ix=defaultdict(list)
        for i,(mi,q,w) in enumerate(self.N):ix[tuple(-x for x in q)].append(i)
        for n in range(3,maxd+1):
            raw=0;good=[]
            for I in it.combinations_with_replacement(S,n-1):
                q=add(*(self.N[i][1] for i in I))
                if q not in ix:continue
                mi=tuple(self.N[i][0] for i in I);h=add(*(self.labels[i] for i in mi))
                for i in ix[q]:
                    m=self.N[i][0];L=add(h,self.labels[m])
                    if L[-1]%6:continue
                    target=tuple(-x for x in L[4:10])+tuple(-DEN-x for x in L[10:13])
                    if any(x<0 or x%DEN for x in target[6:]):continue
                    raw+=1
                    if self.allpc(tuple(sorted((m,*mi))),target):good.append((i,I))
            print("F degree",n,"raw",raw,"all PC",len(good),"multiplet rows",len({i for i,I in good}),flush=True)
            if good:return n,good
        return None,[]

    # Cycle index evaluates the Bose symmetric products without
    # constructing gigantic tensor products of all five factors.
    @lru_cache(None)
    def singlets(self,term,sym=True):
        W={(1,1):1};front=[(1,1)]
        while front:
            a,b=front.pop()
            for k in ((-a,a+b),(a+b,-b)):
                if k not in W:W[k]=-W[a,b];front.append(k)
                else:assert W[k]==-W[a,b]
        @lru_cache(None)
        def parts(n,k=1):
            if n==0:return ((),)
            return tuple((i,*v) for i in range(k,n+1) for v in parts(n-i,i))
        mm=Counter(term)
        PP=[parts(n) if sym else ((1,)*n,) for i,n in mm.items()]
        out=Fraction(0)
        for cyc in it.product(*PP):
            c=Fraction(1)
            if sym:
                for pp in cyc:
                    for k,n in Counter(pp).items():c/=k**n*factorial(n)
            for j in range(5):
                z={(0,0):1}
                for i,p in zip(mm,cyc):
                    a,b=self.M[i]["dynkin"][2*j:2*j+2]
                    if a or b:
                        for k in p:z=prod(z,char(a,b,k))
                c*=sum(s*z.get((a-1,b-1),0) for (a,b),s in W.items())
                if not c:break
            out+=c
        assert out.denominator==1 and out>=0
        return int(out)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("labels",type=Path)
    parser.add_argument("--vacua-source",type=Path)
    args=parser.parse_args()
    raw=args.labels.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==LABEL_SHA
    A=Audit(json.loads(raw)["multiplets"])
    for kind,expected in {"up":(8,174),"uude":(8,96),"QQQL":(7,9),"ueD":(8,213),"QQD":(7,6)}.items():
        n,good=A.global_terms(kind,8)
        assert (n,len(good))==expected
        assert all(A.singlets(tuple(sorted((*e,*I))))>0 for e,I in good)
        print(kind,"Bose invariant multiplet candidates",len(good),flush=True)
    if args.vacua_source:
        raw=args.vacua_source.read_bytes()
        assert hashlib.sha256(raw).hexdigest()==VAC_SHA
        V=next(ast.literal_eval(x.value) for x in ast.parse(raw.decode()).body
               if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="VACUA" for t in x.targets))
        for vac,v in V.items():
            S=A.supports(v);print("vacuum",vac,flush=True)
            for name in ("up","uude","QQQL"):
                n,good=A.light_terms(name,S,8)
                expected={"I":{"up":12,"uude":18,"QQQL":576},
                          "II":{"up":5,"uude":12,"QQQL":216}}
                assert n==8 and len(good)==expected[vac][name]
            n,good=A.fterms(S,7)
            assert n==7 and len(good)=={"I":20,"II":16}[vac]
    print("orbit5 exact local-PC refinements passed",flush=True)


if __name__=="__main__":
    main()
