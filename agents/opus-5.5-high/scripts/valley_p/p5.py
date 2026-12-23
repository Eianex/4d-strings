"""Point 4 as a lattice problem. A vev set gives mass to every extra pair iff there is a perfect matching of the
bars into the fields with all mass labels in its span; the unmatched fields then stay light in every larger span."""
from p1 import *
def pairlab(i,j): return neg(add(f_[i],f_[j],base))   # label the vevs must supply (picture parity fixed: W)
def trip(op,sp_):
    n,s=em.OPERATORS[op][:4],em.OPERATORS[op][4]; return n
U={k:{f_[i] for i in leg[k]} for k in leg}
print({k:(len(m.f[k]),len(U[k])) for k in ("Q","u","d","L","e")})
QQ={add(a,b) for a in U["Q"] for b in U["Q"]}; QQQ={add(a,b) for a in QQ for b in U["Q"]}
uu={add(a,b) for a in U["u"] for b in U["u"]}; QQu={add(a,neg(b)) for a in QQ for b in U["u"]}
Qu={add(a,neg(b)) for a in U["Q"] for b in U["u"]}
both=lambda s:s|{add(x,base) for x in s}
QQQ,uu,QQu,Qu=map(both,(QQQ,uu,QQu,Qu)); print(len(QQQ),len(uu),len(QQu),len(Qu))
# colour partners of a field: all weights with the same row; map field index -> weights
wt={k:{i:[j for j in leg[k] if m.F[j]["k"]==m.F[i]["k"]] for i in m.f[k]} for k in ("d","L","e")}
def matchings(k,start=(),gen=()):
    A,B=m.f[k],m.f[k+"b"]
    yield from ((p,[pairlab(i,j) for i,j in zip(p,B)]) for p in itertools.permutations(A,len(B)))
def canon(sp_): return tuple(tuple(r) for _,r in sp_.h)
def okL(sp_,free):  # QQQL
    T3={sp_.red(x) for x in QQQ}; return not any(sp_.red(neg(f_[w])) in T3 for i in free for w in fw["L",i])
def okE(sp_,free):
    T3={sp_.red(x) for x in QQu}; return not any(sp_.red(f_[w]) in T3 for i in free for w in fw["e",i])
def ok2(sp_,fd,fx,k):
    if k=="e": T3={sp_.red(x) for x in uu}; return not any(sp_.red(neg(add(f_[a],f_[b]))) in T3 for i in fd for a in fw["d",i] for j in fx for b in fw["e",j])
    T3={sp_.red(x) for x in Qu}; return not any(sp_.red(add(f_[a],neg(f_[b]))) in T3 for i in fd for a in fw["d",i] for j in fx for b in fw["L",j])
# weights belonging to the multiplet of the highest-weight field i: same label up to roots of SU(3)xSU(2)
import numpy.linalg as la
def mult(k,i):
    out=[]; x=m.F[i]
    for j in leg[k]:
        y=m.F[j]
        if y["k"]!=x["k"]: continue
        d_=y["q"]-x["q"]
        # difference must lie in span of the SM roots: orthogonal complement charge zero -> norm check
        c=la.lstsq(RT.T,d_,rcond=None)[0]
        if np.abs(RT.T@c-d_).max()<1e-6: out.append(j)
    return out
def roots():
    Qs=[m.F[i]["q"] for i in leg["Q"]]; r=[]
    for a in leg["Q"]:
        for b in leg["Q"]:
            x,y=m.F[a],m.F[b]
            if x["k"]==y["k"] and a!=b:
                d_=x["q"]-y["q"]
                if abs(d_@m.gi@d_-2)<1e-6 and (x["col"]!=y["col"])!=(x["t3"]!=y["t3"]): r.append(d_)
    return np.array(r)
RT=roots(); print("root span rank",la.matrix_rank(RT,1e-6))
fw={(k,i):mult(k,i) for k in ("d","L","e") for i in m.f[k]}; print({k:len(v) for k,v in fw.items()})
if __name__=="__main__":
    t0=time.time(); full={k:list(m.f[k]) for k in ("d","L","e")}
    sL={}; 
    for p,g in matchings("L"):
        sp_=Span(g); free=tuple(i for i in full["L"] if i not in p)
        if okL(sp_,free): sL.setdefault((canon(sp_),free),g)
    print("L matchings that keep QQQL forbidden",len(sL),round(time.time()-t0))
    sE={}
    for p,g in matchings("e"):
        sp_=Span(g); free=tuple(i for i in full["e"] if i not in p)
        if okE(sp_,free): sE.setdefault((canon(sp_),free),g)
    print("e matchings that keep QQu*e* forbidden",len(sE))
    both_={}
    for ((_,fl),g),((_,fe),h) in itertools.product(sL.items(),sE.items()):
        sp_=Span(g+h)
        if okL(sp_,fl) and okE(sp_,fe): both_.setdefault((canon(sp_),fl,fe),g+h)
    print("both",len(both_),round(time.time()-t0),flush=True)
    sD={}
    for p,g in matchings("d"): sp_=Span(g); sD.setdefault((canon(sp_),tuple(i for i in full["d"] if i not in p)),g)
    print("d matchings",len(sD)); out=[]
    for n_,((_,fl,fe),g) in enumerate(both_.items()):
        for (_,fd),h in sD.items():
            sp_=Span(g+h)
            if okL(sp_,fl) and okE(sp_,fe) and ok2(sp_,fd,fe,"e") and ok2(sp_,fd,fl,"L"): out.append((canon(sp_),fd,fl,fe))
        if n_%20==0: print(n_,len(out),round(time.time()-t0),flush=True)
    print("all four forbidden:",len(out),"distinct spans",len({o[0] for o in out})); pickle.dump(out,open('/tmp/valley-p/p5.pkl','wb')) if (pickle:=__import__('pickle')) else 0
