"""F-term masses of the tachyonic fields from the neutral vevs of the D-term vacuum: which couplings e ebar phi, L Lbar phi are allowed?"""
from g3 import *
for pt in ("valley","generic"):
    S=mp.model(pt); s=Fake(); s.S=S; s.E=ends(S); M=pickle.load(open(f'/tmp/valley-p/masses_{pt}.pkl','rb')); s.soft=lambda m:M[m]
    ferm=defaultdict(list)
    for i,f in enumerate(S.F): ferm[tuple(np.round(6*f["q"]).astype(int))].append(i)
    for m in (.02,.05,.1,.15,.2,.25,.3162,.4):
        L,w,mu,D,V,sf=qp(s,m,only=lambda x:(x["col"],x["t3"],x["Y"])==((0,0),0,0))
        on={i:float(w[k]) for k,i in enumerate(L) if w[k]>1e-3}; onb={j for i in on for j in (i,S.bar[i])}
        out=[]
        for e in (0,1):
            for i in s.E[e]:
                x=S.S[i]; v=float(x["q"]@D)+sum(M[m][i][0].values())+M[m][i][1]
                if v<-1e-3:
                    F=[f for f in ferm[tuple(np.round(6*x["q"]).astype(int))]]
                    part=[]
                    for f in F:
                        for g,y in enumerate(S.F):
                            c=[t for t in S.at.get(S.need(S.F[f],y),()) if t in onb]
                            if c: part.append((f,g,[(t,round(on.get(t,on.get(S.bar[t],0)),2)) for t in c]))
                    out.append((name(x),x["k"],round(v,3),len(F),part))
        agg={}
        for a in out: agg.setdefault((a[0],a[1]),[]).append((a[2],a[3],a[4][:2]))
        print(pt,m,'on',{(S.S[i]["k"],i):round(v,2) for i,v in on.items()})
        for k,v in agg.items(): print('    ',k,len(v),v[0])
