from f2 import *
K13=4**(1/3)/2
def loop(M,ph,m):
    w=np.arange(1,30,2); b=PI*w/m
    return (np.cos(PI*w*ph)*m**2/(2*PI**4*w**3)*np.exp(-b*M)*(1+b*M)).sum()
class Soft:
    def __init__(s,plane,point):
        s.t=t=Tower(plane,point); s.S=S=t.S; s.E=ends(S)
        s.B={a:dedup(t.B[a]) for a in t.B}; s.U,s.T2={}, {}
        for z in s.B[0]: s.U.setdefault(z[0],[]).append(z)
        for z in s.B[2]: s.T2.setdefault(z[0],[]).append(z)
        s.src=s.sources()
        s.terms=[s.couplings(e) for e in (0,1)]
    def sources(s):
        S=s.S; z=[]; f=[]
        for x in S.S:
            r=x["L"][20:]/36
            if x["a"]==0 and np.abs(r).sum()==1 and r[2]==0 and r.sum()<0 : z.append(x["q"])
            if x["k"]==(4,0): z.append(x["q"])
        for x in S.F:
            if x["a"]%2==0: f+= [x["q"]]*x["n"]
        z,f=sum(z),sum(f)
        s.bz,s.bf=z,f
        tr=[sum(S.S[i]["q"] for i in s.E[e]) for e in (0,1)]
        s.T0,s.T1=tr[0]+(z+f)/2,tr[1]+(-z+f)/2
        assert abs(s.T0+s.T1-S.trace).max()<1e-6,(s.T0+s.T1,S.trace)
        return z-f,-z-f
    def couplings(s,e):
        """per field: [(sign-free weight, M5, phase, kind)]"""
        S=s.S; L=s.E[e]; out={}
        by={}
        for i in L: by.setdefault((S.S[i]["a"]==3,key(S.S[i]["q"])),[]).append(i)
        assert all(len(v)==1 for v in by.values())
        sg=1 if e else -1; om=1/3 if e else 2/3
        for i in L:
            q=S.S[i]["q"]; t3=S.S[i]["a"]==3; c=[(1.,0.,0.,'V')]
            for qq,zs in s.U.items():
                p=np.array(qq)/6
                for z in zs:
                    wt=1. if z[4] else 4.**(-z[3]-0*z[2])
                    if z[5] in (0,1) and (t3,key(q+p)) in by: c.append((wt,(2*z[2])**.5,z[1],'V'))
                    if t3 and abs(z[5]-om)<.01 and (True,key(-q-p)) in by and by[True,key(-q-p)]!=[i]: c.append((wt,(2*z[2])**.5,z[1],'U2'))
            for (o3,k2),(j,) in by.items():
                q2=S.S[j]["q"]
                if t3 and o3: continue
                if t3 or o3: g=sg; name='13'
                else: g=-sg; name='11'
                qq=key(g*(q+q2))
                if qq not in s.T2: continue
                f0=s.isf0(qq)
                if name=='11' and f0: continue
                if name=='11' and j==i: mult=1.
                else: mult=1.
                for z in s.T2[qq]:
                    wt=mult*(1. if f0 else K13)*4.**(-z[3]); assert not z[4]
                    c.append((wt,(2*z[2])**.5,z[1],name))
            out[i]=c
        return out
    memo={}
    def isf0(s,qq):
        if qq not in Soft.memo: Soft.memo[qq]=s.cos(qq)
        return Soft.memo[qq]
    def cos(s,qq):
        q=s.q; m=q.m; tt=np.array(qq)-6*q.off@m.g@m.ib.T; tt,v=np.round(tt).astype(int),np.zeros(28)
        for row,c_ in zip(q.h,q.u):
            if not row.any(): break
            j=np.flatnonzero(row)[0]; k=tt[j]//row[j]; tt,v=tt-k*row,v+k*(c_@q.dual)
        y,hs=q.short(q.ker,(v+q.off)@q.minus,9.)
        p2=np.round((hs[:,0]-hs[:,1]+np.array(qq)@s.S.gi@np.array(qq)/36)*3).astype(int)%6
        return (p2==0).mean()<.5
    def soft(s,m):
        """{i: (m^2_soft without D-tadpole by kind, D-tadpole, FI)} units g^2 M_s^2/(48 pi^2)"""
        u=48*PI**2; I0=loop(0,0,m); out={}
        for e in (0,1):
            for i,c in s.terms[e].items():
                q=s.S.S[i]["q"]; k=Counter()
                for wt,M,ph,n in c: k[n]+=4*u*wt*loop(M,ph,m)
                out[i]=dict(k),float(u*I0*(q@s.S.gi@s.src[e])),float(q@s.S.gi@s.S.trace)
        return out
if __name__=="__main__":
    for pt in ("valley","generic"):
        Soft.q=Q('/tmp/valley-p',pt,al=0); Soft.memo={}
        s=Soft(W[pt],pt); pickle.dump((s.terms,s.E,s.src,s.T0,s.T1,s.bz,s.bf),open(f'/tmp/valley-p/soft_{pt}.pkl','wb'))
        S=s.S; gi=S.gi; T=S.trace
        print(pt,'T0.T',s.T0@gi@T,'T1.T',s.T1@gi@T,'T0^2',s.T0@gi@s.T0,'T1^2',s.T1@gi@s.T1,'src.T',[x@gi@T for x in s.src])
        for m in (.05,.3162):
            r=s.soft(m); C=Counter()
            for e in (0,1):
                for i in s.E[e]:
                    x=S.S[i]; k,d,f=r[i]; tot=sum(k.values())
                    C[e,x["k"],x["col"] if 0 else abs(x["col"][0])+abs(x["col"][1])>0,abs(x["t3"]),x["Y"],round(mp.bl(x),2),round(f,1),round(tot/m**2,2),round(d/m**2,2),tuple(sorted((a,round(v/m**2,2)) for a,v in k.items()))]+=1
            print('m',m,'columns: end sector coloured |t3| 6Y B-L FI soft/m2 Dtad/m2 parts')
            for a,b in sorted(C.items(),key=str): print('  ',a,b)
