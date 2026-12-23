import pickle, itertools
from f1 import *
from quart2 import Q
def dedup(r):
    out={}
    for z in r:
        k=(z[0],abs(z[1]),'s',z[5]) if z[4] else (id(z),)
        out[k]=z
    return list(out.values())
def key(q): return tuple(np.round(6*np.asarray(q)).astype(int).tolist())
if __name__=="__main__":
    t=Tower(W['valley'],'valley'); S=t.S; E=ends(S); print([len(e) for e in E])
    B={a:dedup(t.B[a]) for a in t.B}
    U={}; T2={}
    for z in B[0]: U.setdefault(z[0],[]).append(z)
    for z in B[2]: T2.setdefault(z[0],[]).append(z)
    # U2 phases
    for e in (0,1):
        C=Counter()
        L=[i for i in E[e] if S.S[i]["a"]==3]
        for i,j in itertools.combinations_with_replacement(L,2):
            qq=key(-S.S[i]["q"]-S.S[j]["q"])
            for z in U.get(qq,[]): C[z[5],z[4],round(z[3],2),i==j]+=1
        print('U2',e,C)
    # f0 classes
    q=Q('/tmp/valley-p','valley',al=0)
    def cosets(qq):
        m=q.m; tt=np.array(qq)-6*q.off@m.g@m.ib.T; tt,v=np.round(tt).astype(int),np.zeros(28)
        for row,c_ in zip(q.h,q.u):
            if not row.any(): break
            j=np.flatnonzero(row)[0]
            if tt[j]%row[j]: return None
            k=tt[j]//row[j]; tt,v=tt-k*row,v+k*(c_@q.dual)
        if tt.any(): return None
        y,hs=q.short(q.ker,(v+q.off)@q.minus,9.)
        p2=np.round((hs[:,0]-hs[:,1]+np.array(qq)@S.gi@np.array(qq)/36)*3).astype(int)%6
        return Counter(p2.tolist())
    memo={}
    for name in ('AB','AA'):
      for e in (0,1):
        a=[i for i in E[e] if S.S[i]["a"]!=3]; b=[i for i in E[e] if S.S[i]["a"]==3] if name=='AB' else a
        C=Counter()
        for i,j in itertools.product(a,b):
            sg=(-1 if e==0 else 1)*(1 if name=='AB' else -1)
            qq=key(sg*(S.S[i]["q"]+S.S[j]["q"]))
            if qq in T2:
                if qq not in memo: memo[qq]=cosets(qq)
                k=memo[qq]; k2=tuple(sorted((x,round(n/sum(k.values()),1)) for x,n in k.items()))
                C[k2,any(z[4] for z in T2[qq]),len(T2[qq])]+=1
        print(name,e); [print('   ',x,n) for x,n in C.items()]
