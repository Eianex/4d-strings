# ruff: noqa
"""build-readall: whole blocks with net three: fermions and ordinary scalars of each hand (needs quick.pkl of build_readall.py in RA)"""
# whole blocks with net three: fermions and ordinary scalars of each hand, by the representation of the block (its highest weight)
import pickle, collections, os
import build_readall as A, numpy as np
D=pickle.load(open('ra/quick.pkl','rb')); C=collections.Counter; n=C(); eq=C()
def simple(F,rng=np.random.default_rng(1)):
    v=rng.normal(size=F.shape[1]); pos=F[F@v>0]
    return pos[[not any(np.abs(x-y-z).max()<1e-6 for y in pos for z in pos) for x in pos]]
for z,(g,c,_,_) in D.values():
    if not any(k[0]=='net three' and k[1] in ('SU5','SU6','SO10','SU6 x SU2') for k in c): continue
    s=A.W.Gen(A.FW.vb(z),12,A.W.engine('twelve')).spectrum()
    sc=s.out['s']; h=sc[1][:,6:].sum(1); P=sc[0][h>0]; P0=s.fermions()[0]; done=set()
    for nm,a,b,c_,hold,F in A.spots(s):
        if nm not in ('SU5','SU6','SO10','SU6 x SU2') or abs(A.classes(P0,a,b,c_)[0][1].sum())!=3: continue
        i=next(i for i in hold if np.abs(F[i]-a).sum(1).min()<1e-6)
        if i in done: continue
        done.add(i)
        S=simple(F[i])
        def reps(X):
            l=np.round(X@S.T).astype(int); l=l[(l>=0).all(1)&l.any(1)]
            order=np.abs(np.linalg.inv(np.round(S@S.T)))
            o=C()
            for w in l:
                dim=round(float(w@np.linalg.inv(np.round(S@S.T))@w),3)   # norm of the weight tells the representation
                o[dim,tuple(w.tolist())]+=1
            return o
        f,b_=reps(P0),reps(P)
        out=[]
        for nrm in sorted({k[0] for k in {**f,**b_}}):
            ks=sorted({k for k in {**f,**b_} if k[0]==nrm})
            out.append((nrm,tuple(sorted(((f[k],b_[k]) for k in ks),reverse=True))))
        n[A.NAME[len(F[i])],tuple(out)]+=1
print('block, by norm of the highest weight: (fermions, scalars) of one hand, of the other')
for k,v in sorted(n.items(),key=str): print(v,*k)
