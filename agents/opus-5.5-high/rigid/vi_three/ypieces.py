# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, sys, time, pickle
from embs import EMBS
import survey as sv
from collections import Counter
name=sys.argv[1]; lim=int(sys.argv[2]); shapes=[tuple(int(x) for x in s.split(',')) for s in sys.argv[3:]]
e=vi.Emb(EMBS[name])
full=dict(sv.TARGET)
sv.TARGET.clear(); sv.TARGET.update({k:v for k,v in full.items() if k[0] in shapes})
K=list(e.H)+[list(e.col[0]),list(e.col[1])]+[list(x) for x in e.wk]
st=vi.data()['states']
Q={q:vi.QG(q) for q in st}
P=Counter(); rep={}
for q in st:
    h=e.hw(q)
    c=tuple(sv.dot(Q[q],x) for x in K); P[c]+=1; rep.setdefault(c,q)
S=Counter()
for c,n in P.items(): S[c]+=n; S[vi.neg(c)]-=n
S={c:n for c,n in S.items() if n}
for c in S:
    if c not in rep: rep[c]=('neg',rep[vi.neg(c)])
def shape(c):
    rp=rep[c]; q=Q[rp[1]] if isinstance(rp,tuple) and rp and rp[0]=='neg' else Q[rp]
    s=1 if not(isinstance(rp,tuple) and rp and rp[0]=='neg') else -1
    g=tuple(s*x for x in q)
    return (int(sv.dot(g,e.col[0])),int(sv.dot(g,e.col[1])),int(sum(sv.dot(g,w) for w in e.wk)))
S={c:n for c,n in S.items() if shape(c) in shapes or tuple(-x for x in shape(c)) in shapes}
d=dict(QG=Q,RG={r:vi.QG(r) for r in e.col+e.wk})
t0=time.time()
sols,status=sv.hypercharge_search(d,dict(K=K,S=S,rep=rep),tuple(e.col),list(e.wk),limit=lim)
print(name,shapes,'pieces',len(sols),status,round(time.time()-t0,1),flush=True)
pickle.dump(dict(sols=sols,K=K,shapes=shapes),open(vi.os.path.dirname(vi.CACHE)+f'/pieces_{name}.pkl','wb'))
