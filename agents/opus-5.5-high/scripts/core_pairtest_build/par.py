# ruff: noqa
from collections import Counter
import json,os,numpy as np
from st import *
s=cached(); q=json.load(open(os.environ['CORE_DATA']+'/core_m62_quartic.json')); back={v:k for k,v in s.old.items()}; c=s.c
G=np.array(c.d['gram']); Q=np.array([c.q[c.name.index(n)] for n in back.values()],float)/432; N=list(back.values()); d=(c.q[c.name.index('102.0')]-c.q[c.name.index('104.0')])/432.
ch=dict(zip(N,np.round(Q@G@d).astype(int))); typ=dict(zip(c.name,c.type))
rr=lambda n:tuple(c.r[c.name.index(n)].tolist()); key={ (tuple(np.rint(c.q[c.name.index(n)]).astype(int)),rr(n)):n for n in N}; D432=np.rint(d*432).astype(int)
# partner of a field with charge +-2: same labels, charge moved by d
def mate(n):
    if abs(ch[n])!=2: return None
    z=np.rint(c.q[c.name.index(n)]).astype(int)-(1 if ch[n]>0 else -1)*D432; return key.get((tuple(z),rr(n)))
pairs=[(n,mate(n)) for n in N if ch[n]==2]; print('fields by charge along d',Counter(ch.values()),'pairs',len([p for p in pairs if p[1]]),'without partner',[p[0] for p in pairs if not p[1]],[n for n in N if ch[n]==-2 and not mate(n)])
print('neutral pairs',[p for p in pairs if p[1] and typ[p[0]]=='1'],'charged pairs',[(p,typ[p[0]]) for p in pairs if p[1] and typ[p[0]]!='1'])
W={}
for tab in ('C3','lambda'):
    for t,z in q[tab]:
        if all(i in back for i in t): W[tuple(sorted(back[i] for i in t))]=z
EXTRA='''90.1 17.0 23.0 102.0 109.0|.5;90.1 17.0 23.0 104.0 108.0|-.5;17.1 90.0 23.0 102.0 109.0|-.5;17.1 90.0 23.0 104.0 108.0|.5;47.0 10.3 56.0 108.0 117.0|-.5;47.0 10.3 56.0 109.0 116.0|.5;10.1 47.1 56.0 108.0 117.0|-.5;10.1 47.1 56.0 109.0 116.0|.5
129.0 28.1 41.0 62.0 102.0 117.0|-.137;129.0 28.1 41.0 62.0 104.0 116.0|.131;71.0 38.0 41.0 129.0 102.0 117.0|-.144;71.0 38.0 41.0 129.0 104.0 116.0|.139;101.0 74.1 88.0 91.0 102.0 109.0|-.495;101.0 74.1 88.0 91.0 104.0 108.0|.504
10.3 23.0 45.0 82.0 107.0 102.0 109.0|.5;10.3 23.0 45.0 82.0 107.0 104.0 108.0|-.497;49.0 10.3 52.1 56.0 75.0 108.0 117.0|.018;49.0 10.3 52.1 56.0 75.0 109.0 116.0|-.019;49.0 10.3 52.1 56.0 79.0 102.0 117.0|.107;49.0 10.3 52.1 56.0 79.0 104.0 116.0|-.107
25.1 42.0 72.0 75.0 102.0 109.0|-.095;25.1 42.0 72.0 75.0 104.0 108.0|-.094;25.1 42.0 72.0 79.0 102.0 104.0|.189;75.0 41.0 129.0 116.0 117.0|0;47.0 10.3 56.0 41.0 129.0 116.0 117.0|0'''
low=dict(W)
for x in EXTRA.replace('\n',';').split(';'): a,b=x.split('|'); W[tuple(sorted(a.split()))]=float(b)
P2={a:b for a,b in pairs if b}; P2|={b:a for a,b in P2.items()}
odd=lambda t:[a for a in t if abs(ch[a])==1]
var={}; rows=[]; skipped=0; lone=[]
for t,z in W.items():
    if not any(a in P2 for a in t): continue
    if any(abs(ch[a])==2 and a not in P2 for a in t): continue
    if sum(ch[a] for a in t if a in P2)!=0: skipped+=1; continue      # the rest carries charge: swapping all of them breaks the balance
    m=tuple(sorted(P2.get(a,a) for a in t)); w=W.get(m)
    if w is None: lone.append((t,z)); continue
    if m<t: continue
    rest=[a for a in t if a not in P2]
    if abs(z)<1e-6 and abs(w)<1e-6:
        if m==t: rows.append((rest+[ 'pair '+min(a,P2[a]) for a in t if a in P2],1,t))     # must be odd to vanish: test
        continue
    rows.append((rest+['pair '+min(a,P2[a]) for a in t if a in P2],0 if z*w>0 else 1,t)); assert abs(abs(z/w)-1)<.12,(t,z,w)
print('swapped couples',len(rows),'ratio +1',sum(r[1]==0 for r in rows),'ratio -1',sum(r[1]==1 for r in rows),'| charge of the rest not zero',skipped,'| partner product not in list',len(lone),lone[:4])
nm=sorted({a for r in rows for a in r[0]}); A=np.array([[r[0].count(a)%2 for a in nm]+[r[1]] for r in rows],dtype=np.uint8)
def rank(A):
    A=A.copy(); r=0
    for c_ in range(A.shape[1]):
        p=[i for i in range(r,len(A)) if A[i,c_]]
        if not p: continue
        A[[r,p[0]]]=A[[p[0],r]]
        for i in range(len(A)):
            if i!=r and A[i,c_]: A[i]^=A[r]
        r+=1
    return r
print('parities: unknowns',len(nm),'rank',rank(A[:,:-1]),'with signs',rank(A),'-> consistent' if rank(A)==rank(A[:,:-1]) else '-> CONTRADICTION','; tests beyond the unknowns',len(rows)-rank(A[:,:-1]))
L=[i for i,r in enumerate(rows) if len(r[2])<=4]; print('  using three and four fields only: rank',rank(A[L][:,:-1]),'of',len(L))
for i,r in enumerate(rows):
    if len(r[2])>4:
        k=rank(A[L][:,:-1]); X=np.vstack([A[L],A[i]]); fixed=rank(X[:,:-1])==k; print('  ',' '.join(r[2]),'ratio',-1 if r[1] else 1,'predicted by the shorter ones' if fixed and rank(X)==k else 'CONTRADICTS' if fixed else 'new unknown')
print('--- relations tested')
M=np.hstack([A[:,:-1],np.eye(len(A),dtype=np.uint8)]); r=0; k=A.shape[1]-1
for c_ in range(k):
    p=[i for i in range(r,len(M)) if M[i,c_]]
    if not p: continue
    M[[r,p[0]]]=M[[p[0],r]]
    for i in range(len(M)):
        if i!=r and M[i,c_]: M[i]^=M[r]
    r+=1
for v in M[r:]:
    I=[i for i in range(len(A)) if v[k+i]]; print(len(I),'sign product',(-1)**sum(rows[i][1] for i in I),' || '.join(' '.join(rows[i][2])+(' -' if rows[i][1] else ' +') for i in I))
