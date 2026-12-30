# ruff: noqa
# independent control: exact rational D-term FI, F to four fields from the stored table, all fields as equations
import json, numpy as np, mpmath as mp, os
from math import factorial
from collections import defaultdict
D=os.environ['CORE_DATA']; T=json.load(open(D+'/core_m61_w.json')); P=json.load(open(D+'/core_m61.json'))
mp.mp.dps=50; n=len(T['names']); x=[mp.mpc(0)]*n
for r,(a,b) in zip(P['raw'],P['log values']): x[r]=mp.exp(mp.mpc(a,b))
assert [T['names'][r] for r in P['raw']]==P['names']
unk=[t for t in T['unknown'] if sum(i not in P['raw'] for i in t)<2]; print('terms with 77 with at most one field off:',unk)
gr=[mp.mpc(0)]*n; cnt=defaultdict(list)
for tab,g in ((T['C3'],1),(T['lam'],mp.mpf('1.12'))):
  for t,c in tab:
    if abs(c)<1e-6: continue
    s=1
    for i in set(t): s*=factorial(t.count(i))
    for k in range(len(t)):      # derivative slot by slot
      r=t[:k]+t[k+1:]; w=mp.mpf(c)*g/s*mp.fprod(x[i] for i in r)
      if w!=0: gr[t[k]]+=w; cnt[t[k]].append((T['names'][t[k]],' '.join(T['names'][i] for i in r),round(c,6),mp.nstr(abs(w),4)))
print('eqs',len(cnt),'max |F| over 132 fields',mp.nstr(max(map(abs,gr)),3))
for i,v in cnt.items(): print(T['names'][i],i in P['raw'],sorted(set(v),key=lambda z:z[1]))
q=np.array(T['charge'],dtype=object); W=0
d=[mp.fsum(q[j][k]*abs(x[j])**2 for j in range(n))/432+mp.mpf(T['trace'][k])/T['U']/(48*mp.pi**2) for k in range(22)]
o=[mp.fsum(mp.mpf(z)*mp.conj(x[a])*x[b] for a,b,z in g) for g in T['generators']]
print('max D',mp.nstr(max(map(abs,d)),3),'roots',len(o),mp.nstr(max(map(abs,o)),3))
X=np.array([complex(v) for v in x]); m=[q[:,k].astype(float)/432*X for k in range(22)]
for g in T['generators']:
  A=np.zeros((n,n)); 
  for a,b,z in g: A[a,b]+=z
  m+=[A@X,A.T@X]
s=np.linalg.svd(np.array(m),compute_uv=False); print('generators listed',len(m),'rank of all charges',np.linalg.matrix_rank(q.astype(float)),'broken',(s>1e-9*s[0]).sum(),s[20:24]/s[0])
A=np.array(m); full=np.random.default_rng(0).normal(size=n); mm=[q[:,k].astype(float)/432*full for k in range(22)]
for g in T['generators']:
  B=np.zeros((n,n))
  for a,b,z in g: B[a,b]+=z
  mm+=[B@full,B.T@full]
print('hidden generators that act on neutral fields',np.linalg.matrix_rank(np.array(mm)))
