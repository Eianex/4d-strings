# ruff: noqa
"""build-readall: what the first group of string (327,48,496,32,43) = N81 leaves (needs who.pkl of build_readall.py in RA)"""
# what the first group of string (327,48,496,32,43) leaves: forces, net content without the lock
import numpy as np
import build_readall as A, pickle
z=(327,48,496,32,43); s,Q,m,comp=A.rule(z)
on=Q.p[[161,166,170]]; print('sum',np.abs(on.sum(0)).max().round(6))
print('feel',[(a,w,[int(np.abs(r@p).max()>1e-6) for p in on]) for a,r,w in s.G])
left=s.roots[np.abs(s.roots@on.T).max(1)<1e-6]; print('forces left',[A.NAME[len(c)] for c in A.comps(left)],'rank of the group',np.linalg.matrix_rank(on,1e-6))
w=[w for w in pickle.load(open('ra/who.pkl','rb')).values() if w['z']==z][0]['x']
ev=np.vstack([s.out['f'][0],s.out['s'][0]]); l=np.round(ev@np.array([w['a'],w['b'],w['c']]).T); x=ev@w['Y']+(l[:,0]+2*l[:,1])/3+l[:,2]/2
od=ev[np.abs(x-np.round(x))>1e-4]; L=np.array([c for c in A.comps(left) if len(c)>6][0]) if any(len(c)>6 for c in A.comps(left)) else left
print('fractional',len(od),'that feel the largest hidden force left',int((np.abs(od@L.T).max(1)>1e-6).sum()))
odd=np.flatnonzero(Q.hand==0); K=np.array([Q.contact(int(i),[161,166,170]).sum()/3 for i in odd]); q=np.abs(Q.p[odd]@np.array([w['a'],w['b'],w['c'],w['Y']]).T).max(1)>1e-6
print('odd scalars along the group: slope per phi^2, neutral',sorted(A.C(np.round(K[~q],2).tolist()).items()),'ours',sorted(A.C(np.round(K[q],2).tolist()).items()))
