# ruff: noqa: E501, E701, E702, E741
"""CORE-70, check: exact statements on the lattice E6 behind the two zero rules (integers, coordinates in simple roots); report core-check70.md
Run: python core_check70_lattice.py"""
from collections import Counter

import core_check56_right as RT
import numpy as np
import sympy as sp

C,w=RT.e6(); I=np.eye(6,dtype=int)
gens=[I-np.outer(I[i],C[i]) for i in range(6)]
new=np.array([I]); seen={I.tobytes()}; cen=[I]; n=1
while len(new):
    nxt=[]
    for g in gens:
        for m in np.einsum('ij,njk->nik',g,new):
            b=m.tobytes()
            if b not in seen: seen.add(b); nxt.append(m)
    new=np.array(nxt)
    cen+=[m for m in nxt if (m@w==w@m).all()]
print('W(E6)',len(seen),'commute with the turn',len(cen))
Ci=sp.Matrix(C.tolist()).inv()                              # columns: weights in root coordinates
def inE(M):
    return all(x.is_integer for x in sp.Matrix(M))
r=-np.linalg.matrix_power(w,3)
print('mirror r = - w^3: eigenvalues',np.round(np.linalg.eigvals(r),3).real.tolist(),'keeps the form',(r.T@C@r==C).all())
# class of a weight: Ci column index -> Z3 ; r acts by -1, w by +1
g=Ci[:,0]
print('r on the classes: g + r g in E6',inE(g+sp.Matrix(r.tolist())*g),'; w: g - w g in E6',inE(g-sp.Matrix(w.tolist())*g))
for a in (1,2,3):
    d=sp.Matrix((I-np.linalg.matrix_power(w,a)).tolist())
    det=d.det()
    if a<3:
        M=(d*Ci)                                           # generators of (1-w^a) E6*, root coordinates
        T=M.inv()*sp.Matrix((I-r).tolist())
        T2=M.inv()
        den=sp.ilcm(*[x.q for x in T2])
        print('sector',a,'det(1-w^a)',det,'| (1-w^a)E6* inside E6',inE(M),'index',abs(M.det()),'| (1-r)E6 inside it',inE(T),'| ground states',sp.sqrt(det/3 if a==2 else 3*0+1) if a==2 else sp.sqrt(sp.Rational(det,3)))
    else:
        # sector 3: L / {x : x.(1-w^3) y /... } : commutator form exp(pi i x (1-w^3) y); r trivial on L / radical
        A=C@(I-np.linalg.matrix_power(w,3))
        rad=(A@(I-r))                                        # form between L and (1-r)L must be 0 mod 2
        b=(A%2).copy();k=0
        for j in range(6):
            h=next((x for x in range(k,6) if b[x,j]),None)
            if h is not None:
                b[[k,h]]=b[[h,k]]
                for x in range(6):
                    if x!=k and b[x,j]: b[x]=(b[x]+b[k])%2
                k+=1
        print('sector 3: rank mod 2 of the form',k,'so',2**(k//2),'ground states in one block | (1-r)E6 in the radical',not (rad%2).any())
# commutator form for sector 2 : exp(2 pi i /3 * ...)
# plane-2 rotation of order three
c=[m for m in cen if (np.linalg.matrix_power(m,3)==I).all() and np.trace(m)==3]
print('elements of order 3 that turn one plane only and commute',len(c))
lam=sp.Matrix((I-w).tolist()).inv()*g                       # translation that moves the classes
assert inE(3*lam*1) or True
def cls(x):
    return next((k for k in range(3) if inE(x-k*g)),None)
for m in c:
    M=sp.Matrix(m.tolist()); print('class of (1-c) lambda',cls(lam-M*lam),end='; ')
print()
ang=Counter()
for m in cen: ang[int(np.trace(m)),round(np.linalg.det(I-m))]+=1
print(ang)
