# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import sys, itertools, pickle
sys.path.insert(0,'tests')
from fractions import Fraction as F
import test_rigid_vi_three as vt
st,gi,L,ch=vt._data()
simple=[a for c in ch for a in c]
U=vt._nullspace([list(vt._qg(a)) for a in simple],22)
U=[tuple(u) for u in U]
basis=simple+U
# coordinates: solve q = sum x_k basis_k
import sympy as sp
Bm=sp.Matrix([[sp.Rational(x.numerator,x.denominator) for x in b] for b in basis]).T  # 22x22
Binv=Bm.inv()
def coords(q):
    v=Binv*sp.Matrix([sp.Rational(x.numerator,x.denominator) for x in q])
    return tuple(F(int(x.p),int(x.q)) for x in v)
C={q:coords(q) for q in st}
nr=len(simple)
# Gram on U part
GU=[[vt._ip(a,b) for b in U] for a in U]
print('GU',GU)
offs=[0]
for c in ch: offs.append(offs[-1]+len(c))
def dmaps():
    for p6 in itertools.permutations([1,2]):
        for p2 in itertools.permutations([3,4,5]):
            perm=[0,p6[0],p6[1],p2[0],p2[1],p2[2]]
            for flips in itertools.product([0,1],repeat=3):
                fl={0:flips[0],1:flips[1],2:flips[2]}
                # image index of simple root (f,i) -> (perm[f], i or n-1-i)
                m={}
                for f,c in enumerate(ch):
                    n=len(c)
                    for i in range(n):
                        j=(n-1-i) if fl.get(f,0) else i
                        m[offs[f]+i]=offs[perm[f]]+j
                yield (tuple(perm),flips),m
SGN=int(sys.argv[2])
byroot={}
for q,c in C.items(): byroot.setdefault(tuple(SGN*x for x in c[:nr]),[]).append(q)
qs=list(st)
# choose 3 states with independent U parts
sel=[]
for q in qs:
    cand=sel+[q]
    M=sp.Matrix([[sp.Rational(x.numerator,x.denominator) for x in C[s][nr:]] for s in cand])
    if M.rank()==len(cand): sel=cand
    if len(sel)==3: break
print('sel',[C[s][nr:] for s in sel])
found=[]
for key,m in dmaps():
    def rootimg(c):
        out=[F(0)]*nr
        for k in range(nr): out[m[k]]=c[k]
        return tuple(out)
    cands=[byroot.get(rootimg(C[s][:nr]),[]) for s in sel]
    
    for imgs in itertools.product(*cands):
        X=sp.Matrix([[sp.Rational(x.numerator,x.denominator) for x in C[s][nr:]] for s in sel])
        Yv=sp.Matrix([[sp.Rational(x.numerator,x.denominator) for x in C[t][nr:]] for t in imgs])
        R=X.inv()*Yv  # row vector b -> b R
        Rf=[[F(int(R[i,j].p),int(R[i,j].q)) for j in range(3)] for i in range(3)]
        def img(q):
            c=C[q]; b=c[nr:]
            bu=tuple(sum(b[i]*Rf[i][j] for i in range(3)) for j in range(3))
            return rootimg(c[:nr])+bu
        inv={tuple(SGN*x for x in c):q for q,c in C.items()}
        ok=True; mp={}
        for q in qs:
            t=inv.get(img(q))
            if t is None: ok=False;break
            mp[q]=t
        if ok:
            twist=all(st[q][0]==st[mp[q]][0] for q in qs)
            rmom=all(st[q][1]==st[mp[q]][1] for q in qs)
            found.append((key,Rf,twist,rmom))
            print('FOUND',key,Rf,'twist',twist,'R',rmom,flush=True)
pickle.dump(found,open(sys.argv[1],'wb'))
