"""Full admissible h census modulo cyclic fixed-lattice trace data, B46."""
import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from types import SimpleNamespace

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import (
    central,
    cyclic_restriction,
    extra_symmetries,
    gamma_map,
    setup,
    tau_for,
)
from opus_b46_even_inventory import fixed_window, shell
from opus_b46_wilson_odd_even import b46, fixed, zc

# (a in Opus's fixed basis, x in engine I basis, t_k, t_theta).
# All representatives have plane 0, coset 0, colour line 1.
A0=(0,0,1,0,0,1)
A1=(0,0,4,0,0,1)
REPRESENTATIVES=(
    (A0,(0,0,0,0,0,0),0,0),
    (A0,(0,0,0,0,0,1),0,0),
    (A0,(0,0,0,0,0,1),1,0),
    (A0,(0,0,0,1,0,0),0,0),
    (A0,(0,0,0,1,0,0),0,1),
    (A0,(0,0,0,1,0,1),0,0),
    (A0,(0,0,0,1,0,1),0,1),
    (A0,(0,0,0,1,0,1),1,0),
    (A0,(0,0,0,1,0,1),1,1),
    (A0,(1,0,0,0,0,0),0,0),
    (A0,(1,0,0,0,0,0),1,0),
    (A0,(1,0,0,1,0,0),0,0),
    (A0,(1,0,0,1,0,0),0,1),
    (A0,(1,0,0,1,0,0),1,0),
    (A0,(1,0,0,1,0,0),1,1),
    (A1,(0,0,0,0,0,0),0,0),
    (A1,(0,0,0,1,0,0),0,0),
    (A1,(0,0,0,1,0,0),0,1),
)


def ints(m):
    assert all(v.is_Integer for v in m)
    return np.array(m,dtype=np.int64)


@cache
def restrict(x):
    return ints(2*cyclic_restriction(x))


def rawkey(x,th6,kh6,col):
    u=np.r_[th6,kh6]
    return (x,tuple(int(v) for v in (u@restrict(x))%12),col)


def all_labels(all_windows=False):
    m,shifts,o,G,co,M,ib0,g1=setup(0)
    ib=o.I.basis
    gram=sp.Matrix(o.I.G)
    lines=b46.lines(o)
    inv=gram.inv()
    AA=np.array(zc.admissible_shifts(m),dtype=np.int64)
    g1n=ints(g1)
    ch=~np.all((AA@g1n)%6==0,axis=1)
    AA=AA[ch]
    assert len(AA)==13824
    # Match the 8 old chiral cosets by 6h·b modulo 6.
    cosets={tuple(int(v) for v in (np.array(a)@g1n)%6):i
            for i,(_,a) in enumerate(shifts)}
    cos=[cosets[tuple(int(v) for v in row)] for row in (AA@g1n)%6]
    assert Counter(cos)=={j:1728 for j in range(8)}
    ib0n=ints(ib0)
    ibg=ints(ib0*G*ib.T)
    lat=[fixed(o.A**2),fixed(co*sp.diag(m.element**5,m.theta**2)*M)]
    pr=[ints(2*inv*ib*G*lattice.T) for lattice in lat]
    family=[]
    for _,a in shifts:
        h=sp.Matrix([a])*ib0/6
        oo=SimpleNamespace(gram_l=o.gram_l,gram_r=o.gram_r,I=o.I,h=list(h))
        rv=b46.root_vectors(m,oo)
        rs={j:[] for j in range(3)}
        for q,v in rv.items():
            j=next(j for j,ln in enumerate(lines)
                   if all(q[z]==0 for z in range(6) if z not in ln))
            rs[j].append((sp.Matrix([q]),v[0]))
        nonab=[j for j in rs if rs[j]]
        assert len(nonab)==2
        qf=sp.Matrix.vstack(*[sp.Matrix([q])*g1.inv()*ib0*G*ib.T
                              for q in zc.g_sector_charges(m,a)])
        f=ints(3*qf)
        q0s=[j*h*G*ib.T for j in (2,5)]
        shells=[shell(q0,gram,lines,bd) for q0,bd in zip(q0s,(72,36),strict=True)]
        family.append((rs,nonab,f,shells))
    out=defaultdict(list)
    counts=Counter()
    sigcounts=Counter()
    for x in product(range(2),repeat=6):
        if sum(any(x[j] for j in ln) for ln in lines)>2:
            continue
        B=sp.Matrix([x])*ib
        a2=int((B*G*B.T)[0])//4
        par=[ints(B*G*lattice.T).ravel()%2 for lattice in lat]
        hmat=np.hstack((ib0n,3*ib0n))@restrict(x)
        vals,index,back,cnt=np.unique((AA@hmat)%12,axis=0,return_index=True,
                                      return_inverse=True,return_counts=True)
        assert len(set(cnt))==1 and sum(cnt)==13824
        sigcounts[len(vals)]+=1
        assert np.array_equal(np.array(cos),np.array(cos)[index][back])
        tau6=6*ints(tau_for(0,x)).ravel() if any(x) else np.zeros(28,dtype=np.int64)
        for ai,n in zip(index,cnt,strict=True):
            a=AA[ai]
            nc=cos[ai]
            rs,nonab,f,shells=family[nc]
            h6=a@ib0n
            q0s=[sp.Matrix([list(int(j*z) for z in a@ibg)])/6 for j in (2,5)]
            for col in nonab:
                if any(x[j] for j in lines[col]):
                    continue
                weak=next(j for j in nonab if j!=col)
                anti={tuple(v) for v in -f[:,list(lines[col])]}
                for root,rvv in rs[weak]:
                    if tuple(root)>tuple(-root) or (B*G*rvv.T)[0]%2:
                        continue
                    w=ints(6*inv*root.T).ravel()
                    for kt in ((0,1) if any(x) else (0,)):
                        nums=[]
                        for e,(q0,q,proj) in enumerate(zip(q0s,shells,pr,strict=True)):
                            qs=fixed_window(q,q0,np.array(x),a2,par[e],proj,e*kt)
                            v=[row for row in qs if row@w==0
                               and tuple(row[list(lines[col])]) in anti]
                            z=Counter(tuple(row[j] for j in range(6) if j not in lines[col])
                                      for row in v)
                            assert all(v==3 for v in z.values())
                            nums.append(len(z))
                        counts[tuple(nums)]+=int(n)
                        if not all_windows and nums!=[0,2]:
                            continue
                        for tt in ((0,1) if any(x) else (0,)):
                            th6=h6+tt*tau6
                            kh6=3*h6+kt*tau6
                            k=rawkey(x,th6,kh6,col)
                            out[k].append((nc,tuple(int(v) for v in a),col,x,kt,tt,int(n)))
    assert sigcounts=={32:28,64:9}
    assert counts=={(0,0):435456,(0,1):684288,(0,2):124416}
    assert len(out)==(1792 if all_windows else 288)
    print('h signatures per Wilson',sigcounts,flush=True)
    print('full h, Wilson windows before theta phase',counts,flush=True)
    print('cyclic keys',len(out),'weights',Counter(sum(x[-1] for x in v)
                                                             for v in out.values()),flush=True)
    return out


def orbits(keys):
    _,_,o,G,_,_,_,_=setup(0)
    W=central()
    gens=[]
    for block in (2,4):
        for w in W:
            blocks=[sp.eye(4)]*6
            blocks[block]=blocks[block+1]=w
            gens.append(gamma_map(0,0,sp.diag(*blocks)))
    gens+=extra_symmetries()
    gens.append(-sp.eye(28))
    lines=b46.lines(o)
    matrices=[]
    for R in gens:
        U=o.I.basis*R*G*o.I.basis.T*o.I.Ginv
        assert U*o.I.basis==o.I.basis*R
        cmap=[]
        for ln in lines:
            rows=U[list(ln),:]
            cmap.append(next(j for j,ll in enumerate(lines)
                             if all(rows[k,i]==0 for i in range(6) if i not in ll
                                    for k in range(2))))
        matrices.append((ints(R),ints(U),cmap))
    adj=defaultdict(set)
    _,_,_,_,_,_,ib0,_=setup(0)
    ib0n=ints(ib0)
    for k0,lbs in keys.items():
        nc,a,col,x,kt,tt,n=lbs[0]
        h6=np.array(a)@ib0n
        tau6=6*ints(tau_for(0,x)).ravel() if any(x) else np.zeros(28,dtype=np.int64)
        th6=h6+tt*tau6
        kh6=3*h6+kt*tau6
        for R,U,cmap in matrices:
            y=tuple(int(v) for v in (np.array(x)@U)%2)
            k1=rawkey(y,th6@R,kh6@R,cmap[col])
            if k1 in keys:
                adj[k0].add(k1)
                adj[k1].add(k0)
    todo=set(keys)
    cls=[]
    while todo:
        k0=next(iter(todo))
        stack=[k0]
        comp={k0}
        while stack:
            for k1 in adj[stack.pop()]:
                if k1 not in comp:
                    stack.append(k1)
                    comp.add(k1)
        todo-=comp
        cs=sorted(lb for k1 in comp for lb in keys[k1])
        cls.append((len(comp),cs))
    cls.sort(key=lambda c:c[1][0])
    print('full classes',len(cls),Counter(a for a,cs in cls),flush=True)
    for n,cs in cls:
        print('full representative',cs[0],'keys',n,'weight',sum(x[-1] for x in cs),flush=True)
    return cls


if __name__=='__main__':
    all_windows='--all' in sys.argv
    cls=orbits(all_labels(all_windows))
    assert len(cls)==(18 if all_windows else 2)
    reps=[]
    for _,cs in cls:
        nc,a,col,x,kt,tt,n=cs[0]
        assert nc==0 and col==1
        reps.append((a,x,kt,tt))
    assert tuple(reps)==(REPRESENTATIVES if all_windows else REPRESENTATIVES[7:9])
