"""Exact lattice/affine equivalences among B46 even Wilson window labels."""
from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product

import numpy as np
import opus_b46_even_inventory as inv
import sympy as sp
from opus_b46_wilson_odd_even import _int_row_reduce, a21, b46, fixed, setup

from strings4d import front_b39 as b39
from strings4d import front_b44 as b44

setup=cache(setup)
inv.setup=setup


def central():
    t=b39.perm_matrix(b39.TRIALITY)
    W=[sp.Matrix(w.tolist()) for w in b39.weyl_group('D',4) if np.array_equal(w@t,t@w)]
    assert len(W)==12
    return W


def plane_maps():
    W=central()
    F=[sp.Matrix.vstack(u,v) for u,v in b44.d4_planes()]
    mats=[]
    for f in F:
        ms=[]
        for i in range(2):
            b=F[0][:,4*i:4*i+4]
            c=f[:,4*i:4*i+4]
            vv=[w for w in W if b*w==c]
            assert len(vv)==1
            ms+=vv
        mat=sp.diag(*ms,sp.eye(16))
        assert F[0]*mat==f
        assert mat*b39.d4_element()==b39.d4_element()*mat
        mats.append(mat)
    return mats


def gamma_map(i,j,mat,right=None):
    m0,_,o0,G0,co0,_,_,_=setup(i)
    m1,_,o1,G1,co1,M1,_,_=setup(j)
    ambient=sp.diag(mat,sp.eye(6) if right is None else right)
    R=co0*ambient*M1
    assert R*co1==co0*ambient
    assert all(v.is_Integer for v in R) and abs(R.det())==1
    assert R*G1*R.T==G0
    assert R*o1.gram_l*R.T==o0.gram_l and R*o1.gram_r*R.T==o0.gram_r
    assert o0.A*R==R*o1.A
    k0=co0*sp.diag(m0.element**3,sp.eye(6))*m0.form*co0.T*G0.inv()
    k1=co1*sp.diag(m1.element**3,sp.eye(6))*M1
    assert k0*R==R*k1
    return R


def right_central():
    m,*_=setup(0)
    out=[]
    for kind,n,theta in (('A',2,m.theta[:2,:2]),('D',4,m.theta[2:,2:])):
        t=np.array(theta,dtype=np.int64)
        mats=[]
        for w in b39.weyl_group(kind,n):
            for d in b39.diagram_automorphisms(kind,n):
                a=w@b39.perm_matrix(d)
                if np.array_equal(a@t,t@a) and round(np.linalg.det(a))==1:
                    # Each right complex eigenplane retains orientation:
                    # the non-real eigenangles already force this, and
                    # proper determinant also fixes the -1 plane. Thus the
                    # spin lift, not just theta on vectors, is preserved.
                    z=sp.Matrix(a.tolist())
                    assert z.det()==1
                    mats.append(z)
        out.append(mats)
    return [sp.diag(a,b) for a,b in product(*out)]


def extra_symmetries():
    m,_,o,G,co,M,_,_=setup(0)
    F=sp.Matrix.vstack(m.ku,m.kw)
    W=central()
    right=right_central()
    out=[]
    # Diagonal Weyl action on the two fixed blocks may rotate F.
    b,c=F[:,:4],F[:,4:8]
    for w in W:
        f=b*w
        U=f*b.T*(b*b.T).inv()
        assert U*b==f
        z=next(z for z in W if c*z==U*c)
        mat=sp.diag(w,z,sp.eye(16))
        assert F*mat==U*F
        for r in right:
            R=co*sp.diag(mat,r)*M
            if all(v.is_Integer for v in R):
                out.append(gamma_map(0,0,mat,r))
                break
        else:
            print('no right lift for F action',U,flush=True)
    print('F stabilizer lifts',len(out),flush=True)
    # Diagram code automorphisms commuting with w. Only the induced
    # permutations of pairs matter for h/A, but test the glue explicitly.
    sig=b39.D4_SIGMA
    t=sp.Matrix(b39.perm_matrix(b39.TRIALITY).tolist())
    cy=b39.f37.cycles(sig)
    words=b39.GLUE['D4^6'][1]
    code=b39.code('D4^6')
    dc=[b39.class_permutation('D',4,tuple(int(np.argmax(np.array(t**j,dtype=int)[k]))
                                         for k in range(4))) for j in range(3)]
    good=[]
    seen=set()
    for perm in permutations(range(6)):
        if any(perm[sig[j]]!=sig[perm[j]] for j in range(6)):
            continue
        for ex in product(range(3),repeat=len(cy)):
            ep=[0]*6
            for cyc,j in zip(cy,ex,strict=True):
                for i in cyc:
                    ep[i]=j
            ok=True
            for wd in words:
                q=[0]*6
                for i in range(6):
                    q[perm[i]]=dc[ep[i]][wd[i]]
                if tuple(q) not in code:
                    ok=False
                    break
            if not ok:
                continue
            good.append((perm,tuple(ep)))
            if perm in seen:
                continue
            mat=sp.zeros(24)
            for i,j in enumerate(perm):
                mat[4*i:4*i+4,4*j:4*j+4]=t**ep[i]
            f=F*mat
            ww=[]
            for j in range(2):
                ww.append(next(w for w in W if f[:,4*j:4*j+4]*w==F[:,4*j:4*j+4]))
            mat=mat*sp.diag(*ww,sp.eye(16))
            assert F*mat==F
            assert mat*b39.d4_element()==b39.d4_element()*mat
            out.append(gamma_map(0,0,mat))
            seen.add(perm)
    print('commuting code choices',len(good),'permutations',len(seen),flush=True)
    return out


@cache
def affine_data(x):
    m,_,o,G,co,M,_,_=setup(0)
    B=sp.Matrix([x])*o.I.basis
    p=a21.wilson_basis(G,B/2,2)
    pi=p.inv()
    T=p*o.A*pi
    K=p*co*sp.diag(m.element**3,sp.eye(6))*M*pi
    assert all(v.is_Integer for v in T) and all(v.is_Integer for v in K)
    mm=(sp.eye(28)-T).row_join(sp.eye(28)-K)
    _,U,r=_int_row_reduce(mm.T.tolist())
    U=sp.Matrix(U)
    assert abs(U.det())==1
    N=U[r:,:].T
    assert mm*N==sp.zeros(28,N.cols)
    # N is primitive; its span is the integer annihilator of the
    # connected torus image of possible simultaneous conjugations.
    return pi,N


def lift_equivalence(x):
    """Homogeneous differences of compatible standard FK lifts."""
    m,_,o,G,co,M,_,_=setup(0)
    pi,N=affine_data(x)
    p=pi.inv()
    T=p*o.A*pi
    K=p*co*sp.diag(m.element**3,sp.eye(6))*M*pi
    eye=sp.eye(28)
    rows=[]
    for j in range(6):
        for e in range(2):
            if not (j or e):
                continue
            B=fixed(T**j*K**e)
            S=sum((T**u for u in range(j)),sp.zeros(28))
            rows.extend((B*S).row_join(e*B*T**j).tolist())
    rows.extend(sum((T**u for u in range(6)),sp.zeros(28)).row_join(sp.zeros(28)).tolist())
    rows.extend(sp.zeros(28).row_join(eye+K).tolist())
    rows.extend((eye-K).row_join(T-eye).tolist())
    ker=b46.nullspace_mod(rows,2)
    assert len(ker)==22
    # Difference character eta(p)=(-1)^(p*d) is translation
    # by G_A^-1*d/2. Test against the primitive annihilator.
    gi=(p*G*p.T).inv()
    shifts=sp.Matrix(ker)*sp.diag(gi,gi)/2
    phases=shifts*N
    assert all((2*v).is_Integer for v in phases)
    rank=phases.rows-len(b46.nullspace_mod((2*phases).T.tolist(),2))
    return len(ker),rank


@cache
def tau_for(i,x):
    _,_,o,G,_,_,_,_=setup(i)
    B=sp.Matrix([x])*o.I.basis
    left=b46.left_lattice(o)
    a=B*G*left.T
    for j in range(left.rows):
        if a[j]%2:
            return left.row(j)
    # A quantum character can always be represented by an old Gamma
    # vector; some shifts pair trivially on the pure-left sublattice.
    return next(sp.eye(28).row(j) for j in range(28) if (B*G)[j]%2)


@cache
def raw(i,coset,x,kt,tt):
    m,shifts,o,G,co,M,ib0,_=setup(i)
    h=sp.Matrix([shifts[coset][1]])*ib0/6
    B=sp.Matrix([x])*o.I.basis
    tau=tau_for(i,x)
    return B,h+tt*tau,3*h+kt*tau


@cache
def cyclic_restriction(x):
    m,_,o,G,co,M,_,_=setup(0)
    pi,_=affine_data(x)
    p=pi.inv()
    T=p*o.A*pi
    K=p*co*sp.diag(m.element**3,sp.eye(6))*M*pi
    cols=[]
    for j,e in product(range(6),range(2)):
        if j or e:
            L=fixed(T**j*K**e)*p
            D=G*L.T
            cols.append((j*D).col_join(e*D))
    return sp.Matrix.hstack(*cols)


def key(B,th,kh,R,col=None,spectral=False):
    _,_,o,G,_,_,_,_=setup(0)
    BR=B*R
    xr=BR*G*o.I.basis.T*o.I.Ginv
    assert xr*o.I.basis==BR and all(v.is_Integer for v in xr)
    x=tuple(int(v)%2 for v in xr)
    if spectral:
        phase=tuple(v%1 for v in (th*R).row_join(kh*R)*cyclic_restriction(x))
    else:
        pi,N=affine_data(x)
        u=(th*R*pi).row_join(kh*R*pi)
        phase=tuple(v%1 for v in u*N)
    return x,phase,col


def labels(i):
    cs=[]
    inv.window_scan(i,cs)
    assert len(cs)==48 and len(set(cs))==48
    return [(coset,col,x,kt,tt) for coset,col,x,kt in cs for tt in (0,1)]


def mapped_col(i,col,R):
    _,_,o,G,_,_,_,_=setup(i)
    _,_,o0,G0,_,_,_,_=setup(0)
    q=o.I.basis[list(b46.lines(o)[col]),:]*R
    cc=q*G0*o0.I.basis.T*o0.I.Ginv
    assert cc*o0.I.basis==q
    lines=b46.lines(o0)
    return next(j for j,ln in enumerate(lines) if all(cc[k,ix]==0 for k in range(2)
                                                      for ix in range(6) if ix not in ln))


def to_key(i,lb,R,spectral=False):
    coset,col,x,kt,tt=lb
    return key(*raw(i,coset,x,kt,tt),R,mapped_col(i,col,R),spectral)


def main():
    maps=plane_maps()
    keys=defaultdict(list)
    affine=defaultdict(list)
    Rplanes=[]
    for i,mat in enumerate(maps):
        R=sp.eye(28) if i==0 else gamma_map(i,0,mat.inv())
        Rplanes.append(R)
        kk=defaultdict(list)
        for lb in labels(i):
            kk[to_key(i,lb,R,True)].append((i,*lb))
            affine[to_key(i,lb,R,False)].append((i,*lb))
        print('plane',i,'keys',len(kk),'new',len(kk.keys()-keys.keys()),flush=True)
        for k0,lbs in kk.items():
            keys[k0]+=lbs
    assert len(affine)==len(keys)==240
    assert Counter(map(len,keys.values()))=={4:192,8:48}
    print('union affine keys',len(affine),Counter(map(len,affine.values())),flush=True)
    print('union cyclic restriction keys',len(keys),Counter(map(len,keys.values())),flush=True)
    for x in sorted({k0[0] for k0 in keys}):
        print('lift differences',x,lift_equivalence(x),flush=True)
    # Weyl symmetries on the two transposition pairs, preserving F pointwise.
    W=central()
    gen=[]
    for block in (2,4):
        for w in W:
            blocks=[sp.eye(4)]*6
            blocks[block]=blocks[block+1]=w
            gen.append(gamma_map(0,0,sp.diag(*blocks)))
    gen+=extra_symmetries()
    adj=defaultdict(set)
    for k0,lbs in keys.items():
        i,*lb=lbs[0]
        for R in gen:
            k1=to_key(i,lb,Rplanes[i]*R,True)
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
        cls.append(cs)
    cls.sort(key=lambda c:c[0])
    assert len(cls)==2 and Counter(map(len,cls))=={576:2}
    print('components',len(cls),Counter(map(len,cls)),flush=True)
    for c in cls:
        print('rep',c[0],'size',len(c),flush=True)


if __name__=='__main__':
    main()
