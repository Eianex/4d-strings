"""Find simultaneous enhanced gauge sections and test the original g² momenta."""

from pathlib import Path
from sys import argv

import numpy as np
from sympy import ZZ, Matrix, Rational, diag, eye, ilcm, zeros
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp

import strings4d
from strings4d.mixed_six_cusp import cusp_graph, quotient_rows, root_rows, saturate
from strings4d.mixed_six_cusp_glue import extension_order, integral_split, restriction
from strings4d.mixed_six_gauge_lift import (
    RootLiftTest,
    partition_roots,
    section_order_with_vector,
)
from strings4d.mixed_six_neutral import GRAM3, SHIFT3, shifted_shell


def cycle(perm,size):
    for i in range(len(perm)):
        orbit, j = [i], perm[i]
        while j != i:
            orbit.append(j)
            j = perm[j]
        if len(orbit) == size:
            return tuple(orbit)
    raise ValueError(size)


def main():
    if len(argv)!=2:
        raise SystemExit("Pass the peer src directory containing strings4d/")
    strings4d.__path__.append(str(Path(argv[1]).resolve()/"strings4d"))
    from strings4d.leech import ELEMENT_6A
    from strings4d.leech_plane import D4_BASIS
    from strings4d.z6ii_chirality import (
        _int_row_reduce,
        _reduced,
        invariant_basis,
        model,
        shift_cosets,
    )
    m=model(1728)
    G,g=m.gram,m.action_in_basis()
    graph=cusp_graph(cycle(ELEMENT_6A,2),cycle(ELEMENT_6A,6))*diag(eye(26),D4_BASIS.inv())
    inverse=m.form*m.coords.T*G.inv()
    plus,minus=graph*inverse,graph*diag(eye(24),-eye(6))*inverse
    L=saturate(plus)
    a=restriction(L,g)
    il=L.T*(L*L.T).inv()
    _,K=integral_split(G,Matrix.vstack(plus,minus))
    t,kgram=_reduced(K*G*K.T)
    K=t*K
    assert not root_rows(kgram)
    Q=quotient_rows(G,L)
    t,J=_reduced(Q*G*Q.T)
    Q=t*Q
    A=Q*g*G*Q.T*J.inv()
    q0=Q*G*K.T*kgram.inv()*K
    d=(q0-Q)*il
    assert q0*g==A*q0 and q0-Q==d*L
    lifts=RootLiftTest(a,A,d)
    factors=partition_roots(J,root_rows(J))
    assert tuple(map(len,factors))==(240,240)
    triples=[]
    e8=None
    for part in factors:
        good=tuple(r for r in part if lifts.liftable(Matrix([r])))
        rows=hermite_normal_form(Matrix(part).T).T
        ar=restriction(rows,A)
        qb=rows*Q
        c=(qb*g-ar*qb)*il
        order=extension_order(a,ar,c)
        if ar**3==eye(8):
            assert (len(good),order)==(48,2)
            pieces=partition_roots(J,good)
            assert tuple(map(len,pieces))==(24,24)
            all_good=hermite_normal_form(Matrix(good).T).T
            bg=restriction(all_good,A)
            qg=all_good*Q
            assert extension_order(a,bg,(qg*g-bg*qg)*il)==1
            for piece in pieces:
                rp=hermite_normal_form(Matrix(piece).T).T
                ap=restriction(rp,A)
                form=rp*J*rp.T
                assert form.det()==4
                assert all(x.is_integer for x in form.inv()*(ap-eye(4)))
            print("Order-3 E8: 48 liftable roots; D4 + D4 lift simultaneously.")
        else:
            assert (len(good),order)==(240,1)
            e8=(qb,ar,c)
            # Pure E8 factor: det'(1-g^i)/disc of the fixed sublattice.
            form=rows*J*rows.T
            for power in (1,2,3):
                rot=ar**power
                _,u,_=smith_normal_decomp((rot-eye(8)).applyfunc(int),domain=ZZ)
                dim=8-(rot-eye(8)).rank()
                fix=u[-dim:,:] if dim else zeros(0,8)
                char=(eye(8)-rot).charpoly().all_coeffs()
                # absolute product of nonzero eigenvalues, the last nonzero coefficient
                det_prime=abs(next(x for x in reversed(char) if x))
                triples.append(det_prime/abs((fix*form*fix.T).det()))
            print("Order-6 E8: all 240 lift simultaneously. Twisted D²:",triples)
    assert e8 is not None and triples == [1,1,4]
    qb,b,c=e8
    fixed,_=invariant_basis(m,1)
    g2,g2gram=invariant_basis(m,2)
    v=g2gram.inv()*g2
    raw=v[:,24:]
    den=ilcm(*[t.q for t in raw])
    _,u,r=_int_row_reduce(np.array((den*raw).tolist(),dtype=object))
    p=Matrix(u[r:])*v
    t,gram=_reduced(p*m.form*p.T)
    p=t*p
    assert 3*gram==Matrix(GRAM3)
    # All order-two momentum moves along L that belong to (Gamma^g^2)*.
    vminus=Matrix.vstack(*[z.T for z in (a.T+eye(6)).nullspace()])
    pairing=vminus*L*G*(g2*inverse).T
    dd=ilcm(1,*[z.q for z in pairing])
    dual_basis=hermite_normal_form((dd*pairing).applyfunc(int))/dd
    moves=dual_basis.inv()*vminus
    assert moves.rows==2 and all(x.is_integer for x in moves*L*G*(g2*inverse).T)
    outcomes={}
    for shift in shift_cosets(m).values():
        if not any(shift):
            continue
        coords=Matrix([shift])*fixed*m.form*p.T*gram.inv()/3
        residue=tuple(x%1 for x in coords)
        signs,=[s for s,z in SHIFT3.items() if tuple(Rational(i,3) for i in z)==residue]
        orders=[]
        for r,_ in shifted_shell(signs):
            momentum=Matrix([r])*p
            if momentum*m.form*graph.T != zeros(1,6):
                continue
            moving=(momentum-momentum*m.action())*inverse/2
            w=moving*G*qb.T*(qb*G*qb.T).inv()
            y=(moving-w*qb)*il
            assert w*qb+y*L==moving
            key=(tuple(w),tuple(y))
            if key not in outcomes:
                outcomes[key]=(section_order_with_vector(a,b,c,w,y),
                               section_order_with_vector(a,b,c,w,y,moves=moves))
            orders.append(outcomes[key])
        assert orders==[(2,2)]*6
    print("All 48 original protected g^2 momenta have an order-2 obstruction at the E8 enhancement.")  # noqa: E501


if __name__=="__main__":
    main()
