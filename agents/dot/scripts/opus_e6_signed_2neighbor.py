"""Actual 2-neighbours of the signed Golay Narain model, N=0.

Input seed is the first chiral frame of opus_e6_orbit0_signed_golay.py,
previously derived from the exact Golay glue of the R5031 bulk ray.
Recompute frame and lattice identities, then the 15 invariant mod2
characters, fixed-shift spectra, full relaxed affine shift quotient,
primitive tachyon shell, exact commuting Weyl orbits and SM cocharacter.

Run from the repo with PYTHONPATH=src:agents/dot/scripts (and the pinned
High script path if that module is needed by existing imports).
`--fixed` checks all 15; `--scan 0011` and `--scan 0110` perform complete
marked C/W scans; `--witness` checks the explicit 0110 class 13.
No external pickle inputs. Orbit coordinates depend on the deterministic
integer row reductions, not on randomly sampled shifts.
"""
import argparse,collections,itertools,json
from pathlib import Path
from fractions import Fraction as Fr
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from strings4d import front_a3 as fa
from strings4d.leech import lll_gram,short_vectors_exact
from opus_e6_orbit0_plane3_bulk import kernel
from opus_e6_orbit0_plane3_golay_bridge import row_basis
from opus_e6_signed_nonsusy_color import frame,torus
from opus_e6_orbit0_signed_golay import verify_level,gravitini
from opus_two_codes_ternary_cycle import lifts
from opus_e6_repetition_embeddings import decomp
from opus_e6_repetition_hypercharge import multiplets,signed_index
from opus_e6_mixed_hypercharge import affine_forms,VALUES
from opus_e6_signed_nonsusy_scan import cochar

phL=[Fr(1,2)]*4;phR=[Fr(1,6),Fr(1,3),Fr(1,6)];vv=[Fr(0),Fr(1,6),Fr(1,3),Fr(7,6)]

def origin():
    z=json.loads((Path(__file__).parent.parent/'data/opus_e6_signed_2neighbor_seed.json').read_text())
    def mat(k):return sp.Matrix([[sp.Rational(x) for x in r] for r in z[k]])
    gl,gr,g,s,S=(mat(k) for k in ('gl','gr','g','original_shift','S'))
    data=frame(('chiral',gl,gr,g,2*s,{2:324,sp.Rational(2,3):3}))
    assert data[3]==S
    GL,GR,A,_,_,_=torus(data);h=mat('h_reference');verify_level(orb(GL,GR,A,h))
    return GL,GR,A,h,S

def orb(GL,GR,A,h):return fa.Orbifold(6,GL,GR,A,list(map(Fr,h)),phL,phR,vv)

def neighbour(seed,name):
    GL,GR,A,h,S=seed;g=A[:24,:24];G=(GL-GR)[:24,:24]
    a,b,c,d=map(int,name);r=a*(S.row(0)+S.row(2))+b*S.row(8)+c*S.row(10)+d*S.row(12)
    assert r*g==r and all(x.q==1 for x in r)
    n=(r*G*r.T)[0];assert n%4==0
    z=r*G;j=next(i for i in range(24) if z[i]%2);T=sp.eye(24)
    for i in range(24):
        if i!=j:T[i,j]=-(int(z[i])%2)
    T[j,j]=2
    B=row_basis(sp.Matrix.vstack(T,r/2+sp.eye(24).row(j)*((-int(n/4))%2)))
    M=B*G*B.T;assert abs(M.det())==1 and all(x%2==0 for x in M.diagonal())
    BB=sp.diag(B,sp.eye(4));gl=BB*GL*BB.T;gr=BB*GR*BB.T;ga=BB*A*BB.inv();hh=h*BB.inv()
    assert all(x.q==1 for x in ga);lifts(gl-gr,ga,sp.eye(28))
    R=(S[4:8,:]*B.inv()).row_join(sp.zeros(4,4));assert all(x.q==1 for x in R) and R*ga==R
    return gl,gr,ga,hh,R,B

def check_equivalence(seed):
    z=json.loads((Path(__file__).parent.parent/'data/opus_e6_signed_2neighbor_seed.json').read_text())
    T=sp.diag(sp.Matrix([[sp.Rational(x) for x in r] for r in z['equiv_0011_to_0101']]),sp.eye(4))
    L,R,A,h,U,B=neighbour(seed,'0011');L1,R1,A1,h1,U1,B1=neighbour(seed,'0101')
    assert all(x.q==1 for x in T) and abs(T.det())==1 and T*L1*T.T==L and T*R1*T.T==R and A*T==T*A1
    assert sp.Matrix.vstack(U[:2,:]*T,U1[:2,:]).rank()==2 and sp.Matrix.vstack(U[2:,:]*T,U1[2:,:]).rank()==2
    print('0011/0101 integral equivariant marked C/W isometry',flush=True)

def groups(o,R):
    SI=R*(o.gram_l-o.gram_r)*o.I.basis.T*sp.Matrix(o.I.G.tolist()).inv()
    return [(2,1,SI[2:4,:]),(2,1,SI[:2,:])]

def index(S,gs):
    M=sp.Matrix.vstack(gs[0][2],gs[1][2][:1,:]);W=collections.Counter()
    for q,n in fa.weyl_fermions(S).items():
        z=M*sp.Matrix(q);assert all(x.q==1 for x in z);W[tuple(map(int,z))]+=n
    r=decomp(W);return {p:r[p]-r[p[1],p[0],p[2]] for p in set(r)|{(b,a,c) for a,b,c in r} if p[0]>p[1] and r[p]!=r[p[1],p[0],p[2]]}

def root_profile(GL,GR):
    L=kernel(GR);Q=L*GL*L.T;V,_=lll_gram(Q.tolist());L=sp.Matrix(V)*L;Q=L*GL*L.T
    rs=[sp.Matrix([u])*L for u in short_vectors_exact(Q.tolist(),2) if any(u)]
    R=sp.Matrix.vstack(*rs);M=R*GL*R.T;left=set(range(len(rs)));out=[]
    while left:
        todo=[left.pop()];H=set(todo)
        while todo:
            i=todo.pop();S={j for j in left if M[i,j]};left-=S;H|=S;todo.extend(S)
        out.append((len(H),R[sorted(H),:].rank()))
    return sorted(out)

def fixed(seed):
    ct=collections.Counter()
    for bits in itertools.product((0,1),repeat=4):
        if not any(bits):continue
        name=''.join(map(str,bits));GL,GR,A,h,R,B=neighbour(seed,name);o=orb(GL,GR,A,h)
        verify_level(o);de=o.closure_defect();assert de<1e-8
        t=fa.tachyons(o);ct['tach' if t else 'free']+=1
        if t:print(name,'tach',t,flush=True);continue
        S=fa.spectrum(o);print(name,'no tach',index(S,groups(o,R)),tuple(sum(st.values()) for st in S.values()),'roots',root_profile(GL[:24,:24],GR[:24,:24]),flush=True)
    assert ct=={'free':9,'tach':6};return ct

def quotient(GL,GR,A,R):
    G=GL-GR;F=kernel(A-sp.eye(28));f=F*G*F.T;assert F.rows==14
    mat=F*G*R.T;K=kernel(sp.Matrix.vstack(mat,-6*sp.eye(4)))[:,:14]
    assert K.rows==14 and all(x%6==0 for x in K*mat)
    H0=6*f.inv()*K.inv();assert all(x.q==1 for x in H0)
    H=hermite_normal_form(H0.T.applyfunc(int)).T
    return F,f,K,H

def reducer(H):
    HH=np.array(H.tolist(),dtype=np.int64);rad=np.array([int(H[i,i]) for i in range(14)],dtype=np.int64);mult=np.cumprod(np.r_[1,rad[:-1]])
    def red(T):
        T=T.copy()
        for i in reversed(range(14)):T-=(T[:,i]//HH[i,i])[:,None]*HH[i]
        return T
    def ids(T):return np.sum(T*mult,axis=1)
    return rad,mult,red,ids

def tach_shell(GL,GR,A,R):
    F,f,K,H=quotient(GL,GR,A,R);rad,mult,red,ids=reducer(H)
    assert f.det()==48 and abs(K.det())==1296 and H.det()==1259712
    ix=np.arange(int(H.det()),dtype=np.int64);T=ix[:,None]//mult%rad;Q=K*f*K.T;QQ=np.array(Q.tolist(),dtype=np.int64)
    ad=np.sum((T@QQ)*T,axis=1)%12==0;assert sum(ad)==236196
    # 6p in K, p^2=2/3 is the only possible primitive NS tachyon
    # (other twisted powers are right supersymmetric). Standard lift and
    # T closure imply every level-matched primitive ground state survives.
    V,_=lll_gram(Q.tolist());V=sp.Matrix(V);Q1=V*Q*V.T;shell=short_vectors_exact(Q1.tolist(),24)
    U=np.array(shell,dtype=np.int64);Q1n=np.array(Q1.tolist(),dtype=np.int64);U=U[np.sum((U@Q1n)*U,axis=1)==24]
    Z=U@np.array(V.tolist(),dtype=np.int64);ii=ids(red(Z));assert np.all(ad[ii])
    tach=np.zeros(len(ix),dtype=np.int32);np.add.at(tach,ii,1);free=T[ad&(tach==0)]
    print('fixed det',f.det(),'K index',abs(K.det()),'classes',H.det(),'levels',sum(ad),'shell',len(shell),len(U),'hist',collections.Counter(map(int,tach[ad])),'free',len(free),flush=True)
    return F,f,K,H,free

def orbits(GL,GR,A,R,F,f,K,H,free):
    G=GL-GR;L=kernel(GR);lg=L*GL*L.T;V,_=lll_gram(lg.tolist());L=sp.Matrix(V)*L;lg=L*GL*L.T
    roots=[sp.Matrix([u])*L for u in short_vectors_exact(lg.tolist(),2) if any(u)]
    B1=R[:2,:];B2=R[2:,:];P1=G*B1.T*(B1*G*B1.T).inv()*B1;P2=G*B2.T*(B2*G*B2.T).inv()*B2
    I=sp.eye(28);acts={}
    for r in roots:
        t=r*A
        if (r*G*t.T)[0] in (2,-2):T=I-G*r.T*r
        elif (r*G*t.T)[0]==0:T=(I-G*r.T*r)*(I-G*t.T*t)
        else:continue
        if T*A!=A*T or B1*T*P1!=B1*T or B2*T*P2!=B2*T:continue
        M=F*T*G*F.T*f.inv();assert M*F==F*T
        C=K*M*K.inv();assert all(x.q==1 for x in C)
        if C!=sp.eye(14):acts[tuple(C)]=np.array(C.tolist(),dtype=np.int64)
    rad,mult,red,ids=reducer(H);ix=ids(free);D={int(x):i for i,x in enumerate(ix)};edges=[]
    for T in acts.values():
        dst=ids(red(free@T));assert all(int(x) in D for x in dst);edges.append(np.array([D[int(x)] for x in dst],dtype=np.int64))
    un=set(range(len(free)));reps=[]
    while un:
        i=min(un);un.remove(i);todo=[i];oo=[i]
        while todo:
            j=todo.pop()
            for a in edges:
                q=int(a[j])
                if q in un:un.remove(q);todo.append(q);oo.append(q)
        reps.append((free[i],len(oo)))
    print('commuting generators',len(acts),'orbits',len(reps),'sizes',collections.Counter(n for t,n in reps),flush=True);return reps

MODEL=None;O=None
def init(data):
    global MODEL,O
    MODEL=data;O=None

def job(args):
    global O
    GL,GR,A,R,F,K=MODEL;idx,t,n=args;h=sp.Matrix([list(map(int,t))])*K*F/6
    if O is None:O=orb(GL,GR,A,h)
    else:O.h=list(map(Fr,h));O._z={}
    verify_level(O);spec=fa.spectrum(O);gs=groups(O,R);xx=index(spec,gs);want={(1,0,1):3,(1,0,0):-6}
    print(idx,'class',n,'net',xx,'counts',tuple(sum(st.values()) for st in spec.values()),flush=True)
    if xx==want:C={0:-1}
    elif xx=={p:-n for p,n in want.items()}:C={0:1}
    else:return idx,n,xx,'not SM',None,[]
    W={1:1};gross=sum(nn for st in spec.values() for (q,r,p),nn in st.items() if r[0]==-Fr(1,2))
    N,L,OO=multiplets((idx,spec,O.I.G,O.I.basis),gs,C,W,gross,True);I=signed_index(OO);af=affine_forms(I,N.cols,return_map=True)
    if af is None:return idx,n,xx,'linear fail',None,[]
    cs,v0,D=af;tag,ky,ys=cochar(C,W,gs,N,L,I,v0,D,1,h,O)
    print('HYPER result',idx,tag,ky,len(ys),flush=True);return idx,n,xx,tag,ky,ys

def scan(seed,name):
    GL,GR,A,h,R,B=neighbour(seed,name);F,f,K,H,free=tach_shell(GL,GR,A,R);reps=orbits(GL,GR,A,R,F,f,K,H,free)
    assert (len(free),len(reps))==((40543,62) if name=='0110' else (28033,265))
    with ProcessPoolExecutor(max_workers=4,initializer=init,initargs=((GL,GR,A,R,F,K),)) as ex:
        res=list(ex.map(job,[(i,*r) for i,r in enumerate(reps)],chunksize=1))
    hist=collections.Counter(abs(x[2].get((1,0,1),0)) for x in res);weighted=collections.Counter()
    for x in res:weighted[abs(x[2].get((1,0,1),0))]+=x[1]
    print('TOTAL',hist,weighted,collections.Counter(x[3] for x in res),flush=True)
    if name=='0110':assert hist=={0:18,1:12,2:22,3:2,4:8} and [(x[0],x[4],len(x[5])) for x in res if x[5]]==[(13,sp.Rational(17,3),6),(43,sp.Rational(17,3),6)]
    else:assert hist=={0:143,1:92,2:22,4:8}
    return res

def witness(seed):
    GL,GR,A,_,R,_=neighbour(seed,'0110');F,f,K,H=quotient(GL,GR,A,R);t=sp.Matrix([[1,3,4,0,0,0,0,2,0,0,0,0,0,0]]);h=t*K*F/6
    o=orb(GL,GR,A,h);verify_level(o);assert o.closure_defect()<1e-8 and gravitini(o)==(0,)*6 and fa.tachyons(o)==0
    S=fa.spectrum(o);gs=groups(o,R);assert index(S,gs)=={(1,0,1):-3,(1,0,0):6}
    gross=sum(nn for st in S.values() for (q,r,p),nn in st.items() if r[0]==-Fr(1,2));assert gross==416
    C={0:1};W={1:1};N,L,O0=multiplets((13,S,o.I.G,o.I.basis),gs,C,W,gross,True);I=signed_index(O0);cs,v0,D=affine_forms(I,N.cols,return_map=True)
    tag,ky,ys=cochar(C,W,gs,N,L,I,v0,D,1,h,o);assert tag=='SM integral' and ky==sp.Rational(17,3) and len(ys)==6
    GG=sp.Matrix(o.I.G.tolist());cub,lin=fa.anomaly_tensors(fa.weyl_fermions(S));assert all(12*v==lin[i]*GG[j,k]+lin[j]*GG[i,k]+lin[k]*GG[i,j] for (i,j,k),v in cub.items())
    b=fa.gauge_bosons(S);assert sum(sum(st.values()) for st in b.values())==56
    assert tuple(sum(st.values()) for st in S.values())==(332,204,378,296,378,204)
    for y in ys:
        assert (y.T*sp.Matrix([lin[i] for i in range(14)]))[0]==0
        yy=N.gauss_jordan_solve(y)[0];c=y+gs[0][2][0,:].T/3+2*gs[0][2][1,:].T/3+gs[1][2][0,:].T/2
        assert all(x.q==1 for x in c) and (h*(GL-GR)*o.I.basis.T*c)[0].q==1
        print('Y',list(y),'kY',ky,'SM rep multisets',{rep:dict(collections.Counter({z:sum(n for q,n in rs.items() if (sp.Matrix([q])*yy)[0]==z) for z in {(sp.Matrix([q])*yy)[0] for q in rs}})) for rep,rs in O0.items()},flush=True)
    print('0110 physical N0 witness: 416 Weyl, 56 vector, no tach/gravitini, GS anomaly universal, six integral minimal Y in this class',flush=True)
    return o,S,gs,ys

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--fixed',action='store_true');p.add_argument('--scan',choices=['0011','0101','0110']);p.add_argument('--witness',action='store_true');args=p.parse_args();seed=origin();check_equivalence(seed)
    if args.fixed:fixed(seed)
    if args.scan:scan(seed,args.scan)
    if args.witness:witness(seed)
