# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/rep.py').read())
import time
from scipy.optimize import milp, LinearConstraint, Bounds
w=[1,-1,1,-1,1,-1,0]
weakroots=[chains[0][0],chains[0][2],chains[0][4]]
colf=int(sys.argv[1]); files=sys.argv[2:]
eff,H,Lc,hw,tc=analyse_target(colf,{0:w},weakroots,'target')
mt={k:(fields[mults[k][0]][1],fields[mults[k][0]][2]) for k in range(len(mults))}
colr=(chains[colf][0],chains[colf][1])
exec(open('agents/opus-5.5-high/rigid/three_families/anafun.py').read())
IV=[invariant_vectors(k,mu,colf,tc,hw)[0] for k,mu,s in eff]
Af=np.array([[float(x) for x in mu] for k,mu,s in eff]).T
bf=-np.array([float(x) for x in Lc])
def pointed(sup):
    A=Af[:,sup]
    res=linprog(np.zeros(len(sup)),A_eq=np.vstack([A,np.ones((1,len(sup)))]),b_eq=np.r_[np.zeros(A.shape[0]),1],bounds=[(0,None)]*len(sup),method='highs')
    return res.status!=0
def exact_point(sup):
    """an exact positive rational solution: Chebyshev-like centre then exact projection"""
    A=Af[:,sup]; k=len(sup)
    # maximise t s.t. A w = b, w >= t
    c=np.r_[np.zeros(k),-1]
    Aeq=np.hstack([A,np.zeros((A.shape[0],1))])
    Aub=np.hstack([-np.eye(k),np.ones((k,1))])
    res=linprog(c,A_ub=Aub,b_ub=np.zeros(k),A_eq=Aeq,b_eq=bf,bounds=[(0,None)]*k+[(0,1e6)],method='highs')
    if res.status!=0 or res.x[-1]<=1e-9: return None
    wr=[F(x).limit_denominator(1000) for x in res.x[:k]]
    B=[[eff[i][1][j] for i in sup] for j in range(len(H))]
    # exact projection onto affine space B w = -Lc : w = wr + B^T y, (B B^T) y = -Lc - B wr ; use row-reduced independent rows
    R,piv=sv.rref([list(row) for row in B],k)
    Bi=R  # independent rows spanning same row space
    # transform target: need same equations; solve via least norm on original consistent system
    rhs=[-Lc[j]-sum(B[j][i]*wr[i] for i in range(k)) for j in range(len(H))]
    aug,p2=sv.rref([list(B[j])+[rhs[j]] for j in range(len(H))],k+1)
    if k in p2: return None
    # least-norm: y solves (Br Br^T) y = rhs_r with Br = aug rows
    Br=[r[:k] for r in aug]; rr=[r[k] for r in aug]
    M=[[sum(a*b_ for a,b_ in zip(x,y)) for y in Br] for x in Br]
    yv=sv.solve(M,rr)
    wex=[wr[i]+sum(yv[t]*Br[t][i] for t in range(len(Br))) for i in range(k)]
    assert all(sum(B[j][i]*wex[i] for i in range(k))==-Lc[j] for j in range(len(H)))
    return wex if all(x>0 for x in wex) else None
def ftest(sup,maxdeg=12):
    """lowest-degree candidate psi*prod phi^n (n>=0 integer, sum n>=2), Z6; cubic H rule handled by exhaustive check"""
    A=Af[:,sup]; k=len(sup); tw=[mt[eff[i][0]][0] for i in sup]
    best=99; why=None
    for j,(m,mu,s) in enumerate(eff):
        tgt=-np.array([float(x) for x in mu])
        # exhaustive cubic
        for a in range(k):
            for b_ in range(a,k):
                n=[0]*k; n[a]+=1; n[b_]+=1
                if all(sum(eff[sup[i]][1][c]*n[i] for i in range(k))==-mu[c] for c in range(len(H))):
                    if (mt[m][0]+sum(n[i]*tw[i] for i in range(k)))%6: continue
                    rs=[mt[m][1][x]+sum(n[i]*mt[eff[sup[i]][0]][1][x] for i in range(k)) for x in range(3)]
                    if rs==[1,1,1] and 3<best: best,why=3,(j,n)
        # degree >= 4 by MILP: variables n (k), z (Z6 multiple)
        cons=[LinearConstraint(np.hstack([A,np.zeros((A.shape[0],1))]),tgt,tgt),
              LinearConstraint(np.r_[np.array(tw,dtype=float),-6.0][None,:],-mt[m][0],-mt[m][0]),
              LinearConstraint(np.r_[np.ones(k),0][None,:],3,maxdeg-1)]
        res=milp(np.r_[np.ones(k),0],constraints=cons,integrality=np.ones(k+1),bounds=Bounds(np.r_[np.zeros(k),-1e4],np.r_[np.full(k,maxdeg),1e4]))
        if res.status==0:
            n=[int(round(x)) for x in res.x[:k]]
            assert all(sum(eff[sup[i]][1][c]*n[i] for i in range(k))==-mu[c] for c in range(len(H)))
            if 1+sum(n)<best: best,why=1+sum(n),(j,n)
    return best,why
sups=Counter()
for fn in files: sups.update(pickle.load(open(fn,'rb'))['sups'])
stat=Counter(); out=[]
t0=time.time()
for sup in sups:
    sup=list(sup)
    if not pointed(sup): stat['vev-only invariant']+=1; continue
    wex=exact_point(sup)
    if wex is None: stat['no exact point']+=1; continue
    B=[eff[i][1] for i in sup]
    C=sv.nullspace([list(b) for b in B],len(H))
    tpp=[[sum(c[k]*H[k][j] for k in range(len(H))) for j in range(22)] for c in C]
    dK,dC,Cw,Kw=structure([(eff[i][0],IV[i]) for i in sup],colf,tpp)
    extra=dK-dC-11
    stat[('extra0' if extra==0 else 'extra>0')]+=1
    deg,why=ftest(sup)
    ny=-1; yst=''
    if extra==0:
        (sols,yst),K=ysearch(sup); ny=len(sols)
    out.append((sup,wex,extra,dK,dC,deg,why,ny,yst))
    print(len(sup),'extra',extra,'dimK',dK,'dimC',dC,'deg',deg,'Y',ny,yst,round(time.time()-t0),flush=True)
print(stat)
pickle.dump(out,open(f'local/scratch/threefam/ana3_{colf}.pkl','wb'))
