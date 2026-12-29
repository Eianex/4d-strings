import sys; sys.path[:0]=['agents/opus-5.5-high/scripts']
import io,contextlib, m26_s122 as m, numpy as np, itertools
def light(th,hb,basis,q,key,phi,ga,remove=True):
    keys=[m.label(x) for x in q]
    f=lambda k: [i for i,z in enumerate(keys) if np.allclose(z[0],k[0],atol=2e-3) and np.allclose(z[1:],k[1:],atol=2e-3)]
    idx=f(key); opp=(tuple(-c for c in key[0]),-key[1],-key[2]); jd=f(opp)
    M=hb[np.ix_(jd,idx)]; s=np.linalg.svd(M); r=(s[1]>1e-10).sum(); K=s[2][r:].conj().T
    # remove Goldstone directions
    g=(ga@basis.conj())[:,idx]; g=g[abs(g).max(1)>1e-12]
    if len(g):
        G=np.linalg.svd(g)[2][:m.rank(g)].conj().T
        P=np.eye(len(idx))-G@G.conj().T; u,sv,_=np.linalg.svd(P@K,full_matrices=False); K=u[:,sv>1e-6]
    V=np.zeros((th.n,K.shape[1]),complex); V[idx]=K
    return basis@V
def third(th,phi,A,B,C):
    out=np.zeros((A.shape[1],B.shape[1],C.shape[1]),complex)
    h0=th.masses(phi)
    for k in range(C.shape[1]):
        e=1e-1; d=(th.masses(phi+e*C[:,k])-th.masses(phi-e*C[:,k]))/(2*e)
        out[:,:,k]=A.T@d@B
    return out
r=.667;p=.333
def run(seed,**kw):
    v=m.vacuum
    m_v=lambda th: v(th,**kw)
    old=m.vacuum; m.vacuum=m_v
    with contextlib.redirect_stdout(io.StringIO()) as o: th,phi,hb,basis,q=m.main(seed)
    m.vacuum=old
    ex=np.zeros((th.n,3))
    for x in th.names: ex[th.at[x]]=m.extra(x)
    ga=np.array([g@phi for g in th.small]+[ex[:,k]*phi for k in range(3)])
    L=lambda k: light(th,hb,basis,q,k,phi,ga)
    # colours: Q red up component T3L=+1/2
    Qr=L(((r,-p,-p),.5,p/2)); Qg=L(((-p,r,-p),.5,p/2)); ur=L(((-r,p,p),0,-r)); dr=L(((-r,p,p),0,p)); Hu=L(((0,0,0),-.5,.5)); Ld=L(((0,0,0),-.5,-.5)); Lu=L(((0,0,0),.5,-.5)); ec=L(((0,0,0),0,1.))
    dg=L(((p,-r,p),0,p)); db=L(((p,p,-r),0,p)); ug=L(((p,-r,p),0,-r))
    print('dims',[x.shape[1] for x in (Qr,ur,dr,Hu,Ld,ec)])
    sv=lambda x: np.round(np.linalg.svd(x)[1],3)
    print('up',sv(third(th,phi,Qr,ur,Hu)[:,:,0]))
    T=third(th,phi,Qr,dr,Ld); print('Q d (L,Hd): sv per light direction (over the 4)',sv(T.reshape(-1,T.shape[2])))
    u,s,vh=np.linalg.svd(T.reshape(-1,T.shape[2])); 
    # component of light L/Hd in the 10s
    ten=np.zeros(th.n,bool)
    for x in th.names:
        if x[0] in 'Hh': ten[th.at[x]]=True
    print('weight in 10 of the light Hd-like space',np.round(np.linalg.svd(Ld[ten])[1]**2,3),' Hu in 10:',np.round((abs(Hu[ten])**2).sum(),3))
    hd=np.linalg.svd(Ld[ten],full_matrices=False)[2][0].conj()
    print('down via Hd',sv(T@hd)); E=third(th,phi,Lu,ec,Ld); print('LLe tensor',sv(E.reshape(-1,E.shape[2]))); print('lepton via Hd',sv(E@hd))
    U=third(th,phi,ur,dg,db); print('udd max',abs(U).max())
    perp=np.linalg.svd(Ld[ten],full_matrices=True)[2][1:].conj().T
    print('QLd (3 other directions) max',abs(T@perp).max())
    # which fields
    def comp(V):
        return {x:round(float((abs(V[th.at[x]])**2).sum()),2) for x in th.names if (abs(V[th.at[x]])**2).sum()>.03}
    print('Hu',comp(Hu)); print('Q',comp(Qr)); print('u',comp(ur)); print('d',comp(dr)); print('L/Hd',comp(Ld))
    y=third(th,phi,Qr,ur,Hu)[:,:,0]; a,s,b=np.linalg.svd(y); print('top Q',comp((Qr@a[:,:1].conj())),'top u',comp(ur@b[:1].conj().T))
    return th,phi
for seed in (0,1): run(seed)
print('large T3R in S2'); run(0,s2=(.45,.05),x=.1,t1=.1)
