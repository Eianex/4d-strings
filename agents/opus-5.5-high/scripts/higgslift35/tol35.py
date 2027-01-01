# ruff: noqa
import re
src=open(__file__.replace("tol35","push35")).read().split("for sh in (")[0]
exec(src)
for sh in (.12,.15,.17,.2,.22):
    r=go(np.r_[mu[v],np.zeros(n)],[LinearConstraint(np.r_[w,np.zeros(n)][None],sh,np.inf)])
    on=r.x[:n]>1e-6; o,uu=v[on],r.x[:n][on]; G=c.mass(o,uu); G=np.real(np.diag(G.conj().T@G))
    z=np.linalg.svd(P[o],full_matrices=False); t_=z[2][:(z[1]>1e-8).sum()]; m=len(t_)
    f=lambda X:-linprog(np.r_[np.zeros(m),-1],A_ub=np.c_[-(P[q0]@t_.T),np.ones(len(q0))],b_ub=mu[q0]+X*G[q0],bounds=(None,None)).fun
    lo,hi=0.,2.
    for _ in range(25): y=(lo+hi)/2; lo,hi=(y,hi) if f(y)<0 else (lo,y)
    X=.42; A=P[o]@t_.T; k=len(o)
    # all ours >= 0 at X; lit fields |m + p.D - c| <= t with one common c
    for who,q in (("ours all",q0),("ours but H",np.array([i for i in q0 if i not in set(h)]))):
        R1=np.r_[np.c_[-(P[q]@t_.T),np.zeros((len(q),2))],np.c_[A,-np.ones((k,2))],np.c_[-A,np.ones((k,1)),-np.ones((k,1))]]
        g=linprog(np.r_[np.zeros(m),0,1],A_ub=R1,b_ub=np.r_[mu[q]+X*G[q],-mu[o],mu[o]],bounds=(None,None))
        print("push",sh,"rank",m,"lit",k,"| zero at x",round(hi,3) if hi<1.99 else "never","|",who,"least departure of the lit fields at 0.42",None if g.x is None else round(float(g.fun),4),"" if g.x is None else ("common",round(float(g.x[m]),4),"H",round(float((mu[h]+P[h]@t_.T@g.x[:m]).min()),4)))
