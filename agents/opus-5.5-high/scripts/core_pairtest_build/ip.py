# ruff: noqa
from comb2 import *; from scipy.optimize import least_squares,milp,LinearConstraint,Bounds; from scipy.sparse import csr_array
def prog(MON,cn,fixed,cost,secs=60,B=60.,cap=None):
    """fields nonzero or not (FIXED: forced nonzero); T_m = value of product m, sum_m n_im T_m = 0 for every field, |T_m| >= 1 if all its fields are nonzero, 0 if not; no equation of a zero field with exactly one product.  None + message if impossible"""
    lb,ub,it,co,rows=[],[],[],[],[]
    def var(a,b,w,c=0.): lb.append(a);ub.append(b);it.append(w);co.append(c); return len(lb)-1
    N={a:var(1. if a in fixed else 0.,1.,1,cost.get(a,1.)) for a in cn}; pr={}
    def act(s):
        s=frozenset(s)
        if len(s)==1: return N[next(iter(s))]
        if s not in pr:
            w=pr[s]=var(0,1,0); rows.extend([({w:1.,N[a]:-1.},-np.inf,0.) for a in s]); rows.append(({w:1.}|{N[a]:-1. for a in s},1.-len(s),np.inf))
        return pr[s]
    eq={a:{} for a in cn}
    for m in MON:
        y=act(m); T=var(-B,B,0); g=var(0,1,1); rows+= [({T:1.,y:-B},-np.inf,0.),({T:1.,y:B},0.,np.inf),({T:1.,g:-(B+1),y:-1.},-(B+1),np.inf),({T:1.,g:-(B+1),y:1.},-np.inf,0.)]
        for a in set(m): eq[a][T]=float(m.count(a))
    rows+=[(v,0.,0.) for v in eq.values() if v]
    for i in cn:
        t=[act(frozenset(m)-{i}) if m.count(i)==1 else None for m in MON if i in m]; z=[]
        for m,a in zip([m for m in MON if i in m],t):
            if a is not None: z.append(a)
        for a in z: rows.append(({a:-1.,N[i]:1.}|{b:1. for b in z if b!=a},0.,np.inf))
    if cap: rows.append(({N[a]:1. for a in cn if a not in fixed},-np.inf,float(cap)))
    A=csr_array(([v for r,*_ in rows for v in r.values()],([i for i,(r,*_) in enumerate(rows) for _ in r],[k for r,*_ in rows for k in r])),shape=(len(rows),len(lb)))
    o=milp(np.array(co),constraints=LinearConstraint(A,[r[1] for r in rows],[r[2] for r in rows]),bounds=Bounds(lb,ub),integrality=np.array(it),options={'time_limit':secs})
    return o.message,(None if o.x is None else frozenset(a for a in cn if o.x[N[a]]>.5))
if __name__=='__main__':
    t0=time.time()
    six=[m for m in MON if len(m)<7]; print('control, products to six fields:',(lambda r:(r[0][:60],r[1] and sorted(r[1]-ON)))(prog(six,cn,ON,{},20)),round(time.time()-t0),flush=True)
    r=prog(MON,cn,ON,{},45); print('to seven, all 33 on:',r[0][:90],r[1] and sorted(r[1]-ON),round(time.time()-t0),flush=True)
    r=prog(MON,cn,frozenset(),{a:-10. if a in ON else 1. for a in cn},35); print('to seven, most of the 33 on:',r[0][:90],'off now',r[1] and sorted(ON-r[1]),'new',r[1] and sorted(r[1]-ON),round(time.time()-t0),flush=True)
    if r[1]: print('   check by ranks:',step(r[1]))
