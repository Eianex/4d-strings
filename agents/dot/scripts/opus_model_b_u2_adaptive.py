"""MILP support search with exact F witness cuts and Weyl-orbit closure."""

import argparse
from collections import Counter

import numpy as np
from opus_model_b_global_fcuts import FORCED, global_cuts, orbit, weyl_permutations
from opus_model_b_higher import Search
from opus_model_b_semigroup import Semigroup
from opus_model_b_vacuum_audit import root_pairs
from opus_model_b_yukawa import S, add, dot, f5, f6, lift
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix, vstack

from strings4d import front_a8 as a8


def scan(data,s,steps,degree=9,time_limit=30):
    st = list(data)
    ph = [a8._fr((dot(data[x][:3],S[:3])-(x[2][1]+s[1])/3)%1) for x in st]
    t,d = f6.MODEL_B
    q = Search(data,s,f6.a5_of(t))
    v,bad0,_,_ = global_cuts(data,s,q,max_degree=degree)
    bad = set(bad0)
    roots = {r for rs in f6.gauge_factors("diagonal",f6.a5_of(t),d).values() for r in rs}
    pairs = root_pairs(st,data,v,roots)
    edges = {tuple(sorted(ij)) for a in pairs for ij in pairs[a]}
    ta = a8.anomalous_direction(st,s)
    a = np.array([st[i][1] for i in v],float).T
    b = -np.array(ta,float)
    rng = np.random.default_rng(1183)
    vw = {i:1<<j for j,i in enumerate(v)}
    perms = weyl_permutations(st,data,ph)
    assert len(perms)==19
    ws = []
    one,two = q.index(1),q.index(2)
    for i in (163,168,171):
        key = (-q.pack[i]-q.pack[31],(-q.sec[i]-q.sec[31])%6)
        for (p,h),aa in one.items():
            for bb in two.get((key[0]-p,(key[1]-h)%6),[]):
                for xx in aa:
                    if xx[-1]>bb[0]:
                        continue
                    ix = (i,31,*xx,*bb)
                    if sum(ph[z] for z in ix)%1!=a8.PHI_W:
                        continue
                    if q.screen(tuple(sorted(q.types[z] for z in ix)))=="allowed":
                        ws.append(ix)
    assert len(ws)==54
    n,w = len(v),len(ws)
    lookup = {i:j for j,i in enumerate(v)}
    constraints,lbs,ubs = [],[],[]

    def row():
        return np.zeros(2*n+w)

    def addrow(rr,lo,hi):
        constraints.append(rr)
        lbs.append(lo)
        ubs.append(hi)

    for rr,y in zip(a,b,strict=True):
        addrow(np.r_[rr,np.zeros(n+w)],y,y)
    for j in range(n):
        rr = row()
        rr[j],rr[n+j] = 1,-200
        addrow(rr,-np.inf,0)
        rr = row()
        rr[j],rr[n+j] = 1,-1/16
        addrow(rr,0,np.inf)
    for i,j in edges:
        rr = row()
        rr[n+lookup[i]]=rr[n+lookup[j]]=1
        addrow(rr,-np.inf,1)
    for mask in sorted(bad):
        rr = row()
        for i in v:
            if vw[i]&mask:
                rr[n+lookup[i]]=1
        addrow(rr,-np.inf,mask.bit_count()-1)
    for k,ix in enumerate(ws):
        for i in set(ix[2:]):
            rr = row()
            rr[2*n+k],rr[n+lookup[i]] = 1,-1
            addrow(rr,-np.inf,0)
    addrow(np.r_[np.zeros(2*n),np.ones(w)],1,np.inf)
    base = csr_matrix(constraints)
    lo,hi = np.zeros(2*n+w),np.r_[np.full(n,200),np.ones(n+w)]
    for i in FORCED:
        lo[n+lookup[i]]=1
    stats,seen = Counter(),set()
    for itr in range(steps):
        c = np.r_[np.zeros(n),1+rng.uniform(0,0.2,n),np.zeros(w)]
        res = milp(c,integrality=np.r_[np.zeros(n),np.ones(n+w)],
                   bounds=Bounds(lo,hi),constraints=LinearConstraint(base,lbs,ubs),
                   options={"time_limit":time_limit,"mip_rel_gap":0.02})
        if res.x is None:
            print("no solver result",itr,res.status,res.message,stats,flush=True)
            if res.status==2:
                break
            continue
        sup = tuple(sorted(i for i,x in zip(v,res.x[n:2*n],strict=True) if x>0.5))
        stats["MILP"]+=1
        assert sup not in seen
        seen.add(sup)
        assert FORCED<=set(sup) and not root_pairs(st,data,sup,roots)
        assert any(set(ix[2:])<=set(sup) for ix in ws)
        g = Semigroup(st,sup,ph)
        answer = g.short_source(time_limit=3)
        if answer is None:
            pt = a8.d_flat_point(sup,st,ta)
            print("FOUND",sup,"point",pt,"stats",stats,flush=True)
            if pt is not None:
                return sup,pt,stats
            raise ValueError("LP support not verified exactly")
        j,mi = answer
        ix = (j,*(i for i,k in zip(sup,mi,strict=True) for _ in range(k)))
        stats["cuts"]+=1
        stats[f"F degree {len(ix)}"]+=1
        oo,added = orbit(ix,perms),0
        for j,batch in sorted(oo):
            term = (j,*batch)
            assert not any(add(*(st[i][1] for i in term)))
            assert sum(st[i][0] for i in term)%6==0
            assert sum(ph[i] for i in term)%1==a8.PHI_W
            opt = set(batch)-FORCED
            assert opt
            mask = sum(vw[i] for i in opt)
            if any(z&mask==z for z in bad):
                continue
            bad.add(mask)
            rr = row()
            for i in opt:
                rr[n+lookup[i]]=1
            base = vstack([base,csr_matrix(rr)])
            lbs.append(-np.inf)
            ubs.append(len(opt)-1)
            added+=1
        assert added
        print(itr,"support",len(sup),"F",ix,"cycling",len(g.cidx),
              "orbit",len(oo),"new masks",added,flush=True)
    print("DONE",stats,flush=True)
    return None,None,stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--steps",type=int,default=20)
    parser.add_argument("--degree",type=int,default=9)
    parser.add_argument("--time-limit",type=int,default=30)
    args = parser.parse_args()
    t,d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal",a5,d)
    data,s = lift(orb,f5.fa.spectrum(orb),a5,d)
    scan(data,s,args.steps,args.degree,args.time_limit)
