"""Independent exact check of the u2 strict-selection obstruction.

Reads rational dual certificates and RUP clauses; no LP or SAT solver
is used by the verifier. Global F masks are reconstructed from the
exact model B spectrum, not trusted from the certificate.
"""

import gzip
import json
from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path

from opus_model_b_global_fcuts import FORCED, global_cuts, weyl_permutations
from opus_model_b_higher import Search
from opus_model_b_vacuum_audit import root_pairs
from opus_model_b_yukawa import F, S, add, dot, f5, f6, lift

from strings4d import front_a8 as a8

CERT = Path(__file__).parent.parent/"data"/"u2_sat_certificates.json.gz"


def bits(clause):
    pos = neg = 0
    for a in clause:
        if a>0:
            pos |= 1<<(a-1)
        elif a<0:
            neg |= 1<<(-a-1)
    return pos,neg


def rup(cs,cl):
    """Check reverse unit propagation (no solver assumptions)."""
    p,n = bits(cl)
    pos,neg = n,p
    if pos&neg:
        return True
    while True:
        changed = False
        known = pos|neg
        for cp,cn in cs:
            if cp&pos or cn&neg:
                continue
            up,un = cp&~known,cn&~known
            if not (up|un):
                return True
            if up.bit_count()+un.bit_count()==1:
                pos |= up
                neg |= un
                if pos&neg:
                    return True
                known = pos|neg
                changed = True
        if not changed:
            return False


def verify_rup(clauses,proof,nvars):
    cs = [bits(x) for x in clauses]
    for line in proof:
        vals = [int(x) for x in line.split()]
        assert vals and vals[-1]==0 and 0 not in vals[:-1]
        cl = vals[:-1]
        assert all(abs(x)<=nvars for x in cl)
        assert rup(cs,cl), line
        cs.append(bits(cl))
    assert rup(cs,[])


def representatives(st,data,ph,q):
    ws = set()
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
                        ws.add(frozenset(ix[2:]))
    assert len(ws)==54
    full = weyl_permutations(st,data,ph)
    keep = [p for p in full if {p[i] for i in (50,229,233)}=={50,229,233}]
    assert len(keep)==19
    cubic = {9,10,13}
    for p in keep:
        assert {frozenset(p[i] for i in x) for x in ws}==ws
        assert {p[i] for i in cubic}==cubic
    reached,queue = {9},[9]
    for i in queue:
        for p in keep:
            j=p[i]
            if j not in reached:
                reached.add(j)
                queue.append(j)
    assert reached==cubic
    # The Q extra quartic is unique in the chosen visible component,
    # and the three u cubic insertions form one Weyl orbit.
    def allowed(ix):
        return (sum(q.pack[i] for i in ix)==0
                and sum(st[i][0] for i in ix)%6==0
                and sum(ph[i] for i in ix)%1==a8.PHI_W
                and q.screen(tuple(sorted(q.types[i] for i in ix)))=="allowed")
    assert [b for b in combinations_with_replacement(q.sing,2)
            if allowed((8,287,*b))]==[(50,233)]
    assert {ix for ix in product((39,51,58,163,166,168,171),(31,73,76,81),q.sing)
            if allowed(ix)}=={(166,73,9),(166,76,10),(166,81,13)}
    perms = [p for p in full if {p[i] for i in FORCED}==FORCED]
    assert len(perms)==17
    todo,orbits = set(ws),{}
    while todo:
        seed = min(todo,key=lambda x:tuple(sorted(x)))
        done,queue = {seed},[seed]
        for x in queue:
            for perm in perms:
                y = frozenset(perm[i] for i in x)
                assert y in ws
                if y not in done:
                    done.add(y)
                    queue.append(y)
        assert done<=todo
        orbits[tuple(sorted(seed))]=len(done)
        todo -= done
    assert Counter(orbits.values())=={3:6,6:6}
    return orbits


def verify(data,s,certificate=CERT):
    st = list(data)
    ph = [a8._fr((dot(data[x][:3],S[:3])-(x[2][1]+s[1])/3)%1) for x in st]
    t,d = f6.MODEL_B
    q = Search(data,s,f6.a5_of(t))
    v,bad,_,_ = global_cuts(data,s,q,max_degree=9)
    assert len(bad)==5248
    vw = {i:1<<j for j,i in enumerate(v)}
    roots = {r for rs in f6.gauge_factors("diagonal",f6.a5_of(t),d).values() for r in rs}
    pairs = root_pairs(st,data,v,roots)
    edges = {vw[i]|vw[j] for a in pairs for i,j in pairs[a]}
    b = tuple(-x for x in a8.anomalous_direction(st,s))
    orbits = representatives(st,data,ph,q)
    # Verify the exact root-conflict graph is invariant under every
    # neutral-preserving reflection used in the symmetry reduction.
    perms = weyl_permutations(st,data,ph)
    for p in perms:
        assert {vw[p[i]]|vw[p[j]] for a in pairs for i,j in pairs[a]}==edges
    with gzip.open(certificate,"rt") as fp:
        records = json.load(fp)
    assert len(records)==len(orbits)==12
    assert {tuple(rec["tri"]) for rec in records}==set(orbits)
    stats = Counter()
    for rec in records:
        tri = tuple(rec["tri"])
        forced = set(tri)|FORCED
        fm = sum(vw[i] for i in forced)
        masks = {z&~fm for z in set(bad)|edges}
        assert 0 not in masks
        exclude = sum(z for z in masks if z.bit_count()==1)
        masks = {z for z in masks if not z&exclude}
        minimal = []
        for z in sorted(masks,key=lambda x:(x.bit_count(),x)):
            if not any(z&a==a for a in minimal):
                minimal.append(z)
        allowed = sum(vw[i] for i in v)&~exclude
        assert fm&allowed==fm
        clauses = [[-(j+1) for j,i in enumerate(v) if z&vw[i]] for z in minimal]
        clauses += [[j+1] for j,i in enumerate(v) if i in forced]
        clauses += [[-(j+1)] for j,i in enumerate(v) if not allowed&vw[i]]
        fsum = add(*(st[i][1] for i in forced))
        for typ,sparse in rec["dual"]:
            assert len({i for i,_ in sparse})==len(sparse)
            y = [F(0)]*28
            for i,z in sparse:
                assert 0<=i<28
                y[i]=F(z)
            if typ=="infeas":
                assert dot(y,b)<0
            else:
                assert typ=="zero" and dot(y,b)<=0 and dot(y,fsum)>0
                assert all(dot(y,st[i][1])>=0 for i in forced)
            # If no field with negative pairing is active, b·y is
            # nonnegative. For zero case it must be strictly positive
            # because every forced coefficient is positive.
            cl = [j+1 for j,i in enumerate(v)
                  if allowed&vw[i] and dot(y,st[i][1])<0]
            clauses.append(cl)
            stats[typ]+=1
        verify_rup(clauses,rec["proof"],len(v))
        stats["RUP"]+=len(rec["proof"])
        print("verified",tri,"orbit",orbits[tri],"dual",len(rec["dual"]),
              "RUP",len(rec["proof"]),flush=True)
    print("ALL 162 cubic/quintic choices excluded by 12 exact certificates",stats)
    return stats


if __name__ == "__main__":
    t,d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal",a5,d)
    data,s = lift(orb,f5.fa.spectrum(orb),a5,d)
    verify(data,s)
