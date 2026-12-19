"""Global F support masks for the u2 target, plus physical W4/W5 certificates."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations

import sympy as sp
from opus_model_b_higher import Search, current_norms
from opus_model_b_vacuum_audit import root_pairs
from opus_model_b_yukawa import F, S, Y, add, dot, f5, f6, lift, scale

from strings4d import front_a8 as a8

FORCED = frozenset((9, 50, 229, 233))


def global_cuts(data, s, q, max_degree=7):
    st = list(data)
    ph = [a8._fr((dot(data[x][:3], S[:3])-(x[2][1]+s[1])/3) % 1) for x in st]
    v = a8.neutral_singlets(st, s)
    t, d = f6.MODEL_B
    fac = f6.gauge_factors("diagonal", f6.a5_of(t), d)
    roots = {r for rs in fac.values() for r in rs}
    pairs = root_pairs(st, data, v, roots)
    edges = {tuple(sorted(ij)) for a in pairs for ij in pairs[a]}
    vw = {i: 1 << j for j, i in enumerate(v)}
    fm = sum(vw[i] for i in FORCED)
    edge_masks = [vw[i]|vw[j] for i, j in edges]
    vv = [i for i in v if not any((fm|vw[i])&e == e for e in edge_masks)]
    assert len(vv) == 73
    ph3 = [int(3*a) for a in ph]
    stats, bad, indexes, terms = {}, {}, {}, defaultdict(list)

    def index(n):
        if n in indexes:
            return indexes[n]
        out = defaultdict(list)
        for batch in combinations_with_replacement(vv, n):
            mask = sum(vw[i] for i in set(batch))
            if any((fm|mask)&e == e for e in edge_masks):
                continue
            key = (sum(q.pack[i] for i in batch),
                   sum(st[i][0] for i in batch) % 6,
                   sum(ph3[i] for i in batch) % 3)
            out[key].append((batch, mask))
        indexes[n] = out
        return out

    cr = fac["c"]+fac["L"]
    sources = [i for i, (_, w, _) in enumerate(st)
               if not dot(w, Y) and all(not dot(w, a) for a in cr)]
    assert set(sources) == set(v)
    for n in range(1, max_degree):
        a,b = index(n//2),index(n-n//2)
        out = Counter()
        for j in sources:
            key = (-q.pack[j], (-st[j][0]) % 6, (2-ph3[j]) % 3)
            for (pp, ss, rr), aa in a.items():
                target = (key[0]-pp, (key[1]-ss) % 6, (key[2]-rr) % 3)
                for bb, bmask in b.get(target, []):
                    for xx, amask in aa:
                        if xx and bb and xx[-1] > bb[0]:
                            continue
                        m = amask|bmask|fm
                        if any(m&e == e for e in edge_masks):
                            continue
                        mask = m&~fm
                        out["matches"] += 1
                        ix = (j,*xx,*bb)
                        status = (q.screen(tuple(sorted(q.types[i] for i in ix)))
                                  if len(ix)>=3 else "quadratic")
                        out[status] += 1
                        if status != "allowed":
                            continue
                        terms[n+1].append(ix)
                        if any(z&mask == z for z in bad):
                            continue
                        for z in list(bad):
                            if z&mask == mask:
                                bad.pop(z)
                        bad[mask] = ix
                        out["new"] += 1
        stats[n+1] = out
        print("degree",n+1,out,"minimal",len(bad),Counter(z.bit_count() for z in bad))
    return v,bad,terms,stats


def physical_low(q, terms):
    """Certify every distinct W4 and W5 monomial in the low-degree cuts."""
    norms = current_norms()

    def currents(block):
        for h, qr, pc in block:
            if pc:
                axis = next(i for i, a in enumerate(h) if a)
                if axis == 1:
                    # Coxeter A2 transform: nonzero on each of the
                    # three roots in the chosen eigen-current.
                    root = tuple(z//6 for z in qr)
                    assert root in q.roots[1, h[1]]
                else:
                    assert norms[axis,h[axis]][tuple(z//6 for z in qr[3:])] > 0

    w4 = {tuple(sorted(ix)) for ix in terms[4]}
    w5 = {tuple(sorted(ix)) for ix in terms[5]}
    assert len(w4) == 36 and len(w5) == 111
    modes = Counter()
    for raw in w4:
        found = False
        for ix in permutations(raw):
            left = sp.Matrix([q.wv[i] for i in ix])
            left = left*left.T*sp.Rational(36,q.qden**2)
            lg = tuple(left[a,b] for a,b in combinations(range(4),2))
            fix = (0,1,2)
            bs = [block for block in q.blocks(ix)
                  if all(k == int(j == 3) for j,(_,_,k) in enumerate(block))]
            if len(bs) != 1:
                continue
            rg = q.gram(ix,bs[0],fix)
            if lg == rg and q.norm_min(ix)>2:
                mode = "diagonal"
            elif (lg == (-48,6,-30,-30,6,-48)
                  and rg == (-12,-30,-30,-30,-30,-12)):
                mode = "half-beta"
                assert min(2+F(lv+rv,36) for lv,rv in zip(lg,rg,strict=True)) == F(1,3)
            else:
                continue
            currents(bs[0])
            modes[mode] += 1
            found = True
            break
        assert found, raw

    for ix in w5:
        assert q.norm_min(ix) == F(7,3)
        left = sp.Matrix([q.wv[i] for i in ix])
        left = left*left.T*sp.Rational(36,q.qden**2)
        lg = tuple(left[a,b] for a,b in combinations(range(5),2))
        grouped = defaultdict(list)
        for block in q.blocks(ix):
            grouped[tuple(j for j,(_,_,k) in enumerate(block) if not k)].append(block)
        found = False
        for slots,blocks in grouped.items():
            if len(blocks) != 1:
                continue
            for f,g in combinations(slots,2):
                fix = (f,g,next(j for j in slots if j not in (f,g)))
                if q.gram(ix,blocks[0],fix) == lg:
                    currents(blocks[0])
                    found = True
                    break
            if found:
                break
        assert found,ix
    assert modes == {"diagonal":9,"half-beta":27}
    print("Nonzero physical W4:",modes,"W5:",len(w5))


def weyl_permutations(st, data, phases):
    """Exact permutations preserving charges, right data and neutral set."""
    t,d = f6.MODEL_B
    fac = f6.gauge_factors("diagonal",f6.a5_of(t),d)
    index = {x:i for i,x in enumerate(st)}
    v = {i for i,(_,w,_) in enumerate(st) if a8.sm_label(w) == (0,False,0)}
    perms = set()
    for rs in fac.values():
        for alpha in rs:
            if dot(alpha,Y):
                continue
            pp = []
            for k,w,r in st:
                x = k,add(w,scale(-dot(alpha,w),alpha)),r
                if x not in index or data[x] != data[k,w,r]:
                    break
                pp.append(index[x])
            if len(pp)!=len(st) or {pp[i] for i in v}!=v:
                continue
            assert all(phases[i]==phases[j] for i,j in enumerate(pp))
            perms.add(tuple(pp))
    return perms


def orbit(ix,perms):
    seed = (ix[0],tuple(sorted(ix[1:])))
    done,queue = {seed},[seed]
    for j,batch in queue:
        for perm in perms:
            z = perm[j],tuple(sorted(perm[k] for k in batch))
            if z not in done:
                done.add(z)
                queue.append(z)
    return done


def verify(data,s):
    q = Search(data,s,f6.a5_of(f6.MODEL_B[0]))
    v,bad,terms,stats = global_cuts(data,s,q,max_degree=9)
    assert {n:stats[n]["allowed"] for n in stats} == {
        2:0,3:0,4:144,5:555,6:0,7:9684,8:5555,9:0,
    }
    assert Counter(z.bit_count() for z in bad) == {2:108,3:12,4:3816,5:1204,6:108}
    physical_low(q,terms)
    ws = {tuple(sorted(x)) for x in terms[7]}
    assert len(ws)==1674
    assert Counter(q.norm_min(ix) for ix in ws) == {
        F(4,3):1134,F(7,3):216,F(2):216,F(1):72,F(0):36,
    }
    st = list(data)
    ph = [a8._fr((dot(data[x][:3],S[:3])-(x[2][1]+s[1])/3)%1) for x in st]
    perms = weyl_permutations(st,data,ph)
    assert len(perms)==19
    xx = (251,50,146,233,301,324,329)
    oo = orbit(xx,perms)
    assert len(oo)==36
    for j,m in oo:
        ix = (j,*m)
        assert not any(add(*(st[i][1] for i in ix)))
        assert sum(st[i][0] for i in ix)%6==0
        assert sum(ph[i] for i in ix)%1==a8.PHI_W
    print("global masks",len(bad),"Weyl orbit",len(oo))
    return v,bad,terms


if __name__ == "__main__":
    t,d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal",a5,d)
    data,s = lift(orb,f5.fa.spectrum(orb),a5,d)
    verify(data,s)
