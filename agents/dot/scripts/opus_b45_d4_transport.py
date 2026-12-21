"""Proper B45 plane/coset transport in the rootful N(D4^6) control.

This is the four fixed component model of R2206, not B46's different twist.
Run against Opus pin 8a7f6b8 (PYTHONPATH=<pin>/src).
"""
from collections import Counter, defaultdict
from itertools import permutations, product

import numpy as np
import sympy as sp
from opus_b45_spin_transport import cosets, image, torus_correction

# isort: split
from strings4d import front_a7 as a7

# isort: split
from strings4d import front_b25 as b25

# isort: split
from strings4d import front_b43 as b43

# isort: split
from strings4d import front_b45 as b45

# isort: split
from strings4d.niemeier_completion import simple_roots_orthonormal

# isort: split
from strings4d.niemeier_glue import niemeier


def glue_code(basis, r):
    rows = [tuple(b43.d4_class(basis.row(k)[0,4*c:4*c+4]*r) for c in range(6))
            for k in range(24)]
    add = {(i,j):b43.d4_class(b43._D4_REPS[i]+b43._D4_REPS[j])
           for i,j in product(range(4),repeat=2)}
    code = {(0,)*6}
    fr = list(code)
    while fr:
        nn = []
        for x in fr:
            for y in rows:
                z = tuple(add[a,b] for a,b in zip(x,y,strict=True))
                if z not in code:
                    code.add(z)
                    nn.append(z)
        fr = nn
    assert len(code) == 64
    return np.array(sorted(code))


def centralizers(el, r):
    ri = r.inv()
    aut = [r*a*ri for a in b43.aut_d4_orthonormal()]
    cents = []
    for i in range(6):
        block = el[4*i:4*i+4,4*i:4*i+4]
        cc = defaultdict(list)
        for a in aut:
            if a*block != block*a:
                continue
            k = tuple(b43.d4_class(v*ri*a*r) for v in b43._D4_REPS)
            cc[k].append(a)
        assert len(cc) == 6 and all(len(v)==6 for v in cc.values())
        cents.append(cc)
    return cents


def candidates(m):
    planes = b43.planes(m)
    comp = [next(i for i in range(4) if not p[:,4*i:4*i+4].is_zero_matrix) for p in planes]
    inv = {i:j for j,i in enumerate(comp)}
    pl = [planes[inv[i]][:,4*i:4*i+4] for i in range(4)]
    r = simple_roots_orthonormal('D',4)
    el = a7.d4_6_element()
    basis, form = niemeier('D4^6')
    words = glue_code(basis,r)
    cents = centralizers(el,r)
    ks = [list(c) for c in cents]
    choices = np.array(list(product(*[range(len(k)) for k in ks])))
    target = np.sort(words@(4**np.arange(6)))
    sign = {}
    for j in range(4):
        for k in ks[0]:
            vals = set()
            for x in cents[0][k]:
                v = pl[0]*x
                R = v*pl[j].T*(pl[j]*pl[j].T).inv()
                assert R*pl[j] == v
                vals.add(int(R.det()))
            assert len(vals)==1
            sign[j,k] = vals.pop()
    counts = Counter()
    good = {}
    for p in permutations(range(4)):
        for ext in ((4,5),(5,4)):
            perm = p+ext
            img = np.zeros((len(choices),len(words)),np.int64)
            for i in range(6):
                img += np.array(ks[i])[choices[:,i]][:,words[:,i]]*4**perm[i]
            img.sort(axis=1)
            ok = np.where(np.all(img==target,axis=1))[0]
            for v in ok:
                ch = choices[v]
                det = sign[p[0],ks[0][ch[0]]]
                counts[p,ext,det] += 1
                if p in good or det != 1:
                    continue
                # The six proper actions on K occur over the three allowed
                # glue dressings, each with a free sign. Pick identity on the
                # ordered K basis, not merely a proper right completion.
                maps = [x for x in cents[0][ks[0][ch[0]]] if pl[0]*x==pl[p[0]]]
                if not maps:
                    continue
                sigma = sp.zeros(24)
                for i,j in enumerate(perm):
                    sigma[4*i:4*i+4,4*j:4*j+4] = (
                        maps[0] if i==0 else cents[i][ks[i][ch[i]]][0])
                assert sigma*el == el*sigma
                assert sigma*form*sigma.T == form
                assert all(x.is_Integer for x in basis*sigma*basis.inv())
                good[p] = (sigma,ext)
    # Exactly three dressed code actions per component permutation;
    # swapping the two fully moving components reverses the sign.
    orient = (1,-1,1,-1)
    for p in permutations(range(4)):
        parity = (-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
        for ext in ((4,5),(5,4)):
            det = parity*orient[p[0]]*(1 if ext==(4,5) else -1)
            assert counts[p,ext,det] == 3 and not counts[p,ext,-det], (p,ext,det)
    assert len(good)==24
    print('144 glue dressings; proper for all 24 permutations with suitable moving-pair swap',
          flush=True)
    return good,comp,inv


def main():
    m = b25.d4_6_model()
    good, comp, inv = candidates(m)
    models = [b43.plane_model(m,j) for j in range(4)]
    cs = [cosets(m) for m in models]
    identity = np.eye(6,dtype=np.int64)
    pairs = [set() for _ in range(4)]
    target_maps = {}
    for p,(sigma,_ext) in good.items():
        dst = inv[p[0]]
        pp = tuple(inv[p[comp[i]]] for i in range(4))
        for signs in product((-1,1),repeat=3):
            # -1 is a Weyl action on a D4 block and is trivial on its glue.
            diag = sp.eye(24)
            for block,s in zip([i for i in range(4) if i!=p[0]],signs,strict=True):
                diag[4*block:4*block+4,4*block:4*block+4] = s*sp.eye(4)
            S = np.array((8*sigma*diag).tolist(),dtype=np.int64)
            assert b45.lifts(S,identity,models[0],models[dst])
            img = image(S,cs[0],cs[dst],models[dst].form)
            assert sorted(img)==list(range(8))
            pairs[dst].add((pp,img))
            target_maps.setdefault((dst,img[0]),S)
    for j,p in enumerate(pairs):
        assert len(p)==48
        assert all(len({q for q,i in p if i[a]==b})==6 for a,b in product(range(8),repeat=2))
        print('target',j,'48 spin-preserving plane/coset actions',flush=True)
    assert len(target_maps)==32
    for (j,k),s in target_maps.items():
        torus_correction(s,models[0],models[j],cs[0][0].row(0),cs[j][0].row(k))
    print('32 exact standard affine generator conjugacies, right identity',flush=True)


if __name__ == '__main__':
    main()
