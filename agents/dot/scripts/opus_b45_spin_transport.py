"""Exact B45 plane/coset transport preserving the right Ramond orientation.

Run against Opus pin 8a7f6b8 (PYTHONPATH=<pin>/src).
"""
import json
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import numpy as np
import sympy as sp

from strings4d import front_b12 as b12
from strings4d import front_b25 as b25
from strings4d import front_b43 as b43
from strings4d import front_b45 as b45
from strings4d import z6ii_chirality as zc
from strings4d.lattice_lift import StandardLift
from strings4d.leech import _int_row_reduce
from strings4d.leech_plane import right_lattice
from strings4d.mixed_six_phase import quadratic_sign, sign_cocycle


def disc_key(r):
    g, _ = right_lattice()
    return tuple(int(x) % 6 for x in 6 * g.inv() * r)


def right_audit(models):
    d = b45.data()
    gr = defaultdict(list)
    for r in b45.right_centraliser():
        gr[disc_key(r)].append(int(r.det()))
    assert len(gr) == 12
    assert Counter(tuple(sorted(v)) for v in gr.values()) == {
        (1,) * 18: 6, (-1,) * 18: 6,
    }
    assert set(gr[disc_key(sp.eye(6))]) == {1}
    for n in ('t', 'f', 's', 'u', 'e'):
        rho = d['rho'][n]
        r = sp.Matrix(rho.tolist())
        target = 1 if n in ('t', 'f') else 0
        assert b45.lifts(d[n], rho, models[0], models[target])
        assert r.det() == (-1 if n in ('t', 'f') else 1)
        opts = gr[disc_key(r)]
        print(n, 'det', r.det(), 'proper completions', opts.count(1), flush=True)
    return gr


def cosets(m):
    shifts = b25.chiral_shifts(m)
    b, g = zc.invariant_basis(m, 1)
    h = sp.Matrix([shifts[k] for k in sorted(shifts)]) * b / 6
    assert h.rows == 8 and g.det() == 1728
    return h, b


def image(s, src, dst, form):
    # Compare modulo I*, i.e. every pairing with the target I is integral.
    hs, _ = src
    hd, bd = dst
    mm = b45.string_map(s, np.eye(6, dtype=np.int64))
    x, y = hs * mm * form * bd.T, hd * form * bd.T
    x = [tuple(v % 1 for v in x.row(i)) for i in range(8)]
    y = [tuple(v % 1 for v in y.row(i)) for i in range(8)]
    return tuple(y.index(v) for v in x)


def orientation_keys(models, planes):
    g = models[0].gk
    chi = sp.Matrix.vstack(*models[0].chi)
    # chi is specified on the dual basis. For a row action R on K,
    # the dual-basis action is G^{-1} R G.
    def key(x):
        return tuple(v % 1 for v in x)

    right = {key(chi*r): int(r.det()) for r in b45.right_centraliser()}
    assert len(right) == 12
    keys = {}
    for vals in product(range(-1, 2), repeat=4):
        r = sp.Matrix(2, 2, vals)
        if r*g*r.T != g:
            continue
        d = int(r.det())
        dr = right[key(g.inv()*r*g*chi)]
        assert d == dr
        for j, p in enumerate(planes):
            v = 8*np.array(r.tolist(), dtype=np.int64)@p
            keys[v.tobytes()] = (j, d)
    assert len(keys) == 48
    return keys


def exact_centraliser():
    gens=b45.data()['centraliser_generators']
    one=8*np.eye(24,dtype=np.int64)
    grp={one.tobytes():one}
    todo=[one]
    while todo:
        nxt=[]
        for x in todo:
            for g in gens:
                raw=x@g
                assert not np.any(raw%8)
                y=raw//8
                if y.tobytes() not in grp:
                    grp[y.tobytes()]=y
                    nxt.append(y)
        todo=nxt
    return list(grp.values())


def plane_permutation(s):
    p=np.array(b45.leech_frame()[2],dtype=np.int64)
    adj=np.array([[32,16],[16,32]],dtype=np.int64)
    img=[]
    for r in p:
        q=r@s
        hits=[j for j,z in enumerate(p) if np.array_equal(q@z.T@adj@z,768*q)]
        assert len(hits)==1
        img.append(hits[0])
    return tuple(img)


def exact_left(models):
    _, w, p = b45.leech_frame()
    planes = np.array(p, dtype=np.int64)
    rows = np.vstack(planes)
    gram = rows @ rows.T
    assert np.array_equal(gram, np.kron(np.eye(4,dtype=np.int64), [[32,-16],[-16,32]]))
    assert all(m.chi == models[0].chi for m in models)
    assert all(abs(m.gram.det()) == 1 for m in models)
    for gen in b45.data()['centraliser_generators']:
        assert b45.in_co0(gen) and b45.commutes(gen, w)
    els = exact_centraliser()
    assert len(els) == 41472
    keys = orientation_keys(models, planes)
    found = [dict() for _ in range(4)]
    counts = Counter()
    allcounts = Counter()
    om = b45.data()['omega']
    omprime = b45.mul(b45.mul(om,om), b45.mul(b45.mul(w,w),b45.mul(w,w)))
    assert b45.is_fixed_point_free_order_3(omprime)
    omegas = []
    for s in els:
        x = planes[0] @ s
        k = x.tobytes()
        if k not in keys:
            continue
        j, det = keys[k]
        allcounts[j,det] += 1
        if int(np.trace(s)) == -96 and b45.is_fixed_point_free_order_3(s):
            if all((planes[i]@s).tobytes() in keys and
                   keys[(planes[i]@s).tobytes()][0] == i for i in range(4)):
                omegas.append(s)
        if np.array_equal(x, 8 * planes[j]):
            assert np.array_equal(s@om, (om if j==0 else omprime)@s)
            rest = (rows @ s).tobytes()
            found[j].setdefault(rest, s)
            counts[j] += 1
    assert allcounts == {(j,d):1728 for j in range(4) for d in (-1,1)}
    assert len(omegas) == 4
    for o in omegas:
        cx = Counter()
        for s in els:
            k = (planes[0]@s).tobytes()
            if k in keys and b45.commutes(s,o):
                cx[keys[k]] += 1
        assert cx == {(0,1):1728,(1,-1):1728,(2,-1):1728,(3,-1):1728}
    print('right orientation counts by target', allcounts, flush=True)
    print('all four complex structures: same complex-linear swaps are improper', flush=True)
    print('rho=1 candidate counts', counts, flush=True)
    assert counts == {j: 288 for j in range(4)}
    assert all(len(f) == 48 for f in found)
    return found


def torus_correction(s, src, dst, hs, hd):
    """Explicit conjugacy of standard affine generators on the lattice algebra."""
    mm = b45.string_map(s, np.eye(6,dtype=np.int64))
    F = src.coords*mm*dst.form*dst.coords.T*dst.gram.inv()
    A, B = src.action_in_basis(), dst.action_in_basis()
    assert all(v.is_Integer for v in F) and abs(F.det()) == 1
    assert F*dst.gram*F.T == src.gram and A*F == F*B
    # StandardLift uses the upper-triangular cocycle, transpose of sign_cocycle.
    U, V = sign_cocycle(src.gram).T, sign_cocycle(dst.gram).T
    q = quadratic_sign(F*V*F.T-U)
    L, R = StandardLift(A,src.gram), StandardLift(B,dst.gram)
    shift_s = src.coords*src.form*hs.T
    shift_d = dst.coords*dst.form*hd.T
    # δ on basis rows. The difference is a character because both maps
    # cover the same lattice isometry and satisfy the cocycle equation.
    eye = sp.eye(28)
    assert A**6 == eye and B**6 == eye
    delta = sp.Matrix([
        (sp.Rational(L.q(list(eye.row(i)))-R.q(list(F.row(i))),2)
         +(q(A.row(i))-q(eye.row(i)))/2+shift_s[i]-(F*shift_d)[i]) % 1
        for i in range(28)
    ])
    assert all((6*v).is_Integer for v in delta)
    assert all(v.is_Integer for v in L.fixed*delta)
    H, U, rank = _int_row_reduce(np.array((A-eye).tolist(), dtype=object))
    H, U = sp.Matrix(H), sp.Matrix(U)
    assert rank == 22 and U*(A-eye) == H and abs(U.det()) == 1
    want = -U*delta
    assert all(v.is_Integer for v in want[rank:, :])
    # Lift the phase character to a rational column annihilated by
    # the fixed projector. The unimodular row operations make this
    # possible by subtracting an integral character. On the moving
    # space, (A-1)*sum(j*A**j)/6 = 1-P_fixed.
    normalized = U.inv()*sp.Matrix.vstack(want[:rank,:],sp.zeros(28-rank,1))
    assert all(v.is_Integer for v in normalized+delta)
    assert sum((A**j for j in range(6)),sp.zeros(28))*normalized == sp.zeros(28,1)
    Q = sum((j*A**j for j in range(6)),sp.zeros(28))/6
    t = Q*normalized
    assert all((36*v).is_Integer for v in t)
    assert all(v.is_Integer for v in (A-eye)*t+delta)
    return tuple(str(z%1) for z in t)


def main():
    m = b12.leech_model(b12.CHIRAL)
    models = [b43.plane_model(m, j) for j in range(4)]
    right_audit(models)
    all_cosets = [cosets(m) for m in models]
    found = exact_left(models)
    ident = np.eye(6, dtype=np.int64)
    witnesses = {}
    for j, fs in enumerate(found):
        pairs = set()
        selected = {}
        for s in fs.values():
            perm = plane_permutation(s)
            assert perm[0] == j and None not in perm
            assert b45.lifts(s, ident, models[0], models[j])
            img = image(s, all_cosets[0], all_cosets[j], models[j].form)
            assert sorted(img) == list(range(8))
            pairs.add((perm, img))
            selected.setdefault(img[0], (s, perm, img))
        assert len(pairs) == 48
        assert len(selected) == 8
        # All six bijections of the remaining lines, for every target class.
        for a,b in product(range(8),repeat=2):
            assert len({p for p,c in pairs if c[a] == b}) == 6
        for i,(s,p,c) in selected.items():
            assert b45.in_co0(s)
            t = torus_correction(s, models[0], models[j],
                                 all_cosets[0][0].row(0), all_cosets[j][0].row(i))
            witnesses[f'{j}:{i}'] = {'sigma8':s.tolist(), 'planes':p, 'cosets':c, 'torus':t}
        print('target',j,'48 maps, 8 classes, 6 line bijections per class pair',flush=True)
    assert len(witnesses) == 32
    out = Path(__file__).with_name('opus_b45_spin_witnesses.json')
    out.write_text(json.dumps(witnesses,separators=(',',':'))+'\n')
    print('saved 32 exact left maps and torus characters with right identity',flush=True)


if __name__ == '__main__':
    main()
