"""Extend R1534 to every admissible lift of this plane. Run at Opus bfa3284.

Affine reflections use integer operations. Equality of reduced shifts gives
explicit equivalence (not just equal adjoint trace or gauge algebra).
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations

import numpy as np
import opus_a14_weak_breaking as d
import sympy as sp

from strings4d import front_a9 as f
from strings4d import front_a12 as g
from strings4d import front_a14 as h
from strings4d.leech import _int_row_reduce


def twice_roots(x):
    z = np.rint(2*x).astype(np.int64)
    assert np.max(abs(2*x-z)) < 1e-8
    return z


def root_data(e):
    lb = e.sm.projected_lattice(0) * e.sm.ambient * e.root_to_ortho
    lb = sp.Matrix(lb)
    assert lb.rank() == 22
    gi = (lb*lb.T).inv()
    rmat = sp.Matrix(twice_roots(e.roots).tolist()) / 2
    c = rmat*lb.T*gi
    assert c*lb == rmat and all(t.is_Integer for t in c)
    data = []
    for comp in f.components(e.roots):
        roots = twice_roots(comp)
        simple = twice_roots(h._simple(comp))
        assert set(map(tuple, simple)) <= set(map(tuple, roots))
        hi = roots[np.all(roots @ simple.T >= 0, axis=1)]
        assert len(hi) == 1
        data.append((f.component_type(comp), simple, hi[0]))
    assert [k for k, _, _ in data] == ['E6', 'E8', 'E6']
    return lb, rmat, data


def alcove(x, data):
    """x=24V; r=2alpha. Reflections, and translations by pure-left roots."""
    x = x.copy()
    sizes = []
    for _, simple, hi in data:
        for _ in range(1000):
            changed = False
            for r in simple:
                dot = x @ r
                mask = dot < 0
                if np.any(mask):
                    z = dot[mask, None]*r
                    assert np.all(z % 4 == 0)
                    x[mask] -= z//4
                    changed = True
            dot = x @ hi
            mask = dot > 48
            if np.any(mask):
                z = (dot[mask, None]-48)*hi
                assert np.all(z % 4 == 0)
                x[mask] -= z//4
                changed = True
            if not changed:
                break
        else:
            raise AssertionError('no reduction')
        assert np.all(x @ simple.T >= 0) and np.all(x @ hi <= 48)
        sizes.append(len(set(map(tuple, x))))
    return x, sizes


def reduce_shifts(e):
    lb, rmat, data = root_data(e)
    v = e.vk_root*e.root_to_ortho*24
    kb = e.kb*e.root_to_ortho*4
    assert all(t.is_Integer for t in v) and all(t.is_Integer for t in kb)
    x = np.array(v.tolist(), dtype=np.int64) + e.admissible @ np.array(kb.tolist(), dtype=np.int64)
    x, sizes = alcove(x, data)
    assert sizes == [15552, 720, 60]
    classes = {}
    for a, v in zip(e.admissible, x, strict=True):
        classes.setdefault(tuple(v), []).append(tuple(map(int, a)))
    assert len(classes) == 60 and sum(map(len, classes.values())) == 15552
    assert Counter(map(len, classes.values())) == Counter({48: 36, 576: 24})
    # T = primitive rootless complement of Q, rank two. L/(Q+T) has order 3.
    _, u, rank = _int_row_reduce((lb*rmat.T).tolist())
    t = sp.Matrix(u[rank:])*lb
    assert rank == 20 and t*rmat.T == sp.zeros(2, len(rmat.tolist()))
    q = sp.Matrix(np.vstack([s for _, s, _ in data]).tolist())/2
    qt = q.col_join(t)
    assert (t*t.T).det() == 12 and (lb*lb.T).det() == 12
    assert (qt*qt.T).det() == 9*(lb*lb.T).det()
    co = lb*qt.T*(qt*qt.T).inv()
    i = next(i for i, row in enumerate(co.tolist()) if not all(z.is_Integer for z in row))
    glue = lb.row(i)
    assert all(z.is_Integer for z in 3*co.row(i))
    keys = list(classes)
    x = np.array(keys, dtype=np.int64)
    y = np.concatenate([x+np.array((24*j*glue).tolist(), dtype=np.int64) for j in range(3)])
    proj = t.T*(t*t.T).inv()/24
    den = int(sp.ilcm(*[z.q for z in proj]))
    pr = np.array((den*proj).tolist(), dtype=np.int64)
    y -= ((y@pr)//den) @ np.array((24*t).tolist(), dtype=np.int64)
    y, _ = alcove(y, data)
    glued = {}
    for i, key in enumerate(keys):
        k = min(tuple(y[i+j*len(keys)]) for j in range(3))
        glued.setdefault(k, []).extend(classes[key])
    assert len(glued) == 20 and Counter(map(len, glued.values())) == Counter({144: 12, 1728: 8})
    assert sum(map(len, glued.values())) == len(e.admissible)
    return glued


def reduce(row, rhs, basis):
    row = list(map(F, map(int, row)))
    rhs = F(rhs)
    for i, v, b in basis:
        c = row[i]
        if c:
            row = [x-c*y for x, y in zip(row, v, strict=True)]
            rhs -= c*b
    return row, rhs


def insert(row, rhs, basis):
    i = next((i for i, x in enumerate(row) if x), None)
    if i is None:
        return basis if not rhs else None
    c = row[i]
    return basis+[(i, [x/c for x in row], rhs/c)]


def hypercharge_linear_screen(e, s, c, w):
    """Exact necessary screen of A14's charge ansatz, with no min-norm assumption.

    Linear mixed + gravitational anomalies only. Branch all remaining charge
    choices. Real free directions are allowed; no need to test Tr(Y^3) if empty.
    """
    net = h.total_net(s)
    x = np.array(list(net), dtype=np.int64)
    n = np.array(list(net.values()))
    cx, wx = d.dynkin(x, c), d.dynkin(x, w)
    assert np.max(abs(cx)) == np.max(abs(wx)) == 1
    tc, tw = (cx[:, 0]+2*cx[:, 1]) % 3, wx[:, 0]
    q = Counter()
    for i in np.where((tc != 0) & (tw == 1))[0]:
        q[int(tc[i])] += int(n[i])
    netq = abs(q[1]-q[2])//3
    assert netq in (2, 3) and (q[1]-q[2]) % 3 == 0
    if netq == 2:
        return 'two'
    tq = 1 if q[1] > q[2] else 2
    assert q[tq] == 9 and q[3-tq] == 0
    basis = []
    plane = np.array(e.ku.col_join(e.kw)*e.root_to_ortho, float)
    root = twice_roots(np.vstack([c, w[:1], plane]))
    # Mixed SU3^2 Y and SU2^2 Y proportional to signed charge of all
    # nontrivial components: only fundamental / antifundamental / singlet.
    eq = [(r, 0) for r in root] + [(n@x, 0), (n[tc != 0]@x[tc != 0], 0),
                                  (n[tw != 0]@x[tw != 0], 0)]
    for row, rhs in eq:
        basis = insert(*reduce(row, rhs, basis), basis)
        assert basis is not None
    items = []
    for i, row in enumerate(x):
        if tc[i] == tq and tw[i] != 0:
            allowed = (24,)  # x=144p, Y=1/6
        elif tc[i] == tq:
            allowed = (-48, 96)
        elif tc[i] and tw[i] == 0:
            allowed = (-96, 48)
        elif tc[i] == 0 and tw[i] != 0:
            allowed = (-72, 72)
        else:
            continue
        items.append((row, allowed))
    for row, v in items:
        if len(v) == 1:
            basis = insert(*reduce(row, v[0], basis), basis)
            if basis is None:
                return 'no-linear'
    # Merge proportional reduced linear forms by intersecting their possible charges.
    cc = {}
    for row, vals in items:
        r, bias = reduce(row, 0, basis)
        possible = tuple(F(v)+bias for v in vals)
        j = next((i for i, v in enumerate(r) if v), None)
        if j is None:
            if 0 not in possible:
                return 'no-linear'
            continue
        z = r[j]
        r = tuple(v/z for v in r)
        possible = {v/z for v in possible}
        cc[r] = cc.get(r, possible) & possible
        if not cc[r]:
            return 'no-linear'
    reduced = sorted(cc.items(), key=lambda t: (len(t[1]), tuple(map(abs, t[0]))))

    def dfs(i, bas):
        if i == len(reduced):
            return True
        r, opts = reduced[i]
        row, bias = list(r), F(0)
        for j, v, b in bas:
            z = row[j]
            if z:
                row = [a-z*c for a, c in zip(row, v, strict=True)]
                bias -= z*b
        if not any(row):
            return -bias in opts and dfs(i+1, bas)
        return any(dfs(i+1, insert(row, v+bias, bas)) for v in opts)

    return 'linear-possible' if dfs(0, []) else 'no-linear'


def main():
    e = g.leech_recipe_engine('E8^3/a')
    classes = reduce_shifts(e)
    # Second full modular control: the other shell profile (nonempty theta^2/4).
    assert d.modular(e, (0,)*6) == d.gross(e, (0,)*6)
    hist, screen = Counter(), Counter()
    for lifts in classes.values():
        a = lifts[0]
        prof = g.lift_profile(e, a)
        hist[(prof, len(lifts))] += 1
        out = d.gross(e, a)
        if prof == (81, ()):
            d.verify(e, a, out)
        else:
            assert sum(out.values()) == 460
        s = e.spectrum(a)
        block = [p for k, p in h.simple_factors(s.roots) if k == 'A2' and np.any(p[:, :8])]
        assert len(block) == 3
        x = np.array([v[1] for v in out])
        for c, w in permutations(block, 2):
            result = hypercharge_linear_screen(e, s, c, w)
            screen[(prof, result)] += 1
            if prof != (81, ()):
                cx, wx = d.dynkin(x, c), d.dynkin(x, w)
                k = wx[np.all(cx == 0, axis=1) & (wx[:, 0] == 0), 1]
                assert min(k) < 0 < max(k)
    assert hist == Counter({((60, ((60, 3),)), 144): 12, ((81, ()), 1728): 8})
    assert screen == Counter({((81, ()), 'linear-possible'): 48,
                              ((60, ((60, 3),)), 'no-linear'): 48,
                              ((60, ((60, 3),)), 'two'): 24})
    print(hist)
    print(screen)


if __name__ == '__main__':
    main()
