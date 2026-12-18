"""Noncyclic lattice traces for B33 via necessary modular support, not a guessed cocycle.
Run against Opus b50fd99. All support arithmetic is integral on the discriminant;
finite modular transformations and spectrum expansions use Opus's numerical engine.
"""
import math
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product

import numpy as np
import sympy as sp

from strings4d import front_b33 as b


def dual_classes(lat, den):
    num = den*(lat.reps @ lat.adj)
    assert np.all(num % lat.det == 0)
    return (num//lat.det) % den


def sign_data(o, o1, o2, a):
    """P and Q are the two fixed-lattice dual intersections in the common lattice.
    P = (Gamma^k)^* ∩ L_Q / L, Q = (Gamma^(theta^a k))^* ∩ L_Q / L.
    The common lattice L = Gamma^(theta^a) is unchanged by k.
    """
    lat = o.lats[a]
    gram = o.gram_l-o.gram_r
    den = o._D[a]
    mu = dual_classes(lat, den)
    assert len(set(map(tuple, mu))) == lat.det
    masks = []
    for j in (o2.lats[3], o1.I if a == 1 else o1.lats[3]):
        # Prove inclusion L ⊂ J as integral lattice basis, not just rational span.
        t = lat.basis*j.basis.T*(j.basis*j.basis.T).inv()
        assert t*j.basis == lat.basis and all(x.is_Integer for x in t)
        mm = np.array((lat.basis*gram*j.basis.T).tolist(), dtype=np.int64)
        masks.append(np.all((mu@mm) % den == 0, axis=1))
    p, q = (mu[m] for m in masks)
    assert len(p)*len(q) == lat.det and sum(masks[0]&masks[1]) == 1
    assert np.all((p@lat.G@q.T) % (den*den) == 0)
    assert (len(p), len(q)) == {1: (16, 108), 3: (256, 4)}[a]
    # p^2 is integral, so exp(-pi i p^2) is a real sign. q(·) is the
    # discriminant quadratic form (p^2/2 mod 1); distinct from the vector q.
    num = np.einsum('ij,ij->i', p@lat.G, p)
    assert np.all(num % (den*den) == 0)
    signs = {}
    for u, n in zip(p, num, strict=True):
        sign = (-1)**int(n//(den*den))
        for v in q:
            x = tuple((u+v) % den)
            assert x not in signs
            signs[x] = sign
    assert len(signs) == lat.det
    return lat, den, signs


def standard_lifts(o, o1, o2):
    """Explicit Frenkel-Kac signs, not merely commuting lattice matrices.

    Lift eta_g(x)=(-1)^(x U_g x^T), where U_g is the upper triangular
    half of B+gBg^T modulo 2. Verify generator relations on basis vectors
    (the difference of two lifts of the same isometry is a character).
    """
    gram = np.array((o.gram_l-o.gram_r).tolist(), dtype=np.int64)
    theta = np.array(o.A.tolist(), dtype=np.int64)
    k = np.array((o1.A*o.A.inv()).tolist(), dtype=np.int64)
    bb = np.triu(gram, 1)+np.diag(np.diag(gram)//2)

    def upper(a):
        c = (bb+a@bb@a.T) % 2
        assert np.array_equal(c, c.T) and not np.any(np.diag(c))
        return np.triu(c, 1)

    qt, qk = upper(theta), upper(k)

    def act(x, word):
        x = x.copy()
        p = 0
        for gen in word:
            a, u = (theta, qt) if gen == 't' else (k, qk)
            p += x@u@x
            x = x@a
        return x, p % 2

    for x in np.eye(28, dtype=np.int64):
        for word in ('t'*6, 'kk'):
            v, p = act(x, word)
            assert np.array_equal(x, v) and p == 0
        v, p = act(x, 'tk')
        w, r = act(x, 'kt')
        assert np.array_equal(v, w) and p == r
    for eng, word in ((o, 't'), (o1, 'tk'), (o2, 'ttk')):
        for a in range(1, 7):
            lat = eng.lats[math.gcd(a, 6)]
            for row in lat.basis.tolist():
                x = np.array(row, dtype=np.int64)
                v, p = act(x, word*a)
                assert np.array_equal(x, v) and p == 0
    assert sp.Matrix([o.h])*sp.Matrix(k.tolist()) == sp.Matrix([o.h])
    print('commuting lifts; all cyclic-power fixed-lattice phases trivial', flush=True)


def normalization_checks(o):
    """Standard k lift fixes the lattice operators of H and right D4.
    D1=3 entirely in H; D3=2, with a noncommuting pair of right D4
    lattice operators. Schur's lemma leaves only an overall sign at each momentum.
    """
    setup = b.b24.setup()
    m, form, h = setup['m'], setup['form'], setup['H']
    gp = setup['Gp']
    assert h*form*gp.T == sp.zeros(h.rows, gp.rows)
    assert abs((h*form*h.T).det()) == abs((gp*form*gp.T).det()) == 1
    theta, k = o.A, b.kmat()
    co = m.coords
    to_gamma = form*co.T*m.gram.inv()
    hc = h*to_gamma
    assert hc*co == h and hc*k == hc
    z = sp.Symbol('z')
    for a, deg in ((1, 3), (3, 2)):
        pol = (theta**a).charpoly(z).as_expr()
        mult = o.lats[a].r
        det = sp.cancel(pol/(z-1)**mult).subs(z, 1)
        assert abs(det) == deg*deg*o.lats[a].det
    # Right D4 is fixed by k and reflected by theta^3, and its mod-2
    # commutator has rank 2 (one anticommuting pair suffices in dim 2).
    wr = next(p['rows'] for p in setup['pieces'] if p['name'] == 'WR0')
    wrg = wr*to_gamma
    assert wrg*co == wr and all(v.is_Integer for v in wrg)
    assert wrg*k == wrg and wrg*theta**3 == -wrg
    gr = wr*form*wr.T
    assert abs(gr.det()) == 4
    assert any(int(gr[i, j]) % 2 for i in range(4) for j in range(i))


def seed(o, o1, o2, a):
    lat, den, signs = sign_data(o, o1, o2, a)
    sh = lat.coords([a*t for t in o.h])
    assert all((t*den).denominator == 1 for t in sh)
    shift = np.array([int(t*den) for t in sh], dtype=np.int64)
    z = b._modify_seed(o.Z(a, 0))
    for lv in z.values():
        assert not np.any(lv.NU)
        # The canonical theta characteristics of the oscillator insertion have
        # leading phase exp(+2pi i/6) for a=1; divide it out so k^2=1.
        phase = b.fa.e2pi(F(-1, 6)) if a == 1 else 1
        lv.C *= phase*np.array([signs[tuple((v-shift) % den)] for v in lv.MU])
    return z


def orbits(o, o1, o2):
    out = {}
    for a in (1, 3):
        r = b._orbit(((a, 0), (0, 1)), seed(o, o1, o2, a))
        assert r['closure'] < 1e-10 and len(r['Z']) == {1: 48, 3: 6}[a]
        print('orbit', a, len(r['Z']), r['closure'], flush=True)
        out[a] = r['Z']
    return out


def support(o, o1, o2, zs):
    """Every coset (all levels) in every noncyclic term is inside the allowed
    shifted dual of the spatial sector's fixed lattice. R1734 control.
    """
    gram = o.gram_l-o.gram_r
    assert len(zs) == 54
    for (g, _h), z in zs.items():
        i, a, _ = b.cyclic_source(g, (0, 0))
        engine = (o, o1, o2)[i]
        j = engine.lats[math.gcd(a, 6)]
        for lv in z.values():
            lat, den = lv.lat, lv.D
            offset = sp.Matrix([[g[0]*t for t in o.h]])*gram*j.basis.T
            assert all((t*den).is_Integer for t in offset)
            num = np.array([int(t*den) for t in offset], dtype=np.int64)
            mm = np.array((lat.basis*gram*j.basis.T).tolist(), dtype=np.int64)
            assert np.all((lv.MU@mm-num) % den == 0)
    print('all 54 noncyclic terms have exact allowed lattice support', flush=True)


def massless_traces(orb):
    z1, z3 = orb[1], orb[3]
    zs = z1 | z3
    traces = {}
    for g in b.ELEMENTS:
        raw = b.cyclic_trace(g, (0, 0))
        for h in b.ELEMENTS:
            if b.cyclic_source(g, h) is not None:
                t, group = b.cyclic_trace(g, h), 0
            else:
                group = 1 if (g, h) in z1 else 2
                t = {(ch, r, p2): c for (ch, p2, r), c in b._expand_z(zs[g, h]).items()}
                assert set(t) <= set(raw), (g, h)
                assert all(abs(v) <= abs(raw[k])+1e-6 for k, v in t.items())
            traces[g, h] = (t, group)
        print('massless traces', g, flush=True)
    return traces


def projected(traces, signs, chars=(0, 0)):
    """Project on every character of G, including the trivial one for particles."""
    st = {}
    invalid = []
    for g in b.ELEMENTS:
        acc = defaultdict(complex)
        for h in b.ELEMENTS:
            t, group = traces[g, h]
            phase = b.fa.e2pi(-F(chars[0]*h[0], 6)-F(chars[1]*h[1], 2))
            for k, v in t.items():
                acc[k] += v*signs[group]*phase/12
        spec = {}
        for key, c in acc.items():
            if key[1][0].denominator == 2:
                c = -c
            n = round(c.real)
            if n < 0 or abs(n-c) > 1e-6:
                invalid.append((g, key, c))
            elif n:
                spec[key] = n
        st[g] = spec
    return st, invalid


def yukawa_counts(spec):
    """All four left assignments with right 1/6+1/3+1/2.
    Count distinct triplets of I-charge vectors, and require H-momentum.
    No inference of nonzero OPE coefficients from this screen.
    """
    out = []
    for i, j in product(range(2), repeat=2):
        k = (i+j) % 2
        a = [(q, r) for q, r, _ in spec[1, i] if r[0] == -F(1, 2)]
        b_ = [(q, r) for q, r, _ in spec[2, j] if r[0] == -F(1, 2)]
        h = {(q, r[1:]) for q, r, _ in spec[3, k] if r[0] == 0}
        allowed, charge_only = set(), set()
        for (p, r), (q, z) in product(a, b_):
            v = tuple(-x-y for x, y in zip(p, q, strict=True))
            w = tuple(-x-y for x, y in zip(r[1:], z[1:], strict=True))
            if any(row[0] == v for row in h):
                charge_only.add((p, q, v))
            if (v, w) in h:
                allowed.add((p, q, v))
        assert allowed <= charge_only
        out.append((len(charge_only), len(allowed)))
    return out


def outcome(traces, gram):
    valid = []
    for e1, e3 in product((-1, 1), repeat=2):
        signs = (1, e1, e3)
        spec, bad = projected(traces, signs)
        chiral = Counter()
        print('signs', e1, e3, 'bad trivial', len(bad), flush=True)
        errors_n = 0
        for j, k in product(range(6), range(2)):
            _, errors = projected(traces, signs, (j, k))
            errors_n += len(errors)
            print('character', j, k, len(errors), flush=True)
        for g, st in spec.items():
            cnt = Counter()
            for (q, r, _), n in st.items():
                cnt[r[0]] += n
                if r[0] == -F(1, 2):
                    chiral[q] += n
            print(g, dict(cnt))
        trace = tuple(sum(n*q[j] for q, n in chiral.items()) for j in range(6))
        print('Tr', trace)
        cubic = [sum(n*q[i]*q[j]*q[k] for q, n in chiral.items())
                 for i in range(6) for j in range(6) for k in range(6)]
        print('nonzero cubics', sum(bool(x) for x in cubic), flush=True)
        if errors_n:
            continue
        valid.append((e1, e3))
        yc = yukawa_counts(spec)
        assert yc == ([(8, 8), (16, 16), (6, 6), (12, 12)] if e1 == -1 else
                      [(6, 6), (8, 8), (8, 8), (6, 6)])
        print('projected charge/H Yukawa channels', yc, flush=True)
        expected = {(-1, 1): (0, 0, 0, 0, 0, 0),
                    (1, -1): (0, -12, 24, 24, -12, 0)}[e1, e3]
        assert trace == expected
        for i, j, k in product(range(6), repeat=3):
            target = (trace[i]*int(gram[j, k])+trace[j]*int(gram[i, k])
                      +trace[k]*int(gram[i, j]))/12
            assert cubic[36*i+6*j+k] == target
        assert sum(n for (_, r, _), n in spec[0, 1].items() if r[0] == 1) == (
            4 if e1 == 1 else 0)
        assert sum(sum(st.values()) for st in spec.values()) == 736
        for g, st in spec.items():
            cpt = {(tuple(-x for x in q), tuple(-x for x in r), p): n
                   for (q, r, p), n in st.items()}
            assert cpt == spec[b._neg(g)]
        idx = []
        for g in ((2, 0), (2, 1)):
            index = Counter()
            for (q, r, _), n in spec[g].items():
                if abs(r[0]) == F(1, 2):
                    index[q] += n if r[0] < 0 else -n
            idx.append(index)
        assert set(idx[0]) == set(idx[1]) and len(idx[0]) == 6
        assert all(idx[0][q] == e1*idx[1][q] for q in idx[0])
        assert sum(n for (_, r, _), n in spec[1, 0].items() if r[0] == -F(1, 2)) == (
            30 if e1 == 1 else 51)
    assert valid == [(-1, 1), (1, -1)]


def main():
    o, o1, o2 = b.base(), b.engine(1), b.engine(2)
    standard_lifts(o, o1, o2)
    normalization_checks(o)
    orb = orbits(o, o1, o2)
    support(o, o1, o2, orb[1] | orb[3])
    traces = massless_traces(orb)
    outcome(traces, o.I.G)


if __name__ == '__main__':
    main()
