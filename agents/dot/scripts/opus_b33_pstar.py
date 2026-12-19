"""Project B33 at P* with newly reduced lattices, not transported float majorants.
Read-only Opus b50fd99. Charges remain those of common I (not a full SU3_F weight readout).
"""
import copy
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

from opus_b33_nocyclic import orbits, projected, support

from strings4d import front_a3 as fa
from strings4d import front_b28 as b28
from strings4d import front_b31 as b31
from strings4d import front_b33 as b


def trace_table(eng, orb):
    o = eng[0]
    zs = orb[1] | orb[3]
    maps = []
    for e in eng:
        ib = e.I.basis
        mp = o.I.basis*ib.T*(ib*ib.T).inv()
        assert mp*ib == o.I.basis
        maps.append([[F(x) for x in row] for row in mp.tolist()])
    o_n = copy.copy(o)
    o_n._vec_cache = {}
    traces = {}
    for g in b.ELEMENTS:
        for h in b.ELEMENTS:
            src = b.cyclic_source(g, h)
            acc = defaultdict(complex)
            if src is not None:
                i, a, c = src
                z = eng[i].expand(a, c)
                group = 0
            else:
                i = 0
                o_n._z = {(0, 0): zs[g, h]}
                z = o_n.expand(0, 0)
                group = 1 if (g, h) in orb[1] else 2
            for (ch, p2, r), v in z.items():
                ch = tuple(sum(x*y for x, y in zip(row, ch, strict=True)) for row in maps[i])
                acc[ch, r, p2] += v
            traces[g, h] = (dict(acc), group)
            if h != (0, 0):
                assert set(acc) <= set(traces[g, (0, 0)][0])
        print('P* traces', g, flush=True)
    return traces


def verify(traces, gram):
    for signs in [(1, -1, 1), (1, 1, -1)]:
        s, bad = projected(traces, signs)
        assert not bad
        for i, j in product(range(6), range(2)):
            assert not projected(traces, signs, (i, j))[1]
        e = signs[1]
        assert sum(sum(st.values()) for st in s.values()) == {-1: 1520, 1: 1472}[e]
        for g, st in s.items():
            cpt = {(tuple(-x for x in q), tuple(-x for x in r), p): n
                   for (q, r, p), n in st.items()}
            assert cpt == s[b._neg(g)]
        vectors = {g: sum(n for (_, r, _), n in st.items() if r[0] == 1)
                   for g, st in s.items()}
        assert sum(vectors.values()) == (30 if e == -1 else 34)
        assert vectors[0, 0] == 22 and vectors[0, 1] == (8 if e == -1 else 12)
        # k-twisted gauge bosons: all 8 in first branch are nonzero I
        # weights of multiplicity one. Second branch has 4 zero-I
        # oscillator currents, 4 zero-I momentum states, 4 charged states.
        keys = [(q, p, n) for (q, r, p), n in s[0, 1].items() if r[0] == 1]
        if e == -1:
            assert len(keys) == 8 and all(any(q) and p == F(1, 2) and n == 1 for q, p, n in keys)
        else:
            assert sum(n for q, p, n in keys if not any(q) and p == 0) == 4
            assert sum(n for q, p, n in keys if not any(q) and p == F(1, 2)) == 4
            assert sum(n for q, p, n in keys if any(q)) == 4
        ferm = [(q, n) for st in s.values() for (q, r, _), n in st.items() if r[0] == -F(1, 2)]
        tr = tuple(sum(n*q[i] for q, n in ferm) for i in range(6))
        assert tr == ((0, 0, 0, 0, 0, 0) if e == -1 else (0, -12, 24, 24, -12, 0))
        for i, j, k in product(range(6), repeat=3):
            val = sum(n*q[i]*q[j]*q[k] for q, n in ferm)
            target = (tr[i]*int(gram[j, k])+tr[j]*int(gram[i, k])+tr[k]*int(gram[i, j]))/12
            assert val == target
        print('P* signs', signs, 'vectors', vectors, 'Tr I', tr, flush=True)


def main():
    base = (b.base(), b.engine(1), b.engine(2))
    gl, gr = b31.grams_at(b28.V_PSTAR)
    assert gl-gr == base[0].gram_l-base[0].gram_r
    eng = [fa.Orbifold(6, gl, gr, x.A, x.h, x.phiL, x.phiR, x.v) for x in base]
    orb = orbits(*eng)
    support(*eng, orb[1] | orb[3])
    traces = trace_table(eng, orb)
    verify(traces, eng[0].I.G)


if __name__ == '__main__':
    main()
