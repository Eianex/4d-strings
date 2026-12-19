"""Full noncyclic massless projection for the new B46 mixed-fold witness."""

import copy
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product

import numpy as np
import sympy as sp
from opus_b33_nocyclic import projected
from opus_b46_even_exact_seed import connected_solutions, constraints, exponents
from opus_b46_even_project import allowed, arr, seed, spatial_shift
from opus_b46_even_representatives import normchoices
from opus_b46_mixed_semidirect import witness
from opus_b46_su9_chars import decompose, su5_index
from opus_b46_wilson_odd_even import fa, lift_certificate

from strings4d import front_b33 as b


def traces(es, tau):
    o = es[0]
    orb = {}
    for a in (1, 3):
        r = b._orbit(((a, 0), (0, 1)), seed(es, tau, a))
        print("closure", a, r["closure"], len(r["Z"]), flush=True)
        assert r["closure"] < 1e-9
        for (g, h), z in r["Z"].items():
            for lv in z.values():
                ok = allowed(o, es, tau, g, lv.lat, lv.D, lv.MU)
                if not np.all(ok):
                    err = np.max(abs(lv.C[~ok]))
                    print(
                        "support check",
                        g,
                        h,
                        "disallowed",
                        sum(~ok),
                        "max amplitude",
                        err,
                        flush=True,
                    )
                    assert err < 1e-8, (g, h, err)
        orb[a] = r["Z"]
    zs = orb[1] | orb[3]
    maps = []
    for e in es:
        mm = o.I.basis * e.I.basis.T * (e.I.basis * e.I.basis.T).inv()
        assert mm * e.I.basis == o.I.basis
        maps.append([[F(v) for v in row] for row in mm.tolist()])
    out = {}
    for g, h in product(b.ELEMENTS, repeat=2):
        src = b.cyclic_source(g, h)
        if src is not None:
            i, j, k = src
            raw = es[i].expand(j, k)
            mp = maps[i]
            grp = 0
        else:
            eng = copy.copy(o)
            eng._z = {(0, 0): zs[g, h]}
            raw = eng.expand(0, 0)
            mp = maps[0]
            grp = 1 if (g, h) in orb[1] else 2
        tr = defaultdict(complex)
        for (ch, pl, r), c in raw.items():
            tr[tuple(sum(x * y for x, y in zip(row, ch, strict=True)) for row in mp), r, pl] += c
        if src is not None and g in ((0, 0), (2, 0), (4, 0)) and h in ((0, 0), (2, 0), (4, 0)):
            for idx, gen in enumerate(b.GENERATORS):
                powers = {b._pow(gen, u): u for u in range(6)}
                other = defaultdict(complex)
                for (ch, pl, r), c in es[idx].expand(powers[g], powers[h]).items():
                    v = tuple(sum(x * y for x, y in zip(row, ch, strict=True)) for row in maps[idx])
                    other[v, r, pl] += c
                assert all(abs(tr[key] - other[key]) < 1e-6 for key in tr.keys() | other.keys())
        out[g, h] = (dict(tr), grp)
    return out


def main():
    o, G, T, K, P, B, C = witness()
    pi = P.inv()
    gl = P * o.gram_l * P.T
    gr = P * o.gram_r * P.T
    g = gl - gr
    lift_certificate(P * T * pi, P * K * pi, g)
    h = sp.Matrix([o.h]) * pi
    es = []
    for j, e in b.GENERATORS:
        a = j + 3 * e
        es.append(
            fa.Orbifold(
                6,
                gl,
                gr,
                P * T**j * K**e * pi,
                list(a * h),
                [F(a * v % 1) for v in fa.LEECH_LEFT_ANGLES],
                [F(j * v % 1) for v in fa.Z6II_ANGLES],
                [j * v for v in fa.Z6II_V],
            )
        )
    es[0]._dot_hfull = h
    tau = sp.zeros(1, 28)
    print("engines", flush=True)
    for e in es:
        defect = e.closure_defect()
        assert defect < 1e-9
        assert fa.tachyons(e) == 0
        print("cyclic defect", defect, "tachyons 0", flush=True)

    for a in (1, 3):
        z = b._modify_seed(es[0].Z(a, 0))
        lv = next(iter(z.values()))
        lat, den, mu = lv.lat, lv.D, lv.MU
        M = 2 * den * den
        nu = arr(den * spatial_shift(es[0], tau, (0, 1)) * g * lat.basis.T)[0]
        y, S = exponents(lat, den, mu, nu)
        p = allowed(es[0], es, tau, (0, 1), lat, den, y)
        gm = mu @ lat.G
        nt = gm + nu
        assert np.all(nt % den == nt[0] % den)
        ntc = nt[0] % den
        t = (-np.sum(gm * mu, axis=1) + 2 * den * np.sum(mu * (nt // den), axis=1)) % M
        y, ST = exponents(lat, den, mu, ntc)
        ST = (ST + t[None, :]) % M
        q = allowed(es[0], es, tau, (a, 1), lat, den, y)
        good, sizes = connected_solutions(len(mu), constraints(S, p, M) + constraints(ST, q, M), M)
        print(
            "exact seed",
            a,
            "orbits",
            sizes,
            "good",
            len(good),
            "supports",
            sum(p),
            sum(q),
            flush=True,
        )
        assert len(good) == 1 and sizes == [len(mu)]
    ts = traces(es, tau)
    choices = [normchoices(ts, i) for i in (1, 2)]
    print("choices", choices, flush=True)
    valid = []
    for c, d in product(*choices):
        if all(not projected(ts, (1, c, d), ch)[1] for ch in product(range(6), range(2))):
            st, _ = projected(ts, (1, c, d))
            valid.append((c, d))
            print("valid", c, d, flush=True)
            assert fa.supersymmetries(es[0], {0: st[0, 0]}) == 1
            print(
                "N=1; vector counts by sector",
                {g: sum(v.values()) for g, v in fa.gauge_bosons(st).items()},
                flush=True,
            )
            for g, ss in st.items():
                assert {
                    (tuple(-x for x in q), tuple(-x for x in r), pl): n
                    for (q, r, pl), n in ss.items()
                } == st[b._neg(g)]
            roots = Counter(
                q
                for ss in st.values()
                for (q, r, _), n in ss.items()
                if r[0] == 1
                for _ in range(n)
            )
            print(
                "vectors",
                sum(roots.values()),
                "unique charges",
                len(roots),
                "neutral",
                roots[(0,) * 6],
                flush=True,
            )
            print(
                "root norms",
                Counter(
                    (str((sp.Matrix([q]) * es[0].I.Ginv * sp.Matrix(q))[0]), n)
                    for q, n in roots.items()
                ),
                flush=True,
            )
            cs = Counter(
                q
                for ss in st.values()
                for (q, r, _), n in ss.items()
                if r[0] == -F(1, 2)
                for _ in range(n)
            )
            print(
                "chiral",
                len(cs),
                "gross",
                sum(cs.values()),
                "Tr",
                tuple(sum(n * q[j] for q, n in cs.items()) for j in range(6)),
                flush=True,
            )
            tab = decompose(st, es, P)
            su5_index(tab)
            cub, lin = fa.anomaly_tensors(cs)
            assert not cub and not lin
            print(
                "I-anomalies zero; net charges",
                sum(n != cs[tuple(-x for x in q)] for q, n in cs.items()),
                flush=True,
            )
            for gg, ss in st.items():
                ferm = Counter()
                for (q, r, _pl), n in ss.items():
                    if r[0] == -F(1, 2):
                        ferm[q] += n
                print("sector", gg, "LH", sum(ferm.values()), "distinct", len(ferm), flush=True)
    assert len(valid) == 2


if __name__ == "__main__":
    main()
