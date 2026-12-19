"""Independent audit of R1163 at Opus 397ee03, using Dot's exact Cartan lift."""

from collections import Counter, defaultdict
from itertools import combinations, product

from opus_model_b_higher import Search
from opus_model_b_yukawa import F, S, Y, add, dot, f5, f6, lift, scale, screen

from strings4d import front_a8 as a8


def root_pairs(st, data, vevs, roots):
    """E_alpha conserves sector, right momentum and H; weight changes by alpha."""
    out = defaultdict(list)
    for i, j in product(vevs, repeat=2):
        a = add(st[i][1], scale(-1, st[j][1]))
        if a in roots and st[i][0] == st[j][0] and st[i][2] == st[j][2]:
            if data[st[i]] == data[st[j]]:
                out[a].append((i, j))
    return out


def check():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    st = list(data)
    ph = [a8._fr((dot(data[x][:3], S[:3]) - (x[2][1]+s[1])/3) % 1) for x in st]
    assert Counter(ph) == {0: 248, F(2, 3): 96}
    assert all(p == a8.rho_phase(*x, s) for x, p in zip(st, ph, strict=True))
    tau = [a8.LAB[x] for x in ("L", "e", "Hd")]
    assert Counter((sec, screen([st[i] for i in ix], data, s))
                   for sec, ix in f6.trilinear_couplings(st, list(Y), a5, tau, s)) == {
        ((3, 5, 4), "allowed"): 2, ((4, 5, 3), "allowed"): 2,
    }
    fac = f6.gauge_factors("diagonal", a5, d)
    roots = set(r for rs in fac.values() for r in rs)
    ta = a8.anomalous_direction(st, s)
    for name, vs, npairs in (("A", a8.VACUUM_A, 0), ("B", a8.VACUUM_B, 2),
                             ("C", a8.VACUUM_C, 5)):
        v = a8.vacuum_states(vs, st, ph)
        point = a8.d_flat_point(v, st, ta)
        assert point is not None
        pairs = root_pairs(st, data, v, roots)
        positive = {a: ij for a, ij in pairs.items() if next(x for x in a if x) == 1}
        assert len(positive) == npairs and len(pairs) == 2*npairs
        for a, ij in positive.items():
            assert len(ij) == 1
            i, j = ij[0]
            assert dot(a, st[j][1]) == -1 and dot(a, st[i][1]) == 1
            print(name, [(k, x) for k, x in enumerate(a) if x], ij)
        if name != "A":
            continue
        assert not a8.dangerous_all_orders(v, st, ph)
        f = a8.dangerous_all_orders(v, st, ph, r_rule=False)
        assert len(f) == 5
        search = Search(data, s, a5)
        for j, m, n in f:
            ix = (j, *(i for i, c in zip(v, m, strict=True) for _ in range(c)))
            assert len(ix) == n
            # R is a consequence of the exact current momentum and H balance.
            assert sum(ph[i] for i in ix) % 1 != a8.PHI_W
            if n == 3:
                assert search.screen(tuple(search.types[i] for i in ix)) == "H"
        unb = a8.unbroken_roots(v, st)
        centers = []
        for k in ("c", "A5@b2", "A2@b3"):
            rs = fac[k] if k == "c" else unb[k]
            assert len(rs) == 6
            a, b = next((a, b) for a, b in product(rs, repeat=2) if dot(a, b) == -1)
            centers.append(scale(F(1, 3), add(scale(2, a), b)))
        assert all((dot(w, Y) + a8.sm_component(w)[1]/2
                    - sum(c*dot(w, z) for c, z in zip((2, 1, 1), centers, strict=True))) % 1 == 0
                   for _, w, _ in st)
        kern = a8._kernel_vector(v, st)
        for k, nf in (("A5@b2", 6), ("A2@b3", 3)):
            rr = unb[k]
            ids = [i for i, (_, w, _) in enumerate(st) if any(dot(w, a) for a in rr)]
            assert len(ids) == 6*nf
            assert all(a8.sm_label(st[i][1])[:2] == (0, False) for i in ids)
            assert all((dot(st[i][1], Y) % 1) != 0 for i in ids)
            # Fundamental/antifundamental weight sets each give norm 2/3.
            a, b = next((a, b) for a, b in product(rr, repeat=2) if dot(a, b) == -1)
            hist = Counter((dot(st[i][1], a), dot(st[i][1], b)) for i in ids)
            assert hist == {x: nf for x in ((1, 0), (-1, 1), (0, -1),
                                           (-1, 0), (1, -1), (0, 1))}
            assert sum(dot(rr[0], st[i][1])**2 for i in ids)/4 == nf
            assert not any(i in v for i in ids)
            # Search all potentially invariant bilinears with arbitrary vevs.
            nr = Counter()
            for i, j in combinations(ids, 2):
                w = add(st[i][1], st[j][1])
                if any(dot(w, a) for a in rr) or dot(w, Y):
                    continue
                nr["pairs"] += 1
                terms = a8.terms_all_orders((i, j), v, st, ph, kern, r_rule=False)
                nr["gauge+twist"] += bool(terms)
                nr["R"] += bool(a8.terms_all_orders((i, j), v, st, ph, kern))
            assert nr == {"pairs": 9*nf, "gauge+twist": 3, "R": 0}
            print(k, "Nf", nf, "b0", 9-nf, nr)


if __name__ == "__main__":
    check()
