"""Exact H and Cartan screen for F sources of R474."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product

from astra20_flat_five import SUPPORT as F5
from astra20_flat_seven import CANDIDATES, A, F, T, full_singlets, sp
from astra20_flat_six import SUPPORT as F6
from astra20_flat_six import selected_screen
from astra20_flat_support import sources
from astra20_positive_insertions import sextic_graph
from astra20_right_cartan import CLASSES, H, projected_reps, shell
from astra20_right_ope import SA, shell_a

from strings4d.z6ii_flat import r_rule_allows

Z = (0,) * 7
S = (0,) * 3


def vecadd(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def enumerate_f(v, ix, n):
    B = (n + 1) * max(abs(x) for q, t, r in v for x in q) + 1
    p = [sum(x * B**i for i, x in enumerate(q)) for q, t, r in v]
    lookup = defaultdict(list)
    for j, (_, t, _) in enumerate(v):
        lookup[-p[j], t].append(j)
    for b in combinations_with_replacement(ix, n - 1):
        q = sum(p[i] for i in b)
        t = -sum(v[i][1] for i in b) % 6
        for j in lookup.get((q, t), ()):
            ops = (j, *b)
            if r_rule_allows([(1, *v[k][1:]) for k in ops]):
                yield ops


def right_screen(model, v, *, witnesses=False):
    glue = projected_reps(model, both=True)
    roots_a = [sp.eye(3)[i, :] - sp.eye(3)[j, :] for i in range(3) for j in range(3) if i != j]
    roots_d = [sp.Matrix([r]) for r in product((-1, 0, 1), repeat=4) if sum(a * a for a in r) == 2]
    angles = (sp.Rational(1, 6), sp.Rational(1, 3), sp.Rational(1, 2))

    @cache
    def pdata(t, classes):
        a, d = classes
        if t not in (0, 1, 2):
            return None
        return shell_a(t, a), shell(t, CLASSES[d], H)

    @cache
    def options(t, r, c):
        a, d = pdata(t, c)
        out = [(S, Z, 0)]
        for i, sig in product(range(3), (-1, 1)):
            roots, h, p = (roots_a, SA, a) if i == 1 else (roots_d, H, d)
            for q in roots:
                if (h.dot(q) - sig * angles[i]) % 1 != 0 or p.dot(q) != sig * r[i] - 1:
                    continue
                pc = [0] * 3
                pc[i] = sig
                row = (
                    sp.Matrix.hstack(q, sp.zeros(1, 4))
                    if i == 1
                    else sp.Matrix.hstack(sp.zeros(1, 3), q)
                )
                out.append((tuple(pc), tuple(6 * k for k in row), 1))
        return out

    typ = [(t, r, glue(w, t)) for w, t, r in v]

    @cache
    def screen(terms):
        t0 = tuple(sum(r[i] for _, r, _ in terms) - 1 for i in range(3))
        n = len(terms) - 3
        if (
            any(not x.is_integer for x in t0)
            or sum(abs(x) for x in t0) > n
            or (n - sum(abs(x) for x in t0)) % 2
        ):
            return "H"
        if any(t not in (0, 1, 2) for t, _, _ in terms):
            return "unchecked"
        a = Z
        for t, _r, c in terms:
            a = vecadd(a, tuple(-6 * k for k in sp.Matrix.hstack(*pdata(t, c))))

        @cache
        def rec(i, d, q, left):
            if left < 0 or left > len(terms) - i or sum(abs(x) for x in d) > left:
                return False
            if i == len(terms):
                return q == Z and not any(d)
            for h, p, k in options(*terms[i]):
                if rec(
                    i + 1,
                    tuple(x - y for x, y in zip(d, h, strict=False)),
                    tuple(x - y for x, y in zip(q, p, strict=False)),
                    left - k,
                ):
                    return True
            return False

        return "allowed" if rec(0, t0, a, n) else "Cartan"

    def assignments(ix):
        terms = tuple(typ[i] for i in ix)
        if screen(tuple(sorted(terms))) != "allowed":
            return
        d0 = tuple(sum(r[i] for _, r, _ in terms) - 1 for i in range(3))
        q0 = tuple(
            -6 * x
            for x in sum((sp.Matrix.hstack(*pdata(t, c)) for t, _, c in terms), sp.zeros(1, 7))
        )

        def collect(i, d, q, left):
            if left < 0 or left > len(terms) - i or sum(abs(x) for x in d) > left:
                return
            if i == len(terms):
                if q == Z and not any(d):
                    yield ()
                return
            for h, p, k in options(*terms[i]):
                for tail in collect(
                    i + 1,
                    vecadd(d, tuple(-x for x in h)),
                    vecadd(q, tuple(-x for x in p)),
                    left - k,
                ):
                    yield ((h, p, k), *tail)

        yield from collect(0, d0, q0, len(terms) - 3)

    if witnesses:
        return assignments
    return lambda ix: screen(tuple(sorted(typ[i] for i in ix)))


ALT = (
    (
        (4, 13, 23, 24, 25, 26, 31, 32, 34, 37, 39, 42, 44, 51, 53, 54, 57, 65, 68, 70, 72),
        (2, 42, 2, 68, 31, 2, 2, 2, 2, 39, 2, 42, 53, 55, 2, 2, 11, 11, 2, 2, 2),
    ),
    (
        (4, 5, 6, 8, 10, 16, 18, 22, 23, 25, 26, 31, 35, 37, 46, 49, 56, 59, 64, 67, 70),
        (1, 1, 1, 14, 27, 1, 27, 16, 1, 1, 1, 2, 16, 14, 14, 1, 5, 13, 13, 1, 18),
    ),
)


def check():
    m, *_ = A._model()
    y, ss = full_singlets()
    pos, neg, v = [
        sorted(k for k, n in ss.items() for _ in range(n) if T.charge(k[0], y) == c)
        for c in (F(1, 2), -F(1, 2), 0)
    ]
    assert Counter(x[1] for x in v) == {1: 42, 0: 21, 2: 10}
    sc = right_screen(m, v)
    assert [sc(t) for t in CANDIDATES] == ["Cartan", "allowed"]
    for support, deg, expected in [
        (F5, 6, {"allowed": 145, "Cartan": 31}),
        (F5, 7, {"allowed": 1, "Cartan": 22}),
        (F6, 6, {}),
        (F6, 7, {"Cartan": 1, "allowed": 1}),
    ]:
        assert Counter(sc(b) for b in enumerate_f(v, support, deg)) == expected
    _, facs = A.setup_point((0, 0, 0, 1, 0, 0), ((0, 1, 2, 0), (0, 2, 0, 0, 0, 0), (0,) * 6))
    roots = {tuple(map(int, r)) for f in facs for a in f.pos for r in (a, -a)}
    for (support, ns), n7, expected_lattice, expected_g in zip(
        ALT,
        (11, 4),
        ((9, (925, 37)), (9, (1681, 41))),
        ([(178, 34), (207, 34), (231, 34)], [(209, 33), (287, 38), (309, 38)]),
        strict=True,
    ):
        a = [v[i] for i in support]
        assert min(ns) > 0 and len(a) == len(ns) == len(set(a)) == 21
        assert all(
            sum(x * y for x, y in zip(ns, row, strict=True)) == 0
            for row in zip(*(v0[0] for v0 in a), strict=True)
        )
        assert all(
            tuple(x - y for x, y in zip(b[0], c[0], strict=True)) not in roots
            for b, c in combinations(a, 2)
            if b[1:] == c[1:]
        )
        assert not list(enumerate_f(v, support, 6))
        assert all(sources(v, a, j)[1:] == (0, 0) for j in (2, 3, 4, 5))
        assert Counter(sc(b) for b in enumerate_f(v, support, 7)) == {"Cartan": n7}
        assert sources(v, a, 6)[2] == 0
        lattice = selected_screen(pos, neg, a)
        g = sextic_graph(pos, neg, a, baseline=False, max_insertions=7)
        assert lattice == expected_lattice and [row[1] for row in g[-3:]] == expected_g
        print(
            "support",
            support,
            "degree-seven vetoes",
            n7,
            "mass lattice",
            lattice,
            "degree 7–9",
            g[-3:],
            flush=True,
        )
        degree8 = Counter(sc(b) for b in enumerate_f(v, support, 8))
        assert degree8 == ({"Cartan": 4} if n7 == 11 else {"allowed": 3, "Cartan": 2})
        print("degree eight, known fields:", degree8, flush=True)


if __name__ == "__main__":
    check()
