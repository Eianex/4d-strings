"""Continuous mass obstruction and minimal canonical extensions of R474 support A."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement

from astra20_cartan_filter import ALT, right_screen
from astra20_flat_seven import A, F, T, full_singlets, sp
from astra20_flat_six import selected_screen
from astra20_grade_eight import left_norms, projected_reps
from astra20_sphere_eight import check_case

from strings4d.z6ii_flat import r_rule_allows

EXPECTED = {(8, 12): 19, (8, 19): 12, (12, 17): 13, (12, 22): 12, (17, 19): 3, (19, 22): 4}


def scan(v, support):
    base = 11 * max(abs(x) for q, _, _ in v for x in q) + 1
    packed = [sum(x * base**i for i, x in enumerate(q)) for q, _, _ in v]

    @cache
    def index(n):
        d = defaultdict(list)
        for batch in combinations_with_replacement(support, n):
            d[sum(packed[j] for j in batch), sum(v[j][1] for j in batch) % 6].append(batch)
        return d

    def batches(n, q, t):
        left, right = index(n // 2), index(n - n // 2)
        for (u, k), a in left.items():
            for b in right.get((q - u, (t - k) % 6), ()):
                for aa in a:
                    if not aa or not b or aa[-1] <= b[0]:
                        yield (*aa, *b)

    def monomials(degree, extras=()):
        for ex in extras or [()]:
            q = sum(packed[j] for j in ex)
            t = sum(v[j][1] for j in ex)
            for i, (_, k, _) in enumerate(v):
                for b in batches(degree - 1 - len(ex), -packed[i] - q, (-k - t) % 6):
                    yield (i, *sorted((*b, *ex)))

    def zero(degree):
        return [(b, t) for t in range(6) for b in batches(degree - 1, 0, t)]

    return monomials, zero


def check_spectrum(y, spec):
    model, *_ = A._model()
    p, n, v = [
        sorted(k for k, count in spec.items() for _ in range(count) if T.charge(k[0], y) == c)
        for c in (F(1, 2), -F(1, 2), 0)
    ]
    support, norms = ALT[0]
    scr = right_screen(model, v)
    monomials, zero = scan(v, support)

    def rtest(ops):
        return r_rule_allows([(1, *v[j][1:]) for j in ops])

    for degree, expect in enumerate((0, 0, 0, 0, 11, 4, 6, 3), start=3):
        assert Counter(scr(x) for x in monomials(degree) if rtest(x)) == Counter({"Cartan": expect})
        assert zero(degree) == ([((13, 24, 37, 39, 42, 44, 51), 0)] if degree == 8 else [])
    print("A: no listed matter F source through degree ten", flush=True)

    q = sp.Matrix([v[i][0] for i in support])
    null = sp.Matrix.hstack(*q.nullspace())
    assert q.rank() == 11

    def quotient(w):
        return tuple(sp.Matrix([w]) * null)

    lp, ln = Counter(quotient(x[0]) for x in p), Counter(quotient([-a for a in x[0]]) for x in n)
    assert lp.keys() == ln.keys()
    assert sorted((lp[k], ln[k]) for k in lp) == [(2, 4), (8, 10), (31, 27)]
    assert sum(min(lp[k], ln[k]) for k in lp) == 37
    keys = sorted(lp)
    d = tuple(b - a for a, b in zip(keys[0], keys[1], strict=True))
    assert tuple(b - a for a, b in zip(keys[1], keys[2], strict=True)) == d
    u = [quotient(x[0]) for x in v]
    assert Counter(u) == {tuple(-x for x in d): 10, d: 11, (0,) * null.cols: 52}

    _, facs = A.setup_point((0, 0, 0, 1, 0, 0), ((0, 1, 2, 0), (0, 2, 0, 0, 0, 0), (0,) * 6))
    roots = {tuple(map(int, r)) for f in facs for a in f.pos for r in (a, -a)}

    def conflict(i, j):
        a, b = v[i], v[j]
        return a[1:] == b[1:] and tuple(x - y for x, y in zip(a[0], b[0], strict=True)) in roots

    pairs = [
        (i, j)
        for i, j in combinations(range(len(v)), 2)
        if any(u[i]) and u[i] == tuple(-x for x in u[j])
    ]
    assert len(pairs) == 110
    safe = [
        (i, j)
        for i, j in pairs
        if not conflict(i, j) and not any(conflict(k, old) for k in (i, j) for old in support)
    ]
    assert safe == list(EXPECTED)
    for i, j in safe:
        target = -sp.Matrix([v[i][0]]) - sp.Matrix([v[j][0]])
        corr, parameters = q.T.gauss_jordan_solve(target.T)
        corr = corr.subs(dict.fromkeys(parameters.free_symbols, 0))
        assert q.T * corr == target.T and q.T * sp.Matrix(norms) == sp.zeros(24, 1)
        # With the pair at equal squared magnitude, adding a large
        # positive multiple of norms gives positive old magnitudes.
        assert min(norms) > 0
        assert selected_screen(p, n, [v[k] for k in (*support, i, j)]) == (9, (1681, 41))
        for deg in range(3, 7):
            extras = [
                b for size in range(1, deg) for b in combinations_with_replacement((i, j), size)
            ]
            surviving = {x for x in monomials(deg, extras) if rtest(x) and scr(x) == "allowed"}
            assert len(surviving) == (0 if deg < 6 else EXPECTED[i, j])
        print("extension", (i, j), "sextic candidates", len(surviving), flush=True)
        if (i, j) in ((12, 17), (12, 22), (19, 22)):
            if (i, j) == (12, 17):
                ops = (40, 12, 17, 32, 51, 65)
                pic = (40, 51, 65)
                perm = (51, 17, 12, 32, 40, 65)
            else:
                ops = (35, 13, 22, 44, 51, 57)
                pic = (35, 13, 22)
                perm = (35, 22, 13, 51, 44, 57)
            assert [x for x in surviving if x[0] == ops[0]] == [ops]
            assert min(k for _, k in left_norms(v, ops)) > 2
            check_case(
                v,
                ops,
                pic,
                perm,
                projected_reps(model, both=True),
                right_screen(model, v, witnesses=True),
                count=1,
            )


if __name__ == "__main__":
    check_spectrum(*full_singlets())
