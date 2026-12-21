"""Marked 2+3-primary glue after Opus R5026 (#794); run with its src on PYTHONPATH."""

import argparse
from collections import Counter
from functools import cache, reduce
from itertools import combinations, permutations, product
from math import gcd

import sympy as sp
from strings4d.niemeier_completion import GluedModelNiemeier
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from strings4d import front_b25 as f25
from strings4d import front_b37 as f37
from strings4d import front_b43 as f43
from strings4d.leech import short_vectors_exact

HALVES = ((0, 0), (3, 0), (0, 3), (3, 3))
GRAM = sp.diag(*([f43.A2_2] * 4))
WITNESS = (
    sp.Matrix(
        [
            [0, 0, 0, 0, -2, -1, 2, 1, 1, 2, 0, 0, -1, -2, -2, -1, 0, 0, 0, 0, -1, -2, 0, 0],
            [0, 0, 0, 0, 1, 2, -1, -2, -2, -1, 0, 0, 2, 1, 1, -1, 0, 0, 0, 0, -1, 1, 0, 0],
        ]
    )
    / 3
)


def normalized_maps():
    """Each additive map F2² -> F2² up to change of target basis."""
    reps = {}
    for x, y in product(range(4), repeat=2):
        f = (0, x, y, x ^ y)
        reps.setdefault(tuple(map(bool, f)), f)
    assert len(reps) == 5
    return tuple(reps.values())


def representative(x, y):
    """Coordinates multiplied by six: 2-part x and 3-part y."""
    a, b = HALVES[x]
    return (a + 4 * y) % 6, (b + 2 * y) % 6


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


@cache
def short_in_block(x, y, cutoff):
    a0, b0 = representative(x, y)
    # 4(a²-ab+b²) >= 2(a²+b²). For cutoff <= 144, |a|,|b| <= 8.
    assert cutoff <= 144
    return [
        ((a, b), 4 * (a * a - a * b + b * b))
        for a, b in product(range(-8, 9), repeat=2)
        if (a % 6, b % 6) == (a0, b0) and 4 * (a * a - a * b + b * b) <= cutoff
    ]


def short_in_glue(H, miss, n):
    def vectors(z):
        return tuple(v for a, _ in z for v in a)

    return {
        vectors(z)
        for w, t in product(H, (0, 1, -1))
        for z in product(
            *(short_in_block(x, 0 if i == miss else t, 36 * n) for i, x in enumerate(w))
        )
        if sum(q for _, q in z) == 36 * n
    }


def root_components(roots):
    comp, todo = [], set(roots)
    while todo:
        r = todo.pop()
        cc, front = [r], [r]
        while front:
            u = front.pop()
            v = tuple(
                u[2 * i + j] * 4 - u[2 * i + 1 - j] * 2 for i, j in product(range(4), range(2))
            )
            connected = {w for w in todo if dot(v, w)}
            todo -= connected
            front.extend(connected)
            cc.extend(connected)
        comp.append((len(cc), sp.Matrix(cc).rank()))
    return tuple(sorted(comp))


def classification():
    """H3 is a line of weight 3, touching original K by primitivity of I."""
    out = Counter()
    for fs in product(normalized_maps(), repeat=3):
        fs = ((0, 1, 2, 3), *fs)
        H = tuple(tuple(f[x] for f in fs) for x in range(4))
        pat = {tuple(map(bool, w)) for w in H}
        weights = [sum(map(bool, w)) for w in H]
        if any(w % 2 for w in weights):
            continue
        kind = {3: "line", 1: "mixed", 0: "repetition"}[weights.count(2)]
        for miss in (1, 2, 3):
            word_lists = [
                tuple(v for i, x in enumerate(w) for v in representative(x, 0 if i == miss else t))
                for w, t in product(H, (0, 1, -1))
            ]
            B = hermite_normal_form(sp.Matrix.hstack(6 * sp.eye(8), sp.Matrix(word_lists).T)) / 6
            g = B.T * GRAM * B
            assert g.det() == 144 and all(v.is_integer for v in g)
            assert all(g[i, i] % 2 == 0 for i in range(8))
            assert tuple(abs(v) for v in smith_normal_form(g, domain=sp.ZZ).diagonal()) == (
                1,
                1,
                1,
                1,
                2,
                2,
                6,
                6,
            )
            roots = short_in_glue(H, miss, 2)
            # Pure 2 weight 2: 4 roots; combined weight 4: 4;
            # weight 2 inside the 3 support: 6 new roots.
            assert len(roots) == 4 * weights.count(2) + 4 * weights.count(4) + 6 * sum(
                w == 2 and not x[miss] for w, x in zip(weights, H, strict=True)
            )
            D = tuple(sorted(3 * f.count(0) * (3 if i == miss else 1) for i, f in enumerate(fs)))
            stab = sum(
                p[miss] == miss and {tuple(w[i] for i in p) for w in pat} == pat
                for p in permutations(range(4))
            )
            out[kind, D, stab, root_components(roots), len(short_in_glue(H, miss, 4))] += 1
    assert out == {
        ("line", (3, 3, 12, 36), 2, ((6, 2), (24, 4)), 174): 6,
        ("line", (3, 9, 12, 12), 2, ((6, 2), (6, 2)), 210): 3,
        ("mixed", (3, 3, 6, 18), 2, ((2, 1), (2, 1), (2, 1), (12, 3)), 198): 18,
        ("mixed", (3, 6, 6, 9), 2, ((6, 2), (6, 2)), 210): 9,
        ("repetition", (3, 3, 3, 9), 6, ((6, 2), (6, 2)), 210): 3,
    }
    return out


def marked_planes(m):
    s, g = f43.fixed_lattice(m)
    V = sorted(tuple(v) for v in short_vectors_exact(g.tolist(), 4))
    r = [a for a in V if (sp.Matrix([a]) * g * sp.Matrix(a))[0] == 4]
    assert len(r) == 210 and g.det() == 144
    ix = {v: i for i, v in enumerate(r)}
    gg = [tuple(sp.Matrix([a]) * g) for a in r]
    dots = tuple(tuple(dot(a, b) for b in r) for a in gg)
    seen = set()
    out = Counter()
    found = False
    _, form, _ = f43.ambient(m)
    target = sp.Matrix.vstack(*[WITNESS.row(j) * form * s.T * g.inv() for j in range(2)])
    assert target * s == WITNESS
    ki, kj = (ix[tuple(target.row(j))] for j in range(2))
    goal = frozenset(
        (
            ki,
            kj,
            ix[tuple(target.row(0) + target.row(1))],
            ix[tuple(-target.row(0))],
            ix[tuple(-target.row(1))],
            ix[tuple(-target.row(0) - target.row(1))],
        )
    )
    for i, j in combinations(range(len(r)), 2):
        if dots[i][j] != -2:
            continue
        a, b = r[i], r[j]
        ix6 = frozenset(
            ix[v]
            for v in (
                a,
                b,
                tuple(x + y for x, y in zip(a, b, strict=True)),
                tuple(-x for x in a),
                tuple(-x for x in b),
                tuple(-x - y for x, y in zip(a, b, strict=True)),
            )
        )
        if ix6 in seen:
            continue
        seen.add(ix6)
        assert (
            reduce(gcd, (a[k] * b[jj] - a[jj] * b[k] for k, jj in combinations(range(8), 2))) == 1
        )
        c = {k for k in range(len(r)) if not dots[i][k] and not dots[j][k]}
        if len(c) != 18:
            out[len(c)] += 1
            continue
        lines = []
        while c:
            v = min(c)
            p = {w for w in c if dots[v][w]}
            assert len(p) == 6
            w = min(w for w in p if dots[v][w] == -2)
            lines.extend((r[v], r[w]))
            c -= p
        B = sp.Matrix([a, b, *lines])
        assert B * g * B.T == GRAM and abs(B.det()) == 12
        W = f43.glue_group(B.inv())
        kind = f43.glue_type(W)
        d = tuple(f43.d1_with_plane(W, k) for k in range(4))
        assert d[0] == 3
        out[kind, tuple(sorted(d))] += 1
        if ix6 == goal:
            found = kind == "repetition"
    assert found and len(seen) == 554
    assert out == {
        ("repetition", (3, 3, 3, 9)): 216,
        ("mixed", (3, 6, 6, 9)): 162,
        ("one-line", (3, 9, 12, 12)): 6,
        26: 162,
        42: 2,
        72: 6,
    }
    return out


def build_and_check(m):
    n = GluedModelNiemeier("A2^12", WITNESS.row(0), WITNESS.row(1), m.element)
    assert f37.is_six_a(n.element) and n.element**6 == sp.eye(24)
    assert abs(n.gram.det()) == 1 and all(v.is_integer for v in n.gram)
    assert all(n.gram[i, i] % 2 == 0 for i in range(28))
    X = n.coords * n.action() * n.form * n.coords.T * n.gram.inv()
    assert all(v.is_integer for v in X) and X**6 == sp.eye(28)
    assert X * n.gram * X.T == n.gram
    summary = f43.plane_model_summary(n)
    assert summary == {
        "H1": True,
        "D2": (9, 9, 4),
        "det_I": 1728,
        "admissible": 15552,
        "smith": [2, 2, 2, 6, 6, 6],
        "a2_2_cubed": True,
    }
    glue = f43.model_glue(n)
    assert glue["det_S"] == 144 and glue["type"] == "repetition" and glue["roots_S"] == 12
    ds = [f43.d1_with_plane(glue["words"], i) for i in range(4)]
    assert ds[0] == 3 and sorted(ds) == [3, 3, 3, 9]
    return n, summary, ds


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--spectrum",
        action="store_true",
        help="Run the independent exact engine for the first chiral shift.",
    )
    args = p.parse_args()
    print("Combined-primary glues", classification(), flush=True)
    model = f37.a2_dl3_model()
    print("Marked planes", marked_planes(model), flush=True)
    n, s, ds = build_and_check(model)
    print("Narain witness", s, "marked D1", ds, flush=True)
    if args.spectrum:
        cs = f25.chiral_shifts(n)
        assert len(cs) == 8
        a = min(cs.values())
        ans = f37.engine_summary(n, a)
        assert ans["profile"] == {(0, 3, 0, 0, 3): 27}
        assert ans["vectors"] == {0: 14} and ans["neutral"] == 14 and not ans["root_norms"]
        assert ans["susy"] == 1 and ans["tachyons"] == 0 and ans["anomaly_free"]
        print(
            "Chiral shift",
            a,
            "summary",
            {k: v for k, v in ans.items() if k != "weights"},
            flush=True,
        )
