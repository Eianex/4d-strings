from collections import Counter, defaultdict

import sympy as sp
from agents.astra.scripts.m26_current import common, cyclic, d, passes, small, untwisted


def test_counts():
    reference = defaultdict(Counter)
    for f in d["fields"]:
        u = f["charges"]
        key = (
            round(3 * u[5]),
            tuple(round(3 * z) for z in u[6:8]),
            tuple(round(3 * z) for z in u[8:]),
        )
        assert f["hidden SU(3)"] == 1
        reference[tuple(f["sector"])][key] += f["copies"] * f["SO(10)"]
    assert untwisted() == reference[0, 0]
    joint = Counter()
    for (*key, glue), n in common().items():
        joint[tuple(key)] += n
        assert glue == ((1, 1, 1) if key[0] == -1 else (-1, 0, 1))
    assert joint == reference[0, 2]
    assert not reference[0, 1]
    for i in [1, 2]:
        for a in range(3):
            assert cyclic(i, a) == reference[i, a]


def test_currents():
    assert {x for x, k, _ in small(1) if k == 2} == {(1, 0), (0, 1), (-1, -1)}
    blocked = {tuple(t) for t in d["cubic"] if not passes(t)}
    assert len(d["cubic"]) == 37
    assert blocked == {
        ("F1", "F3", "H2"),
        ("F1", "F2", "H3"),
        ("F2", "F3", "H1"),
        ("F1", "G4", "S2"),
        ("F1", "G4", "N14"),
    }
    assert passes(("F1", "F5", "H7")) == [(0, 0, 1), (0, 1, 0)]
    assert passes(("F3", "H4", "F6")) == [(0, 0, 0)]


def test_short_kernel():
    # Rows H1-, H3-, H2-, H6 against H4,H5,H7+,H7-. Nonzero vevs:
    # N16+, N5, N14+, S1 along T3R. Signs label the first plane class.
    a, b, c, e, t, u = sp.symbols("a b c e t u", nonzero=True)
    rows = [("H1", 1), ("H3", 1), ("H2", 1), ("H6", 0), ("H1", 0), ("H2", 0), ("H3", 0)]
    cols = [("H4", 0), ("H5", 0), ("H7", 0), ("H7", 1)]
    active = {("N16", 0), ("N5", 0), ("N14", 0), ("S1", 0)}
    charges = {f["name"]: f["charges"][5:] for f in d["fields"]}
    assert all(sum(round(3 * charges[f][j]) for f, _ in active) == 0 for j in range(5))
    edges = set()
    for line in d["cubic"]:
        for index in passes(line):
            fields = set(zip(line, index, strict=True))
            assert len(fields & active) < 2
            if fields & active and any(f.startswith("H") for f in line):
                i, j = fields - active
                if i in cols:
                    i, j = j, i
                edges.add((rows.index(i), cols.index(j)))
    v, w = sp.symbols("v w", nonzero=True)
    m = sp.Matrix(
        [
            [a, 0, b, 0],
            [c, 0, e, 0],
            [0, t, 0, 0],
            [0, 0, 0, u],
            [0, 0, 0, v],
            [0] * 4,
            [0, 0, 0, w],
        ]
    )
    assert edges == set(m.todok())
    assert sp.factor(m[:4, :].det()) == -t * u * (a * e - b * c)
    tuned = m.subs(b, a * e / c)
    assert tuned.rank() == 3 and tuned * sp.Matrix([-a * e / c, 0, a, 0]) == sp.zeros(7, 1)
    assert m.subs({b: 0, v: 0}).rank() == 4
    assert m.subs(b, -a * e / c).rank() == 4


def test_matter_projection():
    # Order F1,F2,F3,F4,F5+,F5-,F6. G2 removes F5- in Q,
    # and r F5- + s F6 in u. G4 only removes F4 in u.
    assert passes(("G2", "F5", "N14")) == [(0, 0, 1), (0, 1, 0)]
    r, s, x, y = sp.symbols("r s x y", nonzero=True)
    unit = sp.eye(7)
    q = unit[:, [0, 1, 2, 3, 4, 6]]
    up = unit[:, [0, 1, 2, 4, 6]]
    up[:, 4] = r * unit[:, 6] - s * unit[:, 5]
    yuk = sp.zeros(7)
    yuk[0, 5] = x
    yuk[2, 6] = y
    light = q.T * (yuk + yuk.T) * up
    assert light.rank() == 2
    assert light[5, 2] == y and light[2, 4] == r * y and light[0, 4] == -s * x


def test_rank_one_witness():
    # Trial effective coefficients only. N16,N5,N12,N14,N8,S1 = 5,3,4,3,2,3.
    active = {("N16", 0), ("N5", 0), ("N12", 0), ("N14", 0), ("N8", 0), ("S1", 0)}
    charges = {f["name"]: f["charges"][5:] for f in d["fields"]}
    values = {"N16": 5, "N5": 3, "N12": 4, "N14": 3, "N8": 2, "S1": 3}
    assert all(
        sum(values[f] ** 2 * round(3 * charges[f][j]) for f, _ in active) == 0 for j in range(5)
    )
    pairs = set()
    for line in d["cubic"]:
        for index in passes(line):
            fields = set(zip(line, index, strict=True))
            assert len(fields & active) < 2
            if fields & active and any(f.startswith("G") for f in line):
                pairs.add(frozenset(fields - active))
    assert pairs == {
        frozenset([(g, 0), (f, i)])
        for g, f, i in [("G2", "F5", 1), ("G2", "F6", 0), ("G4", "F3", 0), ("G4", "F4", 0)]
    }

    def block(z):
        return sp.Matrix(
            [
                [5, 0, 2 + z, 0],
                [3, 0, 3, 0],
                [0, 3, 0, 0],
                [0, 0, 0, 3],
                [0, 0, 0, 2 + z],
                [0] * 4,
                [0, 0, 0, 3],
            ]
        )

    assert [block(z).rank() for z in (3, 4, -4, -3)] == [3, 4, 4, 4]
    assert block(3) * sp.Matrix([-1, 0, 1, 0]) == sp.zeros(7, 1)

    # Adjoint eigenvalues -1 on Q, 5/2 on u^c. Interpolate the two rows.
    def kernel(z):
        return sp.Matrix.hstack(
            *sp.Matrix(
                [[0, 0, 0, 0, 0, 3, 7 * z], [0, 0, 4, sp.Rational(14, 5) * (1 - z), 0, 0, 0]]
            ).nullspace()
        )

    yuk = sp.zeros(7)
    yuk[0, 5] = 1
    yuk[2, 6] = -1

    def projected(z):
        return kernel(0).T * (yuk + yuk.T) * kernel(z)

    assert projected(1).rank() == 1
    assert projected(sp.Rational(99, 100)).rank() == 2
