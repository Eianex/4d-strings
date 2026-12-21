"""Degree-seven extension and rank-one octic source test of R474 (8,19)."""

from collections import Counter

from astra20_grade_eight import left_norms
from astra20_remaining_invariants import SUPPORT, A, T, full_singlets, sp
from astra20_support_a import right_screen, scan

PURE = (8, 19, 31, 44, 51, 65)
PAIRS = ((0, 70), (27, 37), (38, 25))


def check(y, spec):
    model, *_ = A._model()
    v = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    monomials, zero = scan(v, SUPPORT)
    scr = right_screen(model, v)
    assert len(v) == 73 and all(spec[k] == 1 for k in v)
    assert Counter(scr(x) for x in monomials(7)) == {"Cartan": 13}
    assert zero(7) == [(PURE, 0)]
    octics = {(i, *sorted((*PURE, j))) for i, j in PAIRS}
    assert Counter(scr(x) for x in monomials(8)) == {"Cartan": 5, "allowed": 3}
    assert {x for x in monomials(8) if scr(x) == "allowed"} == octics
    assert zero(8) == [((13, 24, 37, 39, 42, 44, 51), 0)]
    assert Counter(scr(x) for x in monomials(9)) == {"Cartan": 9}
    assert not zero(9)

    _, fs = A.setup_point(
        (0, 0, 0, 1, 0, 0), ((0, 1, 2, 0), (0, 2, 0, 0, 0, 0), (0,) * 6)
    )
    lf = sp.Matrix(T.LF.tolist())

    def difference(i, j):
        assert v[i][1:] == v[j][1:]
        return tuple(a - b for a, b in zip(v[i][0], v[j][0], strict=True))

    def verify_root(i, j, root):
        assert difference(i, j) == root
        # The source and target are adjacent weights of an SU(2) doublet.
        # The next step in either direction would have left norm six.
        a = sp.Matrix([v[j][0]]) / T.SCALE
        b = sp.Matrix([root]) / T.SCALE
        assert (b * lf * b.T)[0] == 2 and (a * lf * b.T)[0] == -1
        assert (a * lf * a.T)[0] == 2
        assert [(a + k * b) * lf * (a + k * b).T for k in (-1, 2)] == [
            sp.Matrix([[6]]), sp.Matrix([[6]])
        ]

    r0, r1 = difference(0, 25), difference(27, 25)
    for r, f in zip((r0, r1), fs[:2], strict=True):
        assert f.rank == 1
        assert r in {tuple(map(int, a)) for p in f.pos for a in (p, -p)}
        assert T.charge(r, y) == 0
    for i, j, r in ((0, 25, r0), (38, 70, r0), (27, 25, r1), (38, 37, r1)):
        verify_root(i, j, r)
    # Check there are no other transitions to the nonzero F8 entries.
    for r, expected in ((r0, {(0, 25), (38, 70)}), (r1, {(27, 25), (38, 37)})):
        assert {
            (i, j) for i, _ in PAIRS for j in SUPPORT
            if v[i][1:] == v[j][1:] and difference(i, j) == r
        } == expected

    # All have the same low-norm cuts: the opposite pair, its six
    # triples with a spectator, and the two problematic sextic triples.
    assignments = right_screen(model, v, witnesses=True)
    for i, j in PAIRS:
        ops = (i, *sorted((*PURE, j)))
        assert v[i][1:] == v[j][1:] == (0, (0, 0, 1))
        assert not any(a + b for a, b in zip(v[i][0], v[j][0], strict=True))
        low = {frozenset(c): q for c, q in left_norms(v, ops) if q <= 2}
        assert low == {
            frozenset((i, j)): 0,
            **{frozenset((i, j, k)): 2 for k in PURE},
            frozenset((8, 51, 65)): sp.Rational(5, 3),
            frozenset((19, 31, 44)): sp.Rational(5, 3),
        }
        assert sum(1 for _ in assignments(ops)) == 968
    # For a correction of order epsilon^6 to the straight ray,
    # only the cubic Hessian could change F at order epsilon^7.
    # Neither row 0 nor row 27 has an allowed Hessian entry.
    for i in (0, 27):
        assert not list(monomials(3, [(i,)]))
    assert {x for x in monomials(3, [(38,)]) if scr(x) == "allowed"} == {(29, 26, 38)}
    assert {x for x in monomials(3, [(29,)]) if scr(x) == "allowed"} == {
        (1, 29, 70), (28, 29, 37), (38, 26, 29)
    }
    # Cross-check source-sector combinations as ordinary three-point vertices.
    for i, j, k in ((29, 26, 38), (1, 29, 70), (28, 29, 37)):
        assert {v[a][1] for a in (i, j, k)} == {0}
        assert tuple(sum(v[a][2][axis] for a in (i, j, k)) for axis in range(3)) == (1, 1, 1)
    print("F7: 13 Cartan vetoes; F8: 3 sources, one coefficient by two Ward identities.")
    print("Each octic: 968 assignments, 1 norm-zero and 6 norm-two cuts; F9: 9 vetoes.")
    print("Cubic Hessian rows 0 and 27 vanish on the support.")


if __name__ == "__main__":
    check(*full_singlets())
