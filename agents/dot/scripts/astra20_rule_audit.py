"""Recheck the R474 sources without the auxiliary R filter."""

from fractions import Fraction

from astra20_grade_eight import diagonal_blocks, left_norms, projected_reps
from astra20_support_a import (
    ALT,
    EXPECTED,
    A,
    T,
    combinations_with_replacement,
    full_singlets,
    r_rule_allows,
    right_screen,
    scan,
)

THREE = (
    (8, 19, 31, 44, 51, 65),
    (10, 17, 32, 42, 51, 65),
    (62, 13, 17, 32, 42, 51),
)


def check_spectrum(y, spec):
    model, *_ = A._model()
    v = sorted(k for k, count in spec.items() for _ in range(count) if T.charge(k[0], y) == 0)
    screen = right_screen(model, v)

    def rejected(ops):
        return not r_rule_allows([(1, *v[j][1:]) for j in ops])

    a, _ = scan(v, ALT[0][0])
    b, _ = scan(v, ALT[1][0])
    for name, listing, discarded in (
        ("A", a, [0, 1, 0, 2, 0, 0, 0, 0]),
        ("B", b, [0, 1, 0, 3, 0, 2]),
    ):
        for d, count in enumerate(discarded, start=3):
            ops = list(listing(d))
            veto = [x for x in ops if rejected(x)]
            assert len(veto) == count
            assert all(screen(x) in ("Cartan", "H") for x in veto)
            assert sum(screen(x) == "allowed" for x in ops) == (3 if name == "B" and d == 8 else 0)
        print(name, "extra candidates vetoed without R:", sum(discarded), flush=True)

    for i, j in EXPECTED:
        for d in range(3, 7):
            extras = [
                x for size in range(1, d) for x in combinations_with_replacement((i, j), size)
            ]
            raw = list(a(d, extras))
            assert all(screen(x) in ("Cartan", "H") for x in raw if rejected(x))
            passed = [x for x in raw if screen(x) == "allowed"]
            assert len(passed) == (0 if d < 6 else EXPECTED[i, j])
        if (i, j) == (17, 19):
            assert tuple(sorted(passed)) == THREE
    print("All six extensions reproduce the known counts without R.", flush=True)

    assignments = right_screen(model, v, witnesses=True)
    glue = projected_reps(model, both=True)
    for ops, collision in zip(THREE, ((8, 51, 65), (10, 51, 65), (62, 13, 51)), strict=True):
        norms = [(js, q) for js, q in left_norms(v, ops) if q <= 2]
        assert norms == [(collision, A9_SUBTHRESHOLD)]
        good, families, diff, margins = diagonal_blocks(v, ops, glue, list(assignments(ops)))
        if ops[0] == 8:
            assert not good
        else:
            assert good[collision] == 1
            assert families[collision] == [1, 1]
            assert margins[collision] == [MIN_MARGIN, MIN_MARGIN]
            other = set(ops) - set(collision)
            # Ratio tends to 1 as the three integrated points coalesce:
            # every changed factor connects the colliding triple to its
            # complement, with canceling powers at each of the fixed points.
            (delta,) = diff[collision]
            for i, j, _ in delta:
                assert (i in other) != (j in other)
            for i in collision:
                assert sum(e for j, k, e in delta if i in (j, k)) == 0
        print("source", ops[0], "only low-norm cut:", collision, norms[0][1], flush=True)


A9_SUBTHRESHOLD = Fraction(5, 3)
MIN_MARGIN = Fraction(-1, 3)

if __name__ == "__main__":
    check_spectrum(*full_singlets())
