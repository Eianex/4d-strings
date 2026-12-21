"""Sphere checks for the two remaining minimum A extensions of R474."""

from itertools import combinations, combinations_with_replacement

from astra20_subtracted_sphere import (
    A,
    T,
    check,
    current_a2,
    current_d4,
    full_singlets,
    packet_signs,
    projected_reps,
    right_screen,
    sp,
)
from astra20_support_a import ALT, scan

TESTS = (
    ((33, 13, 54, 12, 51, 57), (12, 51, 57), (33, 54, 13, 51, 12, 57)),
    ((49, 12, 31, 8, 51, 65), (8, 51, 65), (12, 49, 31, 51, 8, 65)),
    ((55, 13, 32, 12, 51, 57), (12, 51, 57), (13, 55, 32, 51, 12, 57)),
)


def check_spectrum(y, spec):
    model, *_ = A._model()
    v = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    monomials, _ = scan(v, ALT[0][0])
    scr = right_screen(model, v)
    results = {}
    for add in ((8, 12), (8, 19)):
        ex = [b for k in range(1, 6) for b in combinations_with_replacement(add, k)]
        results[add] = {x for x in monomials(6, ex) if scr(x) == "allowed"}
    assert tuple(map(len, results.values())) == (19, 12)
    for ops, _, _ in TESTS:
        assert [x for x in results[8, 12] if x[0] == ops[0]] == [(ops[0], *sorted(ops[1:]))]
    check(v, TESTS)
    ops = (8, 51, 65, 19, 31, 44)
    fix = ops[:3]
    pure = {(i, *sorted(set(ops) - {i})) for i in ops}
    tail = {
        (source, *sorted((8, 51, mate, c, d)))
        for source, mate in ((10, 65), (62, 13))
        for c, d in ((31, 54), (32, 53), (34, 51))
    }
    assert results[8, 19] == pure | tail
    packets = packet_signs(
        v,
        ops,
        fix,
        projected_reps(model, both=True),
        right_screen(model, v, witnesses=True),
        {tuple(x) for x in current_a2()},
        {tuple(x) for x in current_d4()},
    )
    pairs = list(combinations(range(6), 2))
    gl = sp.Matrix([v[i][0] for i in ops]) / T.SCALE
    gl = gl * sp.Matrix(T.LF.tolist()) * gl.T
    left = tuple(gl[i, j] for i, j in pairs)
    assert left not in packets
    cuts = [c for k in (2, 3) for c in combinations(range(6), k) if len(c) == 2 or 0 in c]
    # The involution exchanges the two triples. It need not preserve
    # a gauge choice, since each rational ratio is Möbius invariant.
    perm = tuple(ops.index(i) for i in (44, 19, 31, 51, 65, 8))
    assert all(perm[perm[i]] == i for i in range(6))
    assert all(gl[i, j] == gl[perm[i], perm[j]] for i, j in pairs)
    assert gl * sp.ones(6, 1) == sp.zeros(6, 1) and list(gl.diagonal()) == [2] * 6
    functions = []
    for right in packets:
        delta = {
            (i, j): rr - ll for (i, j), ll, rr in zip(pairs, left, right, strict=True) if rr != ll
        }
        functions.append(delta)
        assert len(delta) == 4
        assert all((i < 3) != (j < 3) for i, j in delta)
        assert all(sum(a for pair, a in delta.items() if k in pair) == 0 for k in range(6))
        assert all(a.is_integer for a in delta.values())
        mat = dict(zip(pairs, (ll + rr for ll, rr in zip(left, right, strict=True)), strict=True))
        margins = {
            c: 2 * (len(c) - 1) + sum(mat[i, j] for i, j in combinations(c, 2)) for c in cuts
        }
        assert {c: u for c, u in margins.items() if u <= 0} == {(0, 1, 2): sp.Rational(-1, 3)}
    first, second = functions
    assert {tuple(sorted((perm[i], perm[j]))): a for (i, j), a in first.items()} == second
    assert sum(a for (i, j), a in first.items() if perm[i] > perm[j]) % 2 == 0
    print("pure sextic (8,19): antisymmetry exchanges the two rational factors", flush=True)


if __name__ == "__main__":
    check_spectrum(*full_singlets())
