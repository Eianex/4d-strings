from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product

from agents.astra.scripts.glue_doublet import (
    CODE,
    SCALAR,
    add,
    characters,
    discriminant,
    form,
    odd_subgroups,
    project,
    rotations,
    span,
)
from agents.astra.scripts.thirds_lock import A, B, matches, vacuum


def test_discriminant():
    d = discriminant()
    span_code = span(CODE)
    assert len(d) == 27
    assert all(form(w, w) == form(v, v) for w, v in d.items())
    assert sum(w == v for w, v in d.items()) == 3
    assert {form(w, w) for w, v in d.items() if w == v and any(w)} == {1}
    assert sum(not any(add(w, v)) or add(w, v) in span_code for w, v in d.items()) == 9


def test_right_glue():
    # q=1 vectors in F3^3 are exactly the six signed basis vectors.
    unit = {x for x in product(range(3), repeat=3) if sum(t * t for t in x) % 3 == 1}
    assert len(unit) == 6
    maps = []
    for perm, s in product(permutations(range(3)), product((1, -1), repeat=3)):

        def f(x, perm=perm, s=s):
            return tuple(s[i] * x[perm[i]] % 3 for i in range(3))

        if all(f(f(x)) == x for x in unit) and sum(f(x) == x for x in unit) == 2:
            if sum(f(x) == tuple(-t % 3 for t in x) for x in unit) == 4:
                maps.append((perm, s))
    assert len(maps) == 3 and all(p == (0, 1, 2) for p, _ in maps)


def test_all_characters():
    counts = Counter()
    for g in odd_subgroups():
        for char in characters(g):
            states = project(g, char)
            net = sum(s for _, s, _ in states)
            counts[len(g), abs(net)] += 1
            if net:
                assert SCALAR in g
                on_center = project(span([SCALAR]), char)
                assert {i for i, _, _ in on_center} == {0, 1, 2}
                assert {p for _, _, p in on_center} == {0, 1}
                assert abs(sum(s for _, s, _ in on_center)) == 3
                assert (1, 1, 4) in rotations(g)
    return_counts = {(1, 0): 1, (3, 0): 10, (3, 3): 2, (9, 0): 3, (9, 1): 6}
    assert counts == return_counts


def test_m1_projection():
    assert matches(A, second=B) == [(2, 1, 1)]
    assert matches(A) == [(1, 1, 1), (2, 1, 1), (3, 1, 0)]
    odd = span([tuple(t % 3 for t in A[1:]), tuple(t // 2 % 3 for t in B[1:])])
    assert len(odd) == 9
    char = {x: -x[1] % 3 for x in odd}
    assert project(odd, char) == [(1, 1, 1)]
    assert char[tuple(t % 3 for t in A[1:])] == 2
    assert char[tuple(t // 2 % 3 for t in B[1:])] == 1
    assert Counter(
        vacuum((0, *x))
        for x in rotations(odd)
        if 0 not in x and any(t % 2 for t in x) and any(t % 3 for t in x)
    ) == {F(-1, 6): 2, F(0): 4}


def test_reflections():
    # Right 2-elements of each hexagon: r^k s^b, k=0,3 or b=1.
    # s is a simple Weyl reflection, r is rotation by 60 degrees.
    for odd in odd_subgroups():
        if len(odd) == 1:
            continue
        moved = {i for i in range(3) if any(x[i] for x in odd)}
        assert len(moved) >= 2
        for sign in ((0, 0, 0), (1, 1, 0)):
            possible = set()
            for refl in product((0, 1), repeat=3):
                if any(refl[i] for i in moved) or sum(refl) % 2:
                    continue
                choices = [
                    [k for k in range(6) if k % 2 == s and (b or 2 * k % 6 == 0)]
                    for s, b in zip(sign, refl, strict=True)
                ]
                possible.update(product(*choices))
            assert possible == {tuple(3 * s for s in sign)}
