"""Exact nested-cut bounds for the marginal W18 pair on its cubic bubble."""

from fractions import Fraction as F

from opus_b46_su9_neutral_g5_radial import pinned_job

TRIPLE = {0, 2, 5}
# (A, C, branch that forces a zero of the reduced left C polynomial)
PAIRS = ((17, 3, 5), (16, 7, 0))


def certify():
    used = {tuple(sorted(TRIPLE))}
    for a, c, b in PAIRS:
        used.update(
            map(lambda x: tuple(sorted(x)), (TRIPLE | {a, c}, TRIPLE | {a}, TRIPLE | {c}, {c, b}))
        )
    data = {}

    def record(S, left, right):
        if S in used:
            data[S] = left, right

    pinned_job(observe=record)

    def cut(S):
        return data[tuple(sorted(S))]

    assert cut(TRIPLE) == (F(3, 2), F(3, 2))
    for a, c, b in PAIRS:
        parent = cut(TRIPLE | {a, c})
        assert parent == (F(1, 2), F(3, 2))
        assert cut(TRIPLE | {a}) == cut(TRIPLE | {c}) == (F(1), F(2))
        assert cut({c, b})[0] == F(13, 6)

        # Regauging a large coordinate into a nested sewing chart changes
        # the reduced degrees by the inverse branch weights and left pole.
        left_a = parent[0] - cut(TRIPLE | {c})[0] - 1 + F(3, 2) + 1
        left_c = parent[0] - cut(TRIPLE | {a})[0] - 1 + F(5, 2) + 1
        left_degree = parent[0] - cut(TRIPLE)[0] - 2 + F(3, 2) + F(5, 2) + 1
        right_a = parent[1] - cut(TRIPLE | {c})[1] - 1 + F(3, 2)
        right_c = parent[1] - cut(TRIPLE | {a})[1] - 1 + F(5, 2)
        assert tuple(map(int, (left_a, left_c, left_degree, right_a, right_c))) == (1, 2, 2, 0, 1)
        print(
            a,
            c,
            "L degrees",
            (left_a, left_c, left_degree),
            "R degrees",
            (right_a, right_c),
            "L zero at branch",
            b,
            flush=True,
        )


if __name__ == "__main__":
    certify()
