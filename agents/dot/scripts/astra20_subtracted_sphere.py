"""Exact signs and boundary data for the subtracted R474 sextic integrals."""

from itertools import combinations

import sympy as sp
from astra20_cartan_filter import right_screen
from astra20_flat_seven import A, T, full_singlets
from astra20_grade_eight import left_norms
from astra20_right_cartan import CLASSES, H, projected_reps, shell
from astra20_right_ope import current_a2, current_d4, shell_a

CASES = (
    ((10, 17, 32, 42, 51, 65), (10, 51, 65), (51, 42, 32, 17, 10, 65)),
    ((62, 13, 17, 32, 42, 51), (13, 51, 62), (62, 51, 42, 32, 17, 13)),
)


def pair(a, b):
    return sum(x * y for x, y in zip(a[:-1], b[:-1], strict=True)) - a[-1] * b[-1]


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def packet_signs(v, ops, fix, glue, assignments, ja, jd):
    a, b, c = map(ops.index, fix)
    mov = set(range(len(ops))) - {a, b, c}
    pairs = list(combinations(range(len(ops)), 2))
    signs = {}
    multisets = []
    for block in assignments(ops):
        if any(k != int(i in mov) for i, (_, _, k) in enumerate(block)):
            continue
        right = []
        pc = []
        scalar = []
        for i, ((h, q, k), j) in enumerate(zip(block, ops, strict=True)):
            w, t, rb = v[j]
            ga, gd = glue(w, t)
            p = tuple(sp.Matrix.hstack(shell_a(t, ga), shell(t, CLASSES[gd], H)))
            spin = sp.Rational(int(i == a) - int(i == b), 2)
            he = sp.Rational(int(i in (a, b)), 2)
            bare = (*p, *(u - he for u in rb), spin, spin, -1 + he)
            insert = (*(sp.Rational(u, 6) for u in q), *(-u for u in h), 0, 0, k)
            if k:
                assert (h == (0, 1, 0) and insert[:3] in ja) or (
                    h == (0, 0, 1) and insert[3:7] in jd
                )
                assert pair(insert, bare) == 0
                pc.append(insert)
                scalar.append(bare)
            right.append(add(bare, insert))
        rg = tuple(pair(right[i], right[j]) for i, j in pairs)
        assert rg not in signs
        # Reorder C0 V0 C1 V1 C2 V2 into sorted C's followed by V0 V1 V2.
        parity = 0
        for i, j in combinations(range(3), 2):
            pv = pair(scalar[i], pc[j])
            cc = pair(pc[i], pc[j])
            assert sp.Rational(pv).is_integer and sp.Rational(cc).is_integer
            parity += pv + (cc if pc[i] > pc[j] else 0)
        signs[rg] = (-1) ** (int(parity) % 2)
        multisets.append(tuple(sorted(pc)))
    assert len(multisets) == 2 and multisets[0] == multisets[1]
    assert len(set(signs.values())) == 2
    return signs


def check(v, cases=CASES):
    model, *_ = A._model()
    glue = projected_reps(model, both=True)
    assignments = right_screen(model, v, witnesses=True)
    ja = {tuple(p) for p in current_a2()}
    jd = {tuple(p) for p in current_d4()}
    for ops, fix, mirror in cases:
        left = sp.Matrix([v[i][0] for i in ops]) / T.SCALE
        gram = left * sp.Matrix(T.LF.tolist()) * left.T
        assert gram * sp.ones(6, 1) == sp.zeros(6, 1) and list(gram.diagonal()) == [2] * 6
        pairs = list(combinations(range(6), 2))
        a, b, c = map(ops.index, fix)
        fixed = {a, b, c}
        mov = set(range(6)) - fixed
        assert all(i < min(mov) or i > max(mov) for i in fixed)
        perm = [ops.index(j) for j in mirror]
        assert [perm[i] for i in (a, b, c)] == [b, a, c]
        assert all(perm[perm[i]] == i for i in range(6))
        low = [(set(js), q) for js, q in left_norms(v, ops) if q <= 2]
        ((part, norm),) = low
        assert part in (set(fix), set(ops) - set(fix))
        assert norm == sp.Rational(5, 3)

        diag = tuple(gram[i, j] for i, j in pairs)
        reflected = tuple(gram[perm[i], perm[j]] for i, j in pairs)
        delta = [
            (i, j, new - old)
            for (i, j), old, new in zip(pairs, diag, reflected, strict=True)
            if new != old
        ]
        assert len(delta) == 6 and all(q in (-1, 1) for _, _, q in delta)
        assert all((i in fixed) != (j in fixed) for i, j, _ in delta)
        assert all(sum(q for i, j, q in delta if k in (i, j)) == 0 for k in fixed)
        assert any(c not in (i, j) for i, j, _ in delta)
        signs = packet_signs(v, ops, fix, glue, assignments, ja, jd)
        assert set(signs) == {diag, reflected}
        print("source", ops[0], "relative sign -1, unique boundary margin -1/3", flush=True)


if __name__ == "__main__":
    y, spec = full_singlets()
    check(sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0))
