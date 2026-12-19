"""Exact hypotheses of a strict Cauchy–Schwarz bound for two R474 sphere integrals."""

from itertools import combinations

import sympy as sp
from astra20_cartan_filter import ALT, enumerate_f, right_screen
from astra20_flat_seven import A, T, full_singlets
from astra20_grade_eight import left_norms
from astra20_right_cartan import CLASSES, H, projected_reps, shell
from astra20_right_ope import current_a2, current_d4, shell_a

CASES = (
    ((63, 8, 10, 18, 22, 35, 37, 70), (63, 8, 18), (63, 18, 22, 8, 10, 35, 37, 70)),
    ((20, 8, 10, 18, 35, 37, 64, 70), (20, 8, 35), (8, 20, 18, 10, 35, 37, 64, 70)),
)


def check_case(v, ops, pictures, perm, glue, assignments, count=6):
    legs = range(len(ops))
    a, b, c = map(ops.index, pictures)
    rows = []
    for i in ops:
        w, t, r = v[i]
        ga, gd = glue(w, t)
        rows.append((shell_a(t, ga), shell(t, CLASSES[gd], H), sp.Matrix([r])))
    q_a = {tuple(x) for x in current_a2()}
    q_d = {tuple(x) for x in current_d4()}
    left = sp.Matrix([v[i][0] for i in ops]) / T.SCALE
    gl = left * sp.Matrix(T.LF.tolist()) * left.T
    assert min(q for _, q in left_norms(v, ops)) > 2

    pairs = list(combinations(legs, 2))
    diag = tuple(gl[i, j] for i, j in pairs)
    ix = [ops.index(i) for i in perm]
    assert set(ix) == set(legs)
    assert sorted(ix[i] for i in (a, b, c)) == sorted((a, b, c))
    assert sum(ix[i] == i for i in (a, b, c)) == 1
    mirror = tuple(gl[ix[i], ix[j]] for i, j in pairs)
    # At least one changed divisor is still variable after fixing the three points.
    (infinity,) = [i for i in (a, b, c) if ix[i] == i]
    assert any(
        old != new and infinity not in (i, j) and not {i, j} <= {a, b, c}
        for (i, j), old, new in zip(pairs, diag, mirror, strict=True)
    )
    for i in legs:
        assert sum(gl[i, j] for j in legs if i != j) == -2

    packets = {diag: [], mirror: []}
    for block in assignments(ops):
        if any(k != int(i not in (a, b, c)) for i, (_, _, k) in enumerate(block)):
            continue
        rrows, gh, ars, drs = [], [], [], []
        for i, ((pa, pd, r), (h, q, k)) in enumerate(zip(rows, block, strict=True)):
            qa = sp.Matrix([q[:3]]) / 6
            qd = sp.Matrix([q[3:]]) / 6
            if k:
                if h == (0, 1, 0):
                    assert tuple(qa) in q_a and qd == sp.zeros(1, 4)
                    ars.append(tuple(qa))
                else:
                    assert h == (0, 0, 1) and tuple(qd) in q_d and qa == sp.zeros(1, 3)
                    drs.append(tuple(qd))
            spin = sp.ones(1, 2) * sp.Rational(int(i == a) - int(i == b), 2)
            rb = r - sp.Matrix([h]) - sp.ones(1, 3) * sp.Rational(int(i in (a, b)), 2)
            rrows.append(sp.Matrix.hstack(pa + qa, pd + qd, rb, spin))
            gh.append(-sp.Rational(1, 2) if i in (a, b) else (0 if k else -1))
        gr = sp.Matrix.vstack(*rrows)
        assert sum(rrows, sp.zeros(1, 12)) == sp.zeros(1, 12) and sum(gh) == -2
        gr = gr * gr.T - sp.Matrix(gh) * sp.Matrix(gh).T
        packets[tuple(gr[i, j] for i, j in pairs)].append((tuple(ars), tuple(drs)))

    assert all(len(group) == count for group in packets.values())
    assert len({tuple(sorted(x)) for group in packets.values() for x, _ in group}) == 1
    assert len({tuple(sorted(y)) for group in packets.values() for _, y in group}) == 1
    for group in packets.values():
        assert len({x for x, _ in group}) == 1
        assert len({y for _, y in group}) == count
    roots = [sp.Matrix([u]) for u in packets[diag][0][1]]
    for x, y in combinations(roots, 2):
        delta = x - y
        assert H.dot(delta).is_integer
        assert all(delta.dot(pd) == 0 for _, pd, _ in rows)
        assert all(delta.dot(z) % 2 == 0 for z in roots)
    print("source", ops[0], "coherent diagonal blocks:", count, "; mirror =", perm, flush=True)


def check(v):
    model, *_ = A._model()
    glue = projected_reps(model, both=True)
    screen = right_screen(model, v)
    assigns = right_screen(model, v, witnesses=True)
    support = ALT[1][0]
    terms = [ops for ops in enumerate_f(v, support, 8) if screen(ops) == "allowed"]
    for ops, pictures, perm in CASES:
        assert [x for x in terms if x[0] == ops[0]] == [ops]
        check_case(v, ops, pictures, perm, glue, assigns)


if __name__ == "__main__":
    y, spec = full_singlets()
    check(sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0))
