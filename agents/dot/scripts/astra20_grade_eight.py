"""Exact charge and factorization diagnostics for the two R474 F7 supports."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement

import sympy as sp
from astra20_cartan_filter import ALT, enumerate_f, right_screen
from astra20_flat_seven import A, T, full_singlets
from astra20_right_cartan import CLASSES, H, projected_reps, shell
from astra20_right_ope import shell_a


def zero_batches(v, support, n):
    base = n * max(abs(x) for j in support for x in v[j][0]) + 1
    packed = {j: sum(x * base**i for i, x in enumerate(v[j][0])) for j in support}
    halves = defaultdict(list)
    for b in combinations_with_replacement(support, n // 2):
        halves[sum(packed[j] for j in b)].append(b)
    for b in combinations_with_replacement(support, n - n // 2):
        for a in halves.get(-sum(packed[j] for j in b), ()):
            if a[-1] <= b[0]:
                yield a + b


def left_norms(v, ops):
    left = sp.Matrix([v[i][0] for i in ops]) / T.SCALE
    gram = left * sp.Matrix(T.LF.tolist()) * left.T
    assert gram * sp.ones(len(ops), 1) == sp.zeros(len(ops), 1)
    assert list(gram.diagonal()) == [2] * len(ops)
    for n in range(2, len(ops) // 2 + 1):
        for js in combinations(range(len(ops)), n):
            if n * 2 == len(ops) and 0 not in js:
                continue  # count a partition only once
            yield (
                tuple(ops[j] for j in js),
                2 * n + 2 * sum(gram[i, j] for i, j in combinations(js, 2)),
            )


def diagonal_blocks(v, ops, glue, assignments):
    p = T.SCALE
    lm = sp.Matrix([v[i][0] for i in ops]) / p
    lg = lm * sp.Matrix(T.LF.tolist()) * lm.T
    bare = []
    for i in ops:
        w, t, r = v[i]
        a, d = glue(w, t)
        bare.append(tuple(sp.Matrix.hstack(shell_a(t, a), shell(t, CLASSES[d], H))) + tuple(r))
    # Work in units of 1/6 and use integer Gram tests.
    bare = [tuple(int(6 * x) for x in row) for row in bare]
    target = {(i, j): int(36 * lg[i, j]) for i, j in combinations(range(len(ops)), 2)}
    good = Counter()
    class_counts = defaultdict(Counter)
    for block in assignments:
        beam = [i for i, (_, _, k) in enumerate(block) if not k]
        for x, y in combinations(beam, 2):
            rows = []
            for i, (h, q, k) in enumerate(block):
                a = [u + int(z) for u, z in zip(bare[i][:7], q, strict=True)]
                b = [u - 6 * z - 3 * (i in (x, y)) for u, z in zip(bare[i][7:], h, strict=True)]
                spin = 3 if i == x else -3 if i == y else 0
                gh = -3 if i in (x, y) else -6 if not k else 0
                rows.append([*a, *b, spin, spin, gh])
            tag = tuple(ops[i] for i in (x, y, *[j for j in beam if j not in (x, y)]))
            rg = tuple(
                sum(u * w for u, w in zip(rows[i][:-1], rows[j][:-1], strict=True))
                - rows[i][-1] * rows[j][-1]
                for i, j in target
            )
            class_counts[tag][rg] += 1
            if rg == tuple(target.values()):
                good[tag] += 1
    target_values = tuple(target.values())
    diff = {
        tag: [
            tuple(
                (ops[i], ops[j], sp.Rational(u - w, 36))
                for (i, j), u, w in zip(target, rg, target_values, strict=True)
                if u != w
            )
            for rg in class_counts[tag]
            if rg != target_values
        ]
        for tag in good
    }
    cuts = [
        tuple(js) for n in (2, 3, 4) for js in combinations(range(len(ops)), n) if n < 4 or 0 in js
    ]
    margins = {}
    for tag in good:
        family = []
        for rg in class_counts[tag]:
            exps = dict(
                zip(target, (a + b for a, b in zip(target_values, rg, strict=True)), strict=True)
            )
            # Positive margin means absolute convergence in this collision channel.
            family.append(
                min(
                    2 * (len(js) - 1)
                    + sp.Rational(sum(exps[i, j] for i, j in combinations(js, 2)), 36)
                    for js in cuts
                )
            )
        margins[tag] = sorted(family)
    return good, {tag: sorted(class_counts[tag].values()) for tag in good}, diff, margins


def diagnostics(v):
    model, *_ = A._model()
    screen = right_screen(model, v)
    assignments = right_screen(model, v, witnesses=True)
    glue = projected_reps(model, both=True)
    present = []
    for case, (support, _) in enumerate(ALT):
        zb = [(b, sum(v[j][1] for j in b) % 6) for b in zero_batches(v, support, 7)]
        assert zb == ([((13, 24, 37, 39, 42, 44, 51), 0)] if case == 0 else [])
        print("7 vacuum insertions with total charge 0:", zb)
        for ops in enumerate_f(v, support, 8):
            if screen(ops) != "allowed":
                continue
            assert case == 1
            present.append(ops)
            all_blocks = list(assignments(ops))
            blocks = Counter(
                tuple(i for i, (_, _, k) in enumerate(block) if not k) for block in all_blocks
            )
            assert len(blocks) == 56 and sum(blocks.values()) == 816
            print("source", ops, "fixed pictures:", len(blocks), "blocks:", sum(blocks.values()))
            good, families, diff, margins = diagonal_blocks(v, ops, glue, all_blocks)
            assert len(good) == (0 if ops[0] == 7 else 6)
            assert all(x == 6 for x in good.values())
            assert all(x == [6, 6] for x in families.values())
            assert all(
                len(d) == 1 and sorted(e for _, _, e in d[0]) == [-1] * 3 + [1] * 3
                for d in diff.values()
            )
            print("diagonal blocks:", good, "family sizes:", families)
            assert all(q == [sp.Rational(2, 3)] * 2 for q in margins.values())
            print("boundary margins:", margins)
            print("first off-diagonal:", next(iter(diff.values()), []))
            norms = list(left_norms(v, ops))
            assert Counter(len(js) for js, _ in norms) == {2: 28, 3: 56, 4: 35}
            minimum = {n: min(q for js, q in norms if len(js) == n) for n in (2, 3, 4)}
            assert all(q == sp.Rational(8, 3) for q in minimum.values())
            print("minimum left norms:", minimum)
    assert present == [
        (63, 8, 10, 18, 22, 35, 37, 70),
        (20, 8, 10, 18, 35, 37, 64, 70),
        (7, 10, 18, 22, 35, 37, 64, 70),
    ]


def check():
    y, spec = full_singlets()
    v = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    diagnostics(v)


if __name__ == "__main__":
    check()
