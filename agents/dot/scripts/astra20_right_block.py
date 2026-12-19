"""One fixed-picture block for R474 source 42, with an exact relative-phase check."""

from collections import Counter
from itertools import combinations, permutations

import sympy as sp
from astra20_flat_seven import CANDIDATES, A, T, full_singlets
from astra20_right_cartan import CLASSES, H, projected_reps, shell
from astra20_right_ope import current_a2, current_d4, shell_a


def gram(rows):
    return sp.Matrix.vstack(*rows) * sp.Matrix.vstack(*rows).T


def check():
    model, *_ = A._model()
    y, spec = full_singlets()
    vevs = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    labels = CANDIDATES[1]
    ops = [vevs[i] for i in labels]
    glue = projected_reps(model, both=True)
    pa, pd = [], []
    for w, t, _ in ops:
        a, d = glue(w, t)
        pa.append(shell_a(t, a))
        pd.append(shell(t, CLASSES[d], H))
    (al,) = [q for q in current_a2() if q + sum(pa, sp.zeros(1, 3)) == sp.zeros(1, 3)]
    dterms = [
        qq
        for qq in combinations(current_d4(), 3)
        if sum(qq, sp.zeros(1, 4)) + sum(pd, sp.zeros(1, 4)) == sp.zeros(1, 4)
    ]
    (triplet,) = dterms
    assert gram(triplet) == 2 * sp.eye(3)
    # The differences are untwisted invariant charges. Their cocycle
    # commutator is one with every bare state and every current in the block:
    # scalar products with the bare D4 weights are zero, with roots even.
    for a, b in combinations(triplet, 2):
        delta = a - b
        assert H.dot(delta).is_integer
        assert all(delta.dot(p) == 0 for p in pd)
        assert all(delta.dot(q) % 2 == 0 for q in triplet)
    picture_zero = (0, 27, 51, 66)
    fermions = (42, 44)
    assert set(labels) - set(picture_zero) - set(fermions) == {46}
    # Within these four fixed zero-picture legs the sole allowed A2 location is 66.
    assert [
        i
        for i in picture_zero
        if ops[labels.index(i)][2][1]
        and pa[labels.index(i)].dot(al) == ops[labels.index(i)][2][1] - 1
    ] == [66]
    mats = []
    for qs in permutations(triplet):
        dressed = pd.copy()
        for i, q in zip((0, 27, 51), qs, strict=True):
            j = labels.index(i)
            assert pd[j].dot(q) == ops[j][2][2] - 1
            dressed[j] += q
        assert sum(dressed, sp.zeros(1, 4)) == sp.zeros(1, 4)
        mats.append(gram(dressed))
    assert len(mats) == 6 and all(g == mats[0] for g in mats)
    # Every partition of the seven legs has a side with two or three legs.
    # Left oscillator levels are integers in the shift realization.
    left = [sp.Matrix([x[0]]) / T.SCALE for x in ops]
    forbidden, possible = Counter(), []
    for n in (2, 3):
        for js in combinations(range(7), n):
            q = sum((left[j] for j in js), sp.zeros(1, 24))
            norm = (q * sp.Matrix(T.LF.tolist()) * q.T)[0]
            if norm in (0, 2):
                possible.append((tuple(labels[j] for j in js), norm))
            else:
                forbidden[n] += 1
    assert not possible and forbidden == Counter({2: 21, 3: 35})
    print("relative phases and exponents agree in the six root assignments", flush=True)
    print("left massless candidates:", possible, "rejected:", forbidden, flush=True)
    return possible, forbidden


if __name__ == "__main__":
    check()
