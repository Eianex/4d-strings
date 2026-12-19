"""Direct 10/anti10 gauge-polynomial audit on the corrected unequal star.

No conclusion is drawn about unknown heavy W9 corrections or string amplitudes.
"""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement, permutations, product

import sympy as sp
from opus_b46_su9_normal_parallel import K
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import representative
from opus_b46_su9_star_quadratic import certificate
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_star_w9 import action, forms
from opus_b46_su9_w5_matched_triangles import EX, EXT, exterior
from opus_b46_su9_w7_invariants import invariant
from sympy.polys.rings import ring


def corrected(A, B, fs, d, D):
    R, e = ring("e", K)

    def cv(x):
        return R.ground_new(K.from_sympy(sp.sympify(x)))

    def trunc(x):
        return R.from_dict({a: c for a, c in x.items() if a[0] <= 2})

    def form(row, ix):
        return {a: v for a, v in zip(ix, row, strict=True) if v}

    dA = sp.Matrix(4, 4, [d[40 + 2 * i] for i in range(16)])
    dB = sp.Matrix(4, 4, [d[41 + 2 * i] for i in range(16)])
    D0 = dA + dB
    Dvis = -D0.trace() / 5
    a2 = sp.Matrix(4, 4, [D[40 + 2 * i] for i in range(16)])
    b2 = sp.Matrix(4, 4, [D[41 + 2 * i] for i in range(16)])
    D2 = a2 + b2
    Dvis2 = -D2.trace() / 5
    aVis = -dA.trace() / 5
    C0 = sp.eye(4).row(EX[0, 1, 2])
    dC = d[36:40, :].T
    Ai = exterior(tuple(A)).inv()
    M1 = -exterior(tuple(D0)) * Ai
    M2 = -exterior(tuple(D2)) * Ai + exterior(tuple(D0)) * Ai * exterior(tuple(dA)) * Ai
    Cs1 = dC + C0 * M1
    dC2 = D[36:40, :].T
    Cs2 = dC2 + dC * M1 + C0 * M2
    ixH = [tuple(i + 5 for i in t) for t in EXT]
    bg = {
        "t": form(
            [cv(x) + e * cv(y) + e**2 * cv(z) for x, y, z in zip(C0, dC, dC2, strict=True)], ixH
        ),
        "s": form(
            [cv(x) + e * cv(y) + e**2 * cv(z) for x, y, z in zip(C0, Cs1, Cs2, strict=True)], ixH
        ),
    }
    # Sum the flavor tensors BEFORE evaluating gauge contractions.
    tensor = defaultdict(lambda: R.zero)
    for t in orders():
        vv = []
        for f in t:
            vv.append(
                [cv(fs[f][j]) + e * cv(d[4 * f + j]) + e**2 * cv(D[4 * f + j]) for j in range(4)]
            )
        for i, j, k in product(range(4), repeat=3):
            v = trunc(vv[0][i] * vv[1][j] * vv[2][k])
            if v:
                tensor[i, j, k] += v
    tensor = {t: v for t, v in tensor.items() if v}
    print(
        "flavor tensor",
        len(tensor),
        "degree0",
        sum(bool(v.get((0,), K.zero)) for v in tensor.values()),
        "degree1",
        sum(bool(v.get((1,), K.zero)) for v in tensor.values()),
        flush=True,
    )
    E = [[cv(int(i == j)) for i in range(9)] for j in range(9)]
    T = [([E[k + 5] for k in t], c) for t, c in tensor.items()]
    av = [4, 4, 4, 8, 8]
    count = Counter()
    examples = []
    for vv in ((0, 1), (0, 3), (3, 4)):
        plus = tuple(i for i in range(5) if i not in vv)
        Mp = -3 * Dvis / sum(av[i] for i in plus)
        Mp2 = (
            -3 * Dvis2 / sum(av[i] for i in plus) + 9 * Dvis * aVis / sum(av[i] for i in plus) ** 2
        )
        vp = {"t": {plus: R.one}, "s": {plus: R.one + e * cv(Mp) + e**2 * cv(Mp2)}}
        I4 = sp.eye(4)
        AiM = (A + sum(av[i] for i in vv) * I4).inv()
        Bm = -(D0 + 2 * Dvis * I4) * AiM
        Bm2 = -(D2 + 2 * Dvis2 * I4) * AiM + (D0 + 2 * Dvis * I4) * AiM * (dA + 2 * aVis * I4) * AiM
        ixM = [vv + (j,) for j in range(5, 9)]
        for k in range(4):
            vm = {
                "t": {vv + (k + 5,): R.one},
                "s": form(
                    [cv(int(j == k)) + e * cv(Bm[k, j]) + e**2 * cv(Bm2[k, j]) for j in range(4)],
                    ixM,
                ),
            }
            for species in (("s", "t", "t", "t"), ("s", "s", "s", "t")):
                for ass in product(range(4), repeat=3):
                    val = R.zero
                    # Sum flavor tensor, then both placements of charged derivatives.
                    for i, j in permutations(range(4), 2):
                        forms = [bg[g] for g in species]
                        forms[i] = vp[species[i]]
                        forms[j] = vm[species[j]]
                        for vs, c in T:
                            val += c * invariant(forms, vs, ass)
                    assert not val.get((0,), K.zero), (vv, k, species, ass)
                    assert not val.get((1,), K.zero)
                    o = val.get((2,), K.zero)
                    if o:
                        count[vv, k] += 1
                        examples.append((vv, k, species, ass, K.to_sympy(o)))
            print("component", vv, k, "degree2 witnesses", count[vv, k], flush=True)
    assert not count
    print(
        "W7 direct 10-pair masses vanish through degree two on corrected representative",
        flush=True,
    )


def w9_direct():
    E, bg, ff = forms()
    A = sp.diag(4, 4, 4, 8, 8, 0, 0, 0, -28)
    for k, x in enumerate((1, 2, 3), 5):
        A[k, 8] = A[8, k] = x
    # 3 F slots 0..2; four C slots 3..6; A^2 on a single C
    decor = [(a, b, False) for a, b in combinations_with_replacement(range(7), 2)]
    decor += [(a, a, True) for a in range(3, 7)]
    # Slot relabeling covers all assignments, up to exterior sign.
    assigns = ((0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2))

    # cache vector and C decorations
    def cv(v, i, k, cross):
        if k == 0:
            return v
        if k == 1:
            return action(v, A)
        if cross:
            return action(v, A * A)
        return action(action(v, A), A)

    def fv(v, k):
        return (A**k) * v

    Fcache = {}
    for tri in orders():
        vs = ff(tri)
        for j in range(3):
            for k in range(3):
                Fcache[tri, j, k] = fv(vs[j], k)
    count = Counter()
    examples = []
    for vv in ((0, 1), (0, 3), (3, 4)):
        plus = {tuple(i for i in range(5) if i not in vv): 1}
        for k in range(5, 9):
            minus = {vv + (k,): 1}
            cache = {}
            for ix, v in enumerate((bg, plus, minus)):
                for n in range(3):
                    for cross in (False, True):
                        cache[ix, n, cross] = cv(v, ix, n, cross)
            for a, b, cross in decor:
                nn = [int(i == a) + int(i == b) for i in range(7)]
                for assign in assigns:
                    val = 0
                    for tri in orders():
                        vs = [Fcache[tri, i, nn[i]] for i in range(3)]
                        for i, j in permutations(range(4), 2):
                            fs = [
                                cache[1 if r == i else 2 if r == j else 0, nn[3 + r], cross]
                                for r in range(4)
                            ]
                            val += invariant(fs, vs, assign)
                    if val:
                        count[vv, k] += 1
                        examples.append((vv, k, (a, b, cross), assign, val))
            print("W9 all decorated candidate", vv, k, "nonzero", count[vv, k], flush=True)
    assert not count
    print("direct W9 decorated 10-mass candidates all vanish", flush=True)


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    d = args[0]
    D, _ = representative(*data, *args)
    corrected(*data[:3], d, D)
    w9_direct()
