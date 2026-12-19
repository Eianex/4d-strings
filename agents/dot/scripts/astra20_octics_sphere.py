"""Odd packet involution and absence of massless poles in a R474 octic."""

from collections import Counter, defaultdict
from itertools import combinations

from astra20_cartan_filter import right_screen
from astra20_final_octics import PURE, A, T, full_singlets, sp
from astra20_remaining_invariants import SUPPORT
from astra20_right_cartan import CLASSES, H, projected_reps, shell
from astra20_right_ope import current_a2, current_d4, shell_a
from astra20_subtracted_sphere import add, pair
from astra20_support_a import scan

OPS = (0, 70, *PURE)
PERM = (70, 0, 44, 51, 65, 8, 19, 31)


def check(y, spec):
    model, *_ = A._model()
    v = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    glue = projected_reps(model, both=True)
    ja = {tuple(q) for q in current_a2()}
    jd = {tuple(q) for q in current_d4()}
    pairs = list(combinations(range(8), 2))
    pm = tuple(OPS.index(i) for i in PERM)
    assert all(pm[pm[i]] == i for i in range(8)) and pm[:2] == (1, 0)

    ll = sp.Matrix([v[i][0] for i in OPS]) / T.SCALE
    ll = ll * sp.Matrix(T.LF.tolist()) * ll.T
    assert ll * sp.ones(8, 1) == sp.zeros(8, 1) and list(ll.diagonal()) == [2] * 8
    assert all(ll[i, j] == ll[pm[i], pm[j]] for i, j in pairs)
    lg = tuple(ll[i, j] for i, j in pairs)

    # The first two vertices are the fermions, the third is the
    # scalar in picture -1, and all later vertices have picture 0.
    by_roots = defaultdict(dict)
    for block in right_screen(model, v, witnesses=True)(OPS):
        if any(k != int(i >= 3) for i, (_, _, k) in enumerate(block)):
            continue
        right, pc, scalars = [], [], []
        for i, ((h, q, k), j) in enumerate(zip(block, OPS, strict=True)):
            w, t, rb = v[j]
            ga, gd = glue(w, t)
            p = tuple(sp.Matrix.hstack(shell_a(t, ga), shell(t, CLASSES[gd], H)))
            spin = sp.Rational(int(i == 0) - int(i == 1), 2)
            he = sp.Rational(int(i < 2), 2)
            bare = (*p, *(u - he for u in rb), spin, spin, -1 + he)
            ins = (*(sp.Rational(u, 6) for u in q), *(-u for u in h), 0, 0, k)
            if k:
                assert pair(ins, bare) == 0
                assert (h == (0, 1, 0) and ins[:3] in ja) or (
                    h == (0, 0, 1) and ins[3:7] in jd
                )
                pc.append(ins)
                scalars.append(bare)
            right.append(add(bare, ins))
        assert len(pc) == 5
        assert tuple(sum(x) for x in zip(*right, strict=True)) == (*((0,) * 12), -2)
        assert all(pair(r, r) == 2 + 2 * r[-1] for r in right)
        rg = tuple(pair(right[i], right[j]) for i, j in pairs)
        parity = 0
        # All fixed vertices precede the movable ones; reorder full
        # bosonic picture-changing factors including the superghost.
        for i, j in combinations(range(5), 2):
            pv, cc = pair(scalars[i], pc[j]), pair(pc[i], pc[j])
            assert pv.is_integer and cc.is_integer
            parity += pv + (cc if pc[i] > pc[j] else 0)
        multiset = tuple(sorted(pc))
        assert rg not in by_roots[multiset]
        by_roots[multiset][rg] = (-1) ** (int(parity) % 2)

    assert len(by_roots) == 2
    first, second = by_roots.values()
    assert first == second and len(first) == 4 and sorted(first.values()) == [-1, -1, 1, 1]

    # |Q|^(2e), Q=(z0-z70)(z8-z44)/((z0-z8)(z70-z44)).
    # Q is invariant under the involution even before taking modulus.
    regulator = {(0, 1): 1, (2, 5): 1, (0, 2): -1, (1, 5): -1}
    assert {tuple(sorted((pm[i], pm[j]))): a for (i, j), a in regulator.items()} == regulator
    cuts = [
        c for k in (2, 3, 4) for c in combinations(range(8), k)
        if k < 4 or 0 in c
    ]
    ordinary, regulated = [], []
    for rg, sign in first.items():
        right = dict(zip(pairs, rg, strict=True))
        delta = {p: r - left for p, r, left in zip(pairs, rg, lg, strict=True)}
        assert all(x.is_integer for x in delta.values())
        assert all(sum(x for p, x in delta.items() if i in p) == 0 for i in range(8))
        reflected = tuple(right[tuple(sorted((pm[i], pm[j])))] for i, j in pairs)
        assert first[reflected] == -sign
        reversal = sum(
            delta[tuple(sorted((pm[i], pm[j])))] for i, j in pairs if pm[i] > pm[j]
        )
        assert reversal % 2 == 0

        exceptional = []
        for c in cuts:
            edges = list(combinations(c, 2))
            le = sum(ll[i, j] for i, j in edges)
            re = sum(right[i, j] for i, j in edges)
            margin = 2 * (len(c) - 1) + le + re
            if margin <= 0:
                exceptional.append((c, le, re, margin))
            else:
                ordinary.append(margin)
            shift = sum(regulator.get(p, 0) for p in edges)
            regulated.append(margin + sp.Rational(1, 12) * shift)
            # A logarithmic channel requires both integer descendant
            # levels to be nonnegative; angular momentum must match.
            nl, nr = 1 - len(c) - le, 1 - len(c) - re
            assert not (nl.is_integer and nr.is_integer and nl >= 0 and nr >= 0)
        assert exceptional == [((0, 1), -2, 0, 0)]
    assert min(ordinary) > 0 and min(regulated) > 0
    monomials, zero = scan(v, SUPPORT)
    scr = right_screen(model, v)
    assert Counter(scr(x) for x in monomials(10)) == {"Cartan": 4, "allowed": 1}
    decic = (2, *sorted((*PURE, 25, 37, 70)))
    assert [x for x in monomials(10) if scr(x) == "allowed"] == [decic]
    assert Counter(scr(x) for x in monomials(11)) == {"Cartan": 3}
    assert not zero(10) and not zero(11)
    print("Degree 10: one surviving source (2); degree 11: none.")
    print(
        "2 independent root multisets x 4 packets; each is odd.",
        "No massless cut; minimum other margin:", min(ordinary),
        "regulated margin at e=1/24:", min(regulated),
    )


if __name__ == "__main__":
    check(*full_singlets())
