"""One fixed-star W22 invariant and necessary right-picture checks.

No equality of Wilsonian coefficients with a gauge polynomial is assumed.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product

import sympy as sp
from opus_b46_su9_flat import A, B, add, neg
from opus_b46_su9_star_all_flavors import ASS
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_star_w9 import action
from opus_b46_su9_w5_screens import helper
from opus_b46_su9_w7_invariants import contract, wed

# (class of F, power of A dressing it), in contraction order.
LEGS = (
    (),
    ((2, 0),),
    ((0, 0), (1, 0)),
    ((0, 1), (2, 0)),
    ((0, 0), (1, 0)),
    ((1, 0), (2, 0)),
    ((2, 0), (0, 0), (1, 0)),
)


def sign(p):
    return (-1) ** sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))


def gauge(vv=(0, 1), edges=(1, 2, 3), reverse=None):
    """Hessian with one C_s, six C_t; all three adjoints A_s."""
    adj = sp.diag(4, 4, 4, 8, 8, 0, 0, 0, -28)
    if reverse is None:
        reverse = edges
    for k, (x, y) in enumerate(zip(edges, reverse, strict=True), 5):
        adj[k, 8], adj[8, k] = x, y
    ident = sp.eye(9)
    fs = [[tuple(op[:, j]) for j in range(5, 8)] for op in (ident, adj)]
    bg = {(5, 6, 7): 1}
    plus = {tuple(i for i in range(5) if i not in vv): 1}
    result = []
    for k in range(5, 9):
        minus = {vv + (k,): 1}
        maps = [(v, action(v, adj)) for v in (bg, plus, minus)]
        acc = 0
        for p in permutations(range(3)):
            for i, j in permutations(range(7), 2):
                if LEGS[i] or len(LEGS[j]) > 1:
                    continue
                z = {(): 1}
                for slot, ls in enumerate(LEGS):
                    f = maps[1 if slot == i else 2 if slot == j else 0][int(slot in (3, 4))]
                    for leg, power in ls:
                        f = contract(f, fs[power][p[leg]])
                    z = wed(z, f)
                acc += sign(p) * z.get(tuple(range(9)), 0)
        result.append(sp.expand(acc))
    return result


def representation_check(saved, mom):
    """Justify replacing each charged or root component by its momentum class."""
    q, _ = helper(saved)
    w = saved[5]
    ha = (F(-1, 2), F(0), F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))
    cartan = (0,) * 14
    for g in (A, B):
        assert len(mom[g, cq, ha]) == len(mom[g, cartan, ha]) == 1
        for vv in ((0, 1), (0, 3), (3, 4)):
            cp = q(neg(add(*(w[i] for i in range(5) if i not in vv))))
            assert mom[g, cp, ha] == mom[g, cq, ha]
            for k in range(5, 8):
                cm = q(neg(add(*(w[i] for i in vv + (k,)))))
                assert mom[g, cm, ha] == mom[g, cq, ha]
                for i, j in ((k, 8), (8, k)):
                    root = q(add(w[i], neg(w[j])))
                    assert set(mom[g, root, ha]) == set(mom[g, cartan, ha])
                # Surviving monomial x_k times x_l y_l has just this
                # net adjoint weight, for every l. No spectator deficit.
                assert not any(
                    add(
                        cp,
                        cm,
                        *([cq] * 5),
                        q(add(w[k], neg(w[8]))),
                        *[q(w[i]) for i in (5, 6, 7)] * 4,
                    )
                )

    fam = [(g, s, r) for (g, s, r), c in saved[4].items() if c["9"]]
    signatures = set()
    for tri in orders():
        sig = []
        charges = []
        for f in tri:
            g, s, r = fam[f]
            h = tuple(x - F(1, 2) for x in r)
            weight = q(add(w[5 + ASS[f]], s))
            assert len(mom[g, weight, h]) == 1
            sig.append((h, next(iter(mom[g, weight, h]))))
            charges.append(q(s))
        assert not any(add(*charges))
        signatures.add(tuple(sig))
    assert len(signatures) == 6
    print("charged C, adjoint roots and six TRI: exact right-momentum labels", flush=True)


def right_inputs(saved, right, mom, ncs, na, tri):
    from strings4d.front_a3 import Z6II_V
    # isort: split
    from strings4d.leech import short_vectors_exact

    q, _ = helper(saved)
    _, _, _, _, tab, w, _ = saved
    _, gg, _, _, _, _, rb, hr = right[0]
    rg = -rb * gg * rb.T
    hh = hr * gg * rb.T * (rb * gg * rb.T).inv()
    roots = [
        tuple(v) + (0,) * 4
        for v in short_vectors_exact(rg[:2, :2].tolist(), 2)
        if (sp.Matrix([v]) * rg[:2, :2] * sp.Matrix(v))[0] == 2
    ] + [
        (0,) * 2 + tuple(v)
        for v in short_vectors_exact(rg[2:, 2:].tolist(), 2)
        if (sp.Matrix([v]) * rg[2:, 2:] * sp.Matrix(v))[0] == 2
    ]
    currents = [
        (i, int(s), tuple(int(v) for v in root))
        for i, s in product(range(3), (-1, 1))
        for root in roots
        if bool(any(root[:2])) == (i == 1)
        if (-(sp.Matrix([root]) * rg * hh.T)[0] + s * Z6II_V[1 + i]) % 1 == 0
    ]
    assert Counter((i, s) for i, s, _ in currents) == {
        (i, s): n for i, n in enumerate((5, 3, 6)) for s in (-1, 1)
    }
    fam = [(g, s, r) for (g, s, r), c in tab.items() if c["9"]]
    ha = (F(-1, 2), F(0), F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))
    legs = (
        [(A, cq, ha)] * ncs
        + [(B, cq, ha)] * (7 - ncs)
        + [(A, (0,) * 14, ha)] * na
        + [(B, (0,) * 14, ha)] * (3 - na)
    )
    for f in tri:
        j = 5 + ASS[f]
        g, s, r = fam[f]
        legs += [(g, q(add(w[j], s)), tuple(x - F(1, 2) for x in r))] * 4
    assert sum(g[0] for g, _, _ in legs) % 6 == sum(g[1] for g, _, _ in legs) % 2 == 0
    assert len(legs) == 22
    ps = [next(iter(mom[v])) for v in legs]
    assert all(len(mom[v]) == 1 for v in legs)
    hneed = [-1 - sum(h[i] for _, _, h in legs) for i in range(3)]
    pneed = [-sum(p[i] for p in ps) for i in range(6)]
    assert all(int(x) == x for x in hneed + pneed)
    opts = [
        [
            (i, s, root)
            for i, s, root in currents
            if (sp.Matrix([p]) * rg * sp.Matrix(root))[0] == -1 - s * leg[2][i]
        ]
        for leg, p in zip(legs, ps, strict=True)
    ]
    return opts, list(map(int, hneed + pneed))


def right_screen(saved, right, mom):
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp

    representation_check(saved, mom)
    count = 0
    for tri, na, ncs in product(orders(), range(4), range(8)):
        if (na + ncs) % 2:
            continue
        opts, need = right_inputs(saved, right, mom, ncs, na, tri)
        groups = list(Counter(tuple(x) for x in opts).items())
        entries = [(j, i, s, p) for j, (row, _) in enumerate(groups) for i, s, p in row]
        cols = [
            [
                1,
                *[s * int(i == k) for k in range(3)],
                *p,
                *[int(j == k) for k in range(len(groups))],
            ]
            for j, i, s, p in entries
        ]
        # An integer certificate of infeasibility in a frequent simple case:
        # otherwise use MILP only to propose a witness, not to prove a veto.
        capacities = [n for _, n in groups]
        if sum(n for row, n in groups if row) < 19:
            print("distinct-leg capacity veto", (tri, na, ncs), capacities, flush=True)
            continue
        mat = np.array(cols, dtype=int).T
        tar = [19, *need]
        fit = milp(
            np.zeros(len(cols)),
            integrality=np.ones(len(cols)),
            bounds=Bounds(0, np.inf),
            constraints=LinearConstraint(
                mat, [*tar, *[0 for _ in capacities]], [*tar, *capacities]
            ),
        )
        if fit.x is None:
            print("no MILP witness (not exact veto)", (tri, na, ncs), need, flush=True)
            continue
        wit = np.rint(fit.x).astype(int)
        assert np.all(wit >= 0)
        data = mat @ wit
        assert list(data[:10]) == tar and all(data[10:] <= capacities)
        count += 1
        print(
            "exact 19-distinct-leg witness",
            (tri, na, ncs),
            need,
            [(lab, int(n)) for lab, n in zip(entries, wit, strict=True) if n],
            flush=True,
        )

    assert count == 96


def tree18_types():
    """Unordered vertex types (F/3,X,(C-1)/3), at the W18 lower bound."""
    types = [
        (f, x, c)
        for f, x, c in product(range(5), range(7), range(2))
        if (f + x) % 3 == 1
        if 3 * f + x + 1 + 3 * c + 1 - c >= 5
        if (f, x, c) != (1, 0, 0)  # Q5 leaf, identically zero at fixed F,A,B
    ]
    surviving = [
        ts
        for v in range(1, 8)
        for ts in combinations_with_replacement(types, v)
        if tuple(map(sum, zip(*ts, strict=True))) == (4, v - 1, 2)
    ]
    assert surviving == [
        ((0, 1, 1), (4, 0, 1)),
        ((1, 0, 1), (3, 1, 1)),
        ((0, 1, 1), (0, 1, 1), (4, 0, 0)),
        ((0, 1, 1), (1, 0, 1), (3, 1, 0)),
        ((1, 0, 1), (1, 0, 1), (2, 2, 0)),
    ]
    print("W18 equality candidates after excluding Q5 leaves:", surviving)


def tree20_types():
    types = [
        (f, x, c, a)
        for f, x, c, a in product(range(5), range(9), range(3), range(9))
        if (f + x) % 3 == 1 and (1 + 3 * c + a) % 2 == 0
        if 5 <= 3 * f + x + 1 + 3 * c + a <= 20
        if (f, x, c, a) != (1, 0, 0, 1)
    ]

    def count(n, target, lo=0, prefix=()):
        if not n:
            if not any(target):
                yield prefix
            return
        for i, t in enumerate(types[lo:], lo):
            r = tuple(a - b for a, b in zip(target, t, strict=True))
            if min(r) >= 0:
                yield from count(n - 1, r, i, prefix + (t,))

    survivors = []
    for v in range(2, 9):
        for ts in count(v, (4, v - 1, 2, v)):
            # An annihilating leaf must have at least two edges.
            inbound = sum(
                max(0, (2 if t in ((0, 1, 1, 0), (1, 0, 1, 0)) else 1) - t[1]) for t in ts
            )
            if inbound <= v - 1:
                survivors.append(ts)
    assert len(survivors) == 13
    # F12 roots (C1 or C4), and F9 X C1 A, vanish identically
    # at fixed F and block adjoints. Only P14 feeds F3 roots.
    remaining = [
        ts
        for ts in survivors
        if not any(f == 4 or (f, x, c, a) == (3, 1, 0, 1) for f, x, c, a in ts)
    ]
    assert remaining == [
        ((1, 0, 1, 2), (3, 1, 1, 0)),
        ((0, 1, 0, 3), (1, 0, 1, 0), (3, 1, 1, 0)),
        ((0, 1, 1, 0), (1, 0, 0, 3), (3, 1, 1, 0)),
    ]
    print("W20 equality types: 13 after leaf filter, three with the P14 jet", flush=True)


def spectrum_screen():
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom, _ = rebuild(with_shift=True)
    right_screen(saved, right, mom)


if __name__ == "__main__":
    x, y, z, u, v, w = sp.symbols("x y z u v w")
    expected = [x * (z * w - y * v), y * (x * u - z * w), z * (y * v - x * u), 0]
    for vv in ((0, 1), (0, 3), (3, 4)):
        assert gauge(vv, (x, y, z), (u, v, w)) == [sp.expand(e) for e in expected]
    print("W22 exact nonzero gauge Hessian", gauge())
    tree18_types()
    tree20_types()
    import sys

    if "--right" in sys.argv:
        spectrum_screen()
