# ruff: noqa: E501
"""Test of the exchange sign (task sign-fix): e62f_set_rules.Content.vector / exists and a2cubed_rank_tests.Tensors on toy multiplets, nothing read from outside.

Hidden group SU(2) (and SU(3) for one case). X = (weak 2, hidden 2), Y another one, A, B, C = hidden doublets without charge. W is a polynomial in commuting fields.
By hand: X X = Sym^2(2 x 2) = (3, 3) + (1, 1): the weak singlet comes with the hidden SINGLET.
  X X        1   component X1 X2                      (old programs: 0, dropped)
  X X A      0
  X X A A    0   because A A is a hidden triplet      (old: 1, wrongly allowed)
  X X A B    1   X1 X2 A1 B2 and X1 X2 A2 B1, not X1 X1 A2 B2   (old: 1, but the triplet: X1 X1 A2 B2 allowed)
  X X A A B B  1; X Y 1; X Y A 0; X Y A B 2; X Y A A 1
  D = (colour 3, hidden 2), T = (3, 1): D D D 0; D D T 1; D D T A B 1; T T T 0
  Q = (3, 2; 1), P another Q, L = (weak 2, 1): Q Q Q L 0; Q Q P L 1; Q Q Q X A 0
Then the same numbers from a second method: weights of the full symmetrised product under colour x weak x hidden (alternating sum over the Weyl groups).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/sm_exchange_test.py
"""

import itertools
from collections import Counter

import a2cubed_rank_tests as rt
import numpy as np
import sm_exchange as sx
from e62f_set_rules import Content

KIND = {"X": ((0, 0, 1), (1,)), "Y": ((0, 0, 1), (1,)), "A": ((0, 0, 0), (1,)), "B": ((0, 0, 0), (1,)), "C": ((0, 0, 0), (1,)), "D": ((1, 0, 0), (1,)), "T": ((1, 0, 0), (0,)),
        "Q": ((0, 1, 1), (0,)), "P": ((0, 1, 1), (0,)), "L": ((0, 0, 1), (0,)), "V": ((0, 0, 2), (1,)), "G": ((1, 1, 0), (0,)), "S": ((0, 0, 1), (2,))}  # fmt: skip
HAND = {"XX": 1, "XXA": 0, "XXAA": 0, "XXAB": 1, "XXAABB": 1, "XY": 1, "XYA": 0, "XYAB": 2, "XYAA": 1, "DDD": 0, "DDT": 1, "DDTAB": 1, "TTT": 0, "QQQL": 0, "QQPL": 1, "QQQXA": 0, "LL": 0}
OLD_HAND = {"XX": 0, "XXAA": 1, "XXAB": 1}
MORE = ["XXXX", "XXYY", "XXYYAB", "VV", "VVA", "VVAA", "VVV", "VVVAB", "GG", "GGG", "QQPLAB", "QPXA", "QQQPLLL", "XXABC", "DDDABC", "XXXXAABB", "DDTXXAA"]
NAMES = list(KIND)


def irrep(lab):
    e = sx.irrep(lab)
    h = np.diag(e[0] @ e[0].T - e[0].T @ e[0])
    return [((float(x),), (0,)) for x in np.rint(h)], e


class Factor:
    rank = 1
    irrep = staticmethod(irrep)


class Fields:
    factors = [Factor]
    mult = [{"id": n, "hid": (KIND[k][1],), "types": [(*KIND[k][0], 0)] * (KIND[k][1][0] + 1), "high": np.zeros((KIND[k][1][0] + 1, 22)), "sm": (*KIND[k][0], 0)} for n, k in enumerate(NAMES)]

    def split(self, i, c):
        return (int(c),)


def content():
    c = object.__new__(Content)
    c.d = {"mult": Fields.mult, "factors": [{"simple": [0], "irreps": {x: irrep(x) for x in ((0,), (1,), (2,))}}]}
    c.comp = [(i, h) for i, m in enumerate(Fields.mult) for h in range(len(m["high"]))]
    c.at = {x: j for j, x in enumerate(c.comp)}
    c.type = ["T" if any(m["sm"]) else "1" for m in Fields.mult for _ in m["high"]]
    c.slot, c.group, c.rows, c.large, c.yes, c.inv, c.rise, c.skip, c.no = {}, {}, {}, {}, {}, {}, {}, 0, 0
    c.hidden = np.array([[round(irrep(m["hid"][0])[0][h][0][0])] for m in Fields.mult for h in range(len(m["high"]))])
    return c


def monomials(c, word):
    legs = [[c.at[NAMES.index(k), h] for h in range(KIND[k][1][0] + 1)] for k in word]
    return [list(f) for f in itertools.product(*legs) if not c.hidden[list(f)].sum()]


def found(c, word):
    """Number of invariants of Content.vector: rank of (hidden invariant, Standard Model invariant) -> (monomial, invariant of the legs)."""
    labs = tuple(KIND[k][0] for k in word if any(KIND[k][0]))
    m = [sx.invariants(tuple(x[a:b] for x in labs)).shape[0] if labs else 1 for a, b in ((0, 2), (2, 3))]
    n = m[0] * m[1] if sx.matters(labs) else 1
    v = [c.vector(f) for f in monomials(c, word)]
    v = [x.reshape(-1, n, n) for x in v if x is not None and x.size]
    return int(np.linalg.matrix_rank(np.array([x.transpose(2, 0, 1).reshape(n, -1) for x in v]).reshape(-1, v[0].shape[0] * n), tol=1e-9)) if v else 0


def weyl(word):
    """Invariants of colour x weak x hidden SU(2) in the product of symmetric powers, from weights only."""
    def weights(k):
        a, b, t = KIND[k][0]
        e, w, h = sx.irrep((a, b)), sx.irrep((t,)), sx.irrep(KIND[k][1])
        co = [np.rint(np.diag(x @ x.T - x.T @ x)).astype(int) for x in e]
        we, hi = (np.rint(np.diag(x[0] @ x[0].T - x[0].T @ x[0])).astype(int) for x in (w, h))
        return [(int(p), int(q), int(r), int(s)) for p, q in zip(*co, strict=True) for r in we for s in hi]

    part = Counter({(0, 0, 0, 0): 1})
    for k, n in Counter(word).items():
        one = Counter(tuple(map(sum, zip(*z, strict=True))) for z in itertools.combinations_with_replacement(weights(k), n))
        new = Counter()
        for (x, a), (y, b) in itertools.product(part.items(), one.items()):
            new[tuple(map(sum, zip(x, y, strict=True)))] += a * b
        part = new
    # det(w), w(rho) - rho for SU(3) and SU(2) in Dynkin labels
    three = [(1, (0, 0)), (-1, (-2, 1)), (-1, (1, -2)), (1, (0, -3)), (1, (-3, 0)), (-1, (-2, -2))]
    two = [(1, 0), (-1, -2)]
    return sum(s * t * u * part[(*x, y, z)] for (s, x), (t, y), (u, z) in itertools.product(three, two, two))


def main():
    c = content()
    for word, n in HAND.items():
        got = found(c, word)
        ten = rt.Tensors(Fields(), 1)
        ids = tuple(sorted(NAMES.index(k) for k in word))
        key = sorted(word, key=NAMES.index)
        some = [f for f in monomials(c, key) if ten(ids, tuple(c.comp[j][1] for j in f))]
        yes = [f for f in monomials(c, key) if c.exists(f)]
        if sx.OLD:
            print(word, "old programs:", got, "by hand", n)
            assert got == OLD_HAND.get(word, got)
            continue
        assert got == n == weyl(word), (word, got, n, weyl(word))
        assert some == yes and bool(yes) == bool(n), (word, some, yes)
        print(word, "invariants", got, "components allowed", len(yes), "of", len(monomials(c, key)))
    if not sx.OLD:
        name = lambda f: tuple(c.comp[j][1] for j in f)  # noqa: E731
        assert {name(f) for f in monomials(c, "XXAB") if c.exists(f)} == {(0, 1, 0, 1), (0, 1, 1, 0), (1, 0, 0, 1), (1, 0, 1, 0)}
        x = [c.vector([c.at[0, a], c.at[0, b]]) for a, b in ((0, 1), (1, 0))]
        assert np.allclose(x[0], -x[1]) and np.abs(x[0]).max() > 1e-9
        for word in MORE:
            assert found(c, word) == weyl(word), (word, found(c, word), weyl(word))
            print(word, weyl(word), "in both counts")
    print("all right")


if __name__ == "__main__":
    main()
