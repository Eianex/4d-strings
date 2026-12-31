"""core-lean3: the hypotheses of lean/FourDStrings/CorePush.lean, tested on three known sides.

Lean proves "hypotheses => equation of step 1".  It does not prove that operators with those
brackets exist.  Here every bracket of `Brackets`, the form of the push and the two turn rules of
`J` are applied, with exact fractions, to all low states of 24 bosons, of 8 bosons + 8 fermions and
of 11 bosons + a neutral current.  A wrong sign in Lean would show up here as a failure.

i S^{ij} and i U are stored (real):  T^{ij} = i S^{ij} = sum_r psi^i_{m-r} psi^j_r,  V = i U.
"""
from fractions import Fraction as F

from core_review26 import Side, act, add, level2, states


def comb(*pairs):
    out = {}
    for c, v in pairs:
        add(out, v, c)
    return out


def a(i, n, v):
    return act(0, i, 2 * n, v)


def V(n, v):
    return act(2, 0, 2 * n, v)


def T(i, j, m, v):
    """i S^{ij}_m; for i != j the two fermion modes anticommute, no ordering is needed."""
    out = {}
    if i == j:
        return out
    top = level2(v) + 2 * abs(m) + 1
    for r in range(-top - (top + 1) % 2, top + 2, 2):
        add(out, act(1, i, 2 * m - r, act(1, j, r, v)))
    return out


def check(name, side, cost, k, kap, top2):
    sts = states(3, side.nf > 0, side.neutral, top2)
    n_of = {}

    def test(label, *pairs):
        bad, tot = n_of.get(label, (0, 0))
        n_of[label] = (bad + bool(comb(*pairs)), tot + 1)

    modes = (-2, -1, 1, 2)
    for s in sts:
        v = {s: F(1)}
        for m in modes:
            for n in modes:
                d = v if m + n == 0 else {}
                for i in (0, 1):
                    for j in (0, 1):
                        test("aa", (1, a(i, m, a(j, n, v))), (-1, a(j, n, a(i, m, v))),
                             (-m * (i == j), d))
                    test("La", (1, side.L(m, a(i, n, v))), (-1, a(i, n, side.L(m, v))),
                         (n, a(i, m + n, v)))
                low = side.L(m + n, v)
                test("LL", (1, side.L(m, side.L(n, v))), (-1, side.L(n, side.L(m, v))),
                     (n - m, low), (-side.content / 12 * (m**3 - m), d))
                if side.neutral:
                    # [U, U] = kappa m, so [V, V] = -kappa m
                    test("UU", (1, V(m, V(n, v))), (-1, V(n, V(m, v))), (kap * m, d))
                    test("LU", (1, side.L(m, V(n, v))), (-1, V(n, side.L(m, v))), (n, V(m + n, v)))
                    test("Ua", (1, V(m, a(0, n, v))), (-1, a(0, n, V(m, v))))
                if side.nf:
                    test("SS", (1, T(0, 1, m, T(0, 1, n, v))), (-1, T(0, 1, n, T(0, 1, m, v))),
                         (k * m, d))
                    test("Santi", (1, T(0, 1, m, v)), (1, T(1, 0, m, v)))
                    test("Sa", (1, T(0, 1, m, a(1, n, v))), (-1, a(1, n, T(0, 1, m, v))))
            test("turn", (1, side.J(a(1, m, v))), (-1, a(1, m, side.J(v))), (-1, a(0, m, v)))
            test("turn", (1, side.J(a(0, m, v))), (-1, a(0, m, side.J(v))), (1, a(1, m, v)))
        # the push as Lean writes it (its R is zero here)
        for i in (0, 1):
            rhs = {}
            for m in range(1, level2(v) // 2 + 2):
                add(rhs, a(i, -m, side.L(m, v)), F(1, m))
                add(rhs, side.L(-m, a(i, m, v)), -F(1, m))
                for j in range(side.nf):
                    add(rhs, a(j, -m, T(i, j, m, v)))
                    add(rhs, T(i, j, -m, a(j, m, v)))
                if side.neutral:
                    add(rhs, a(i, -m, V(m, v)))
                    add(rhs, V(-m, a(i, m, v)))
            test("push", (1, side.Q(i, v)), (-1, rhs))
        test("relativity", (1, side.defect(v, cost)))
    print(f"{name}: {len(sts)} states; failures / tests:",
          ", ".join(f"{x} {b}/{t}" for x, (b, t) in n_of.items()))
    return sum(b for b, _ in n_of.values())


if __name__ == "__main__":
    assert check("24 bosons, cost 1", Side(24), F(1), 0, 0, 4) == 0
    assert check("8 + 8, cost 1/2, k = 1", Side(8, 8), F(1, 2), 1, 0, 3) == 0
    neutral = Side(11, 0, True)
    assert check("11 + neutral current, cost 1/2, kappa = 1", neutral, F(1, 2), 0, 1, 4) == 0
