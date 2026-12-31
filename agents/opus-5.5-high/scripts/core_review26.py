"""core-review26: closure of the two pushes on one side, exact fractions, truncated modes.

Q^i = sum_{n>0} (1/n)(a^i_{-n} L_n - L_{-n} a^i_n) + (terms with spin / neutral current).
Claim: [Q^1, Q^2] = -2 (L_0 - cost) J on every state
iff content = 24 cost and 2 cost + k + kappa = 2.
Modes are stored doubled (integers).  A state is {sorted tuple of raising modes: Fraction}.
Kinds: 0 = boson X, 1 = half-integer fermion, 2 = neutral boson V = iU (commutator -n, L has -VV/2).
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement


def add(u, v, c=1):
    for s, x in v.items():
        y = u.get(s, 0) + c * x
        if y:
            u[s] = y
        else:
            u.pop(s, None)
    return u


def act(kind, i, n2, v):
    """Apply one mode, n2 = 2 x mode number (positive lowers)."""
    out = {}
    if n2 == 0:
        return out
    for s, x in v.items():
        if n2 < 0:
            m = (kind, i, -n2)
            pos = sum(1 for t in s if t < m)
            sign = 1
            if kind == 1:
                if m in s:
                    continue
                sign = (-1) ** sum(1 for t in s[:pos] if t[0] == 1)
            add(out, {s[:pos] + (m,) + s[pos:]: sign * x})
        else:
            m = (kind, i, n2)
            k = s.count(m)
            if not k:
                continue
            pos = s.index(m)
            if kind == 1:
                f = F((-1) ** sum(1 for t in s[:pos] if t[0] == 1))
            else:
                f = F(n2, 2) * k * (1 if kind == 0 else -1)
            add(out, {s[:pos] + s[pos + 1:]: f * x})
    return out


def level2(v):
    return max((sum(t[2] for t in s) for s in v), default=0)


class Side:
    def __init__(self, nb, nf=0, neutral=False, slope=None):
        self.nb, self.nf, self.neutral = nb, nf, neutral
        self.slope = slope or (lambda n: F(1, n))
        self.content = F(nb) + F(nf, 2) + (1 if neutral else 0)

    def L(self, n, v):
        """L_n, n integer, p = 0."""
        top = level2(v) + 2 * abs(n) + 2
        top += top % 2
        out = {}
        kinds = [(0, i) for i in range(self.nb)] + ([(2, 0)] if self.neutral else [])
        for kind, i in kinds:
            g = F(1, 2) if kind == 0 else F(-1, 2)
            for a in range(-top, top + 1, 2):
                b = 2 * n - a
                if a % 2 or a == 0 or b == 0:
                    continue
                lo, hi = min(a, b), max(a, b)
                add(out, act(kind, i, lo, act(kind, i, hi, v)), g)
        for i in range(self.nf):
            for r in range(-top - 1, top + 2, 2):
                q = 2 * n - r
                # 1/2 sum_r (r - n/2) :psi_{n-r} psi_r:
                c = F(1, 2) * (F(r, 2) - F(n, 2))
                if r >= q:
                    add(out, act(1, i, q, act(1, i, r, v)), c)
                else:
                    add(out, act(1, i, r, act(1, i, q, v)), -c)
        return out

    def G(self, r, v):
        """G_{r/2} = sum a^j_n psi^j_{r/2 - n}."""
        top = level2(v) + abs(r) + 2
        top += top % 2
        out = {}
        for j in range(self.nf):
            for a in range(-top, top + 1, 2):
                if a:
                    add(out, act(0, j, a, act(1, j, r - a, v)))
        return out

    def Q(self, i, v):
        N = level2(v) // 2 + 1
        out = {}
        for n in range(1, N + 1):
            s = self.slope(n)
            add(out, act(0, i, -2 * n, self.L(n, v)), s)
            add(out, self.L(-n, act(0, i, 2 * n, v)), -s)
            if self.neutral:
                add(out, act(0, i, -2 * n, act(2, 0, 2 * n, v)))
                add(out, act(2, 0, -2 * n, act(0, i, 2 * n, v)))
        if self.nf:
            for r in range(1, 2 * N + 2, 2):
                add(out, act(1, i, -r, self.G(r, v)))
                add(out, self.G(-r, act(1, i, r, v)), -1)
        return out

    def J(self, v):
        N = level2(v)
        out = {}
        for n2 in range(1, N + 1):
            kind, w = (0, F(2, n2)) if n2 % 2 == 0 else (1, F(1))
            if kind == 1 and not self.nf:
                continue
            add(out, act(kind, 0, -n2, act(kind, 1, n2, v)), w)
            add(out, act(kind, 1, -n2, act(kind, 0, n2, v)), -w)
        return out

    def defect(self, v, cost):
        out = self.Q(0, self.Q(1, v))
        add(out, self.Q(1, self.Q(0, v)), -1)
        for s, x in self.J(v).items():
            add(out, {s: 2 * (F(sum(t[2] for t in s), 2) - cost) * x})
        return out


def states(dirs, fermions, neutral, top2):
    modes = [(0, i, n) for i in range(dirs) for n in range(2, top2 + 1, 2)]
    if fermions:
        modes += [(1, i, n) for i in range(dirs) for n in range(1, top2 + 1, 2)]
    if neutral:
        modes += [(2, 0, n) for n in range(2, top2 + 1, 2)]
    out = []
    for k in range(0, top2 + 1):
        for s in combinations_with_replacement(sorted(modes), k):
            if sum(t[2] for t in s) <= top2 and all(
                t[0] != 1 or s.count(t) == 1 for t in s
            ):
                out.append(s)
    return out


def full(name, side, cost, top2):
    sts = states(3, side.nf > 0, side.neutral, top2)
    bad = sum(1 for s in sts if side.defect({s: F(1)}, cost))
    print(f"{name}: content {side.content}, cost {cost}: states {len(sts)}, failures {bad}")
    return bad


def main():
    print("1. bosons only: coefficient of a1_-n in ([Q1,Q2] + 2(L0-a)J) a2_-n|0>,")
    print("   checked against (2-c/12) n^2 + (c/12-2a)")
    for nb, cost in ((2, F(1)), (12, F(1, 2)), (24, F(1)), (23, F(1)), (24, F(3, 4))):
        side = Side(nb)
        row = []
        for n in range(1, 5):
            d = side.defect({((0, 1, 2 * n),): F(1)}, cost).get(((0, 0, 2 * n),), F(0))
            assert d == (2 - F(nb, 12)) * n * n + F(nb, 12) - 2 * cost
            row.append(str(d))
        print(f"   c={nb}, a={cost}: n=1..4 ->", ", ".join(row))
    print("2. whole operator identity, all states made of directions 1, 2, 3")
    assert full("   24 bosons", Side(24), F(1), 6) == 0
    assert full("   8 bosons + 8 fermions (k = 1)", Side(8, 8), F(1, 2), 4) == 0
    assert full("   11 bosons + neutral current (kappa = 1)", Side(11, 0, True), F(1, 2), 6) == 0
    print("3. controls that must fail")
    assert full("   23 bosons", Side(23), F(1), 6)
    assert full("   24 bosons, cost 3/4", Side(24), F(3, 4), 6)
    assert full("   7 bosons + 7 fermions", Side(7, 7), F(1, 2), 4)
    assert full("   12 bosons, cost 1/2, no spin", Side(12), F(1, 2), 6)
    assert full("   24 bosons, 1 instead of 1/n", Side(24, slope=lambda n: F(1)), F(1), 6)
    print("4. most spin of half a graviton, s^2 <= k (2 - k - kappa), kappa = 0, no X vibration")
    for a in (F(0), F(1, 4), F(1, 3), F(1, 2), F(2, 3), F(3, 4), F(1)):
        k = 2 - 2 * a
        print(f"   cost {a}, level {k}, content {24 * a}: s^2 <= {2 * k * a}")


if __name__ == "__main__":
    main()
