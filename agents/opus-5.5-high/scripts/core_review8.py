"""Independent exact check for core-review8 (point 1): which strings obey Zero.

Left side E8 x E8 with a shift V of order N and a symmetric torus turn; class k
starts at -1 + sum t(1-t)/2 + |kV + lattice|^2/2.  All shifts are listed by Kac
labels, the shortest vector of a class is found in the affine alcove.  Exact.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product

EDGES = [(0, 2), (2, 3), (1, 3), (3, 4), (4, 5), (5, 6), (6, 7)]  # Bourbaki E8
MARKS = (2, 3, 4, 6, 5, 4, 3, 2)
CARTAN = [[2 if i == j else -int((min(i, j), max(i, j)) in EDGES) for j in range(8)]
          for i in range(8)]


def inverse(m):
    n = len(m)
    a = [[F(x) for x in r] + [F(i == j) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        a[c] = [x / a[c][c] for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                a[r] = [x - a[r][c] * y for x, y in zip(a[r], a[c], strict=True)]
    return [r[n:] for r in a]


INV = [[int(x) for x in r] for r in inverse(CARTAN)]
# labels of the highest root
THETA = [sum(CARTAN[i][j] * MARKS[j] for j in range(8)) for i in range(8)]


@lru_cache(None)
def shortest(lab, n):
    """n^2 * (shortest norm) of the class with Dynkin labels lab/n."""
    a = list(lab)
    while True:
        for i in range(8):
            if a[i] < 0:
                x = a[i]
                a = [a[j] - x * CARTAN[i][j] for j in range(8)]
                break
        else:
            over = sum(m * x for m, x in zip(MARKS, a, strict=True)) - n
            if over <= 0:
                return sum(a[i] * INV[i][j] * a[j] for i in range(8) for j in range(8))
            a = [a[j] - over * THETA[j] for j in range(8)]


def shifts(n):
    def rec(i, left):
        if i == 8:
            yield ()
            return
        for x in range(left // MARKS[i] + 1):
            for r in rec(i + 1, left - x * MARKS[i]):
                yield (x,) + r
    return list(rec(0, n))


def psi(n):
    r = F(n)
    for p in range(2, n + 1):
        if n % p == 0 and all(p % q for q in range(2, p)):
            r *= 1 + F(1, p)
    return int(r)


def torus(turn, m, k):
    return sum((F(k * a % m, m) * (1 - F(k * a % m, m)) / 2 for a in turn), F(0))


def right_start(turn, m, k=1):
    """Lowest right energies (vector class, spinor class) of the k-th class."""
    th = [F(0)] + [F(k * a, m) for a in turn] + [F(0)] * (3 - len(turn))
    best = []
    for half in (0, 1):
        e = min(sum((x + t) ** 2 for x, t in zip(r, th, strict=True))
                for r in product([F(j) + F(half, 2) for j in range(-3, 3)], repeat=4)
                if (sum(r) - 1 + half) % 2 == 0)
        best.append(e / 2 - F(1, 2) + torus(turn, m, k))
    return best


def scan(name, turn, m, n):
    d = 10 - 2 * len(turn)
    vs = shifts(n)
    e_r = right_start(turn, m)[1]
    good = kept = 0
    ex = None
    table = {v: [shortest(tuple(k * x for x in v), n) for k in range(1, n)] for v in vs}
    tor = [torus(turn, m, k) for k in range(1, n)]
    for i, v in enumerate(vs):
        for w in vs[i:]:
            low = [-1 + t + F(a + b, 2 * n * n)
                   for t, a, b in zip(tor, table[v], table[w], strict=True)]
            if (n * (low[0] - e_r)).denominator != 1:
                continue
            good += 1
            if min(low) >= 0:
                kept += 1
                ex = ex or (v, w, [str(x) for x in low])
    print(f"{name}: D={d} N={n} ways={psi(n)} share={F((d - 2) * psi(n), 24)} "
          f"level-matched={good} obey Zero={kept} example={ex}")
    return kept


def main():
    print("ways to close:", {n: psi(n) for n in range(1, 17)})
    print("new prime after the sign:", {p: psi(2 * p) for p in (3, 5, 7, 11)})
    print("-- with the sign as a power of the operation")
    for a in [("sign", (), 1, 2), ("half, D=8", (1,), 2, 4), ("third, D=8", (1,), 3, 6),
              ("(1,2)/3", (1, 2), 3, 6), ("half x3", (1, 1, 1), 2, 4),
              ("third x3", (1, 1, 1), 3, 6), ("(1,1,1)/4", (1, 1, 1), 4, 8),
              ("(1,2,2)/4", (1, 2, 2), 4, 8)]:
        scan(*a)
    print("-- without the sign (Own step removed)")
    scan("third, no sign, D=8", (2,), 3, 3)
    scan("half x2, no sign, D=6", (1, 1), 2, 2)
    print("right starts (vector, spinor):", {t: [str(x) for x in right_start(t[0], t[1])] for t in
          [((2,), 3), ((1, 1), 2), ((1, 1, 1), 4), ((1, 2, 2), 4)]})
    print("-- two commuting operations: sign s and half turn h of two planes, D=6 (One removed)")
    # E8 labels: d1 norm 4, v1 root; v2, d2 norm 4; exact search in E8/2E8
    vecs = [x for x in product((0, 1), repeat=8) if any(x)]
    q = {x: shortest(x, 2) for x in vecs}

    def add(x, y):
        return tuple((i + j) % 2 for i, j in zip(x, y, strict=True))
    v1 = next(x for x in vecs if q[x] == 2)
    d1 = next(x for x in vecs if q[x] == 4 and x != v1 and q[add(x, v1)] == 4)
    v2 = next(x for x in vecs if q[x] == 4)
    d2 = next(x for x in vecs if q[x] == 4 and x != v2 and q[add(x, v2)] == 2)
    cases = [("s", d1, d2, ()), ("h", v1, v2, (1, 1)), ("sh", add(v1, d1), add(v2, d2), (1, 1))]
    for nm, a, b, t in cases:
        print(nm, "left start", -1 + torus(t, 2, 1) + F(q[a] + q[b], 8))


if __name__ == "__main__":
    main()
