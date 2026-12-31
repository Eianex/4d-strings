"""core-flat: which turned strings have a one-loop integrand that vanishes term by term.

A. one-sided (heterotic): average of det(1 - g) over a finite group in SU(4) = 2 + n6 - 2 n4.
B. two-sided (type II): published pairs f, g of orders 2, 3, 4, and Q8.
C. arXiv:2102.00683, case s K odd and s = 2, K odd: the sector that repeats the unturned one.
Exact integers except the matrix groups of A (float, tolerance 1e-9) and the theta functions of C.
"""

import cmath
import itertools

import numpy as np

W = cmath.exp(2j * cmath.pi / 3)


def group(gens, limit=2000):
    """All products of the matrices in gens."""
    n = len(gens[0])
    out = {}
    todo = [np.eye(n, dtype=complex)]
    while todo:
        m = todo.pop()
        big = np.round(m.ravel() * 1000)
        key = tuple(big.real.astype(int)) + tuple(big.imag.astype(int))
        if key in out:
            continue
        out[key] = m
        assert len(out) <= limit
        todo += [m @ g for g in gens]
    return list(out.values())


def part_a():
    print("A. average of det(1-g) = 2 + n6 - 2 n4 (four dimensions, determinant 1)")
    i, j = np.diag([1j, -1j]), np.array([[0, 1], [-1, 0]], dtype=complex)
    t = -(np.eye(2) + i + j + i @ j) / 2
    z6 = np.diag([-W, -W.conjugate()])

    def two(a, b):
        return np.block([[a, np.zeros((2, 2))], [np.zeros((2, 2)), b]])

    one = np.eye(2)
    cyc = np.eye(4)[[1, 2, 0, 3]].astype(complex)
    cases = {
        "Z2 x Z2 with one supercharge": [np.diag([1, 1, -1, -1]), np.diag([1, -1, 1, -1])],
        "Z3 (0,1,1,1)/3": [np.diag([1, W, W, W])],
        "Q8, 2 + 1 + 1": [two(i, one), two(j, one)],
        "Q8, 2 + two signs": [two(i, np.diag([1, 1])), two(j, -one)],
        "SL(2,3), 2 + 1 + 1": [two(i, one), two(j, one), two(t, one)],
        "SL(2,3), 2 + (w, w*)": [two(i, one), two(j, one), two(t, np.diag([W, W.conjugate()]))],
        "Dic3, 2 + 1 + 1": [two(z6, one), two(j, one)],
        "Dic3, 2 + two signs": [two(z6, one), two(j, -one)],
        "A4, 3 + 1": [cyc, np.diag([1, -1, -1, 1])],
        "order 27, 3 + 1": [cyc, np.diag([1, W, W * W, 1])],
        "the sign alone": [-np.eye(4)],
        "Z3 one plane": [np.diag([W, W, W * W, W * W])],
    }
    for name, gens in cases.items():
        g = group([np.array(m, dtype=complex) for m in gens])
        assert all(abs(np.linalg.det(m) - 1) < 1e-9 for m in g)
        dets = [np.linalg.det(np.eye(4) - m) for m in g]
        n4 = sum(np.trace(m) for m in g) / len(g)
        n6 = sum((np.trace(m) ** 2 - np.trace(m @ m)) / 2 for m in g) / len(g)
        avg = sum(dets) / len(g)
        assert abs(avg - (2 + n6 - 2 * n4)) < 1e-9
        free = sum(abs(d) > 1e-9 for d in dets)
        assert (free == 0) <= (round(n4.real) >= 1)
        print(f"  {name:30s} |G| {len(g):3d}  common charges {round(n4.real)}  n6 {round(n6.real)}"
              f"  average {avg.real:6.3f}  elements without charge {free}")
    # five dimensions: the statement fails, so the four is used
    m5 = [np.block([[a, np.zeros((2, 3))], [np.zeros((3, 2)), np.diag(d)]])
          for a, d in ((i, [1, -1, -1]), (j, [-1, 1, -1]))]
    g = group(m5)
    n5 = sum(np.trace(m) for m in g).real / len(g)
    free = sum(abs(np.linalg.det(np.eye(5) - m)) > 1e-9 for m in g)
    print(f"  control, five dimensions, Q8: common {round(n5)}, elements without charge {free}"
          " (the statement is false there)")
    assert round(n5) == 0 and free == 0


MODELS = {
    # phases of the four left and the four right charges, in units 1/p
    "order 2 (hep-th/9807076)": (2, [0, 0, 1, 1], [1, 1, 1, 1], [1, 1, 1, 1], [0, 0, 1, 1]),
    "order 3 (2602.07113)": (3, [0, 0, 1, 2], [0, 1, 1, 1], [2, 2, 1, 1], [1, 2, 0, 0]),
    "order 4 (2602.07113, as printed)": (4, [0, 0, 1, 3], [1, 0, 1, 2], [1, 2, 3, 2], [2, 2, 0, 0]),
}


def part_b():
    print("B. two-sided pairs f, g (published phases)")
    for name, (p, fl, fr, gl, gr) in MODELS.items():
        ph = {(a, b): [[(a * x + b * y) % p for x, y in zip(u, v, strict=True)]
                       for u, v in ((fl, gl), (fr, gr))]
              for a, b in itertools.product(range(p), repeat=2)}
        assert all(sum(side) % p == 0 for v in ph.values() for side in v)
        single = all(any(0 in side for side in v) for v in ph.values())
        common = [sum(all(v[s][k] == 0 for v in ph.values()) for k in range(4)) for s in (0, 1)]
        lone = sum(
            not any(ph[x][s][k] == 0 == ph[y][s][k] for s in (0, 1) for k in range(4))
            for x, y in itertools.product(ph, repeat=2))
        handed = sum(any(sorted(s) != sorted(-q % p for q in s) for s in v) for v in ph.values())
        bare = [f"f^{a} g^{b}" for (a, b), v in ph.items() if not any(0 in side for side in v)]
        assert common == [0, 0] and single == (p != 4 or not name.endswith("printed)"))
        print(f"  {name}: every element keeps a charge {single} {bare}; common charges {common};"
              f" pairs that share none {lone} of {len(ph) ** 2};"
              f" elements that tell the two hands apart {handed} of {len(ph)}")


def quaternion():
    """Q8: left four signs (a, a, b, b), right 2 + (c, c); only powers of one element commute."""
    i, j = np.diag([1j, -1j]), np.array([[0, 1], [-1, 0]], dtype=complex)
    z = np.zeros((2, 2))

    def lift(q, a, b, c):
        left = np.diag([a, a, b, b]).astype(complex)
        return np.block([[left, np.zeros((4, 4))],
                         [np.zeros((4, 4)), np.block([[q, z], [z, c * np.eye(2)]])]])

    g = group([lift(i, 1, -1, -1), lift(j, -1, 1, -1)])
    one = np.eye(8)

    def shared(*ms):
        return 8 - np.linalg.matrix_rank(np.vstack([one - m for m in ms]), tol=1e-9)

    dets = [np.linalg.det(m[k:k + 4, k:k + 4]) for m in g for k in (0, 4)]
    assert np.allclose(dets, 1)
    pairs = [(x, y) for x, y in itertools.product(g, repeat=2) if np.allclose(x @ y, y @ x)]
    least = min(shared(x, y) for x, y in pairs)
    print(f"  order 8, quaternions: |G| {len(g)}; charges common to all {shared(*g)};"
          f" commuting pairs {len(pairs)}, each shares at least {least}")
    assert len(g) == 8 and shared(*g) == 0 and least >= 1


def order_four():
    """All phase choices of Z4 x Z4: which of the six cyclic subgroups each side can cover."""
    vectors = [v for v in itertools.product(range(4), repeat=2) if v != (0, 0)]
    lines = [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (2, 1)]
    covers = {}
    for q in itertools.combinations_with_replacement(vectors, 4):
        if sum(v[0] for v in q) % 4 or sum(v[1] for v in q) % 4:
            continue
        key = frozenset(x for x in lines if any((x[0] * v[0] + x[1] * v[1]) % 4 == 0 for v in q))
        covers[key] = covers.get(key, 0) + 1
    alone = sum(n for k, n in covers.items() if len(k) == 6)
    both = sum(m * n for (j, m), (k, n) in itertools.product(covers.items(), repeat=2)
               if len(j | k) == 6)
    print(f"  order 4, all phase choices: one side alone covers all elements {alone} times,"
          f" two sides {both} times (spinor phases only: lattice, shifts and levels not asked)")
    assert alone == 0 and both > 0


def lattice_test():
    """Hexagonal plane: turn R and shift v = (a, b)/3 commute iff R v - v is in the root lattice."""
    t, g = np.array(((0, -1), (1, -1))), np.array(((2, -1), (-1, 2)))
    assert (t.T @ g @ t == g).all()
    out = set()
    for v in itertools.product(range(3), repeat=2):
        v = np.array(v)
        out.add((not ((t @ v - v) % 3).any(), int(v @ g @ v) % 6 == 0))
    assert out == {(True, True), (False, False)}
    print("  order 3, hexagonal plane: a shift on one side commutes with the turn exactly when its"
          " levels match; the same length on both sides is needed: True")


def theta(j, tau, z=0):
    n = np.arange(-12, 13)
    if j == 2:
        return np.sum(np.exp(1j * np.pi * tau * (n - .5) ** 2 + 2j * np.pi * z * (n - .5)))
    return np.sum((-1.0) ** (n * (j == 4)) * np.exp(1j * np.pi * tau * n**2 + 2j * np.pi * z * n))


def turned(j, al, be, tau):
    return (np.exp(1j * np.pi * tau * al**2 / 4 + 2j * np.pi * al * be / 8)
            * theta(j, tau, (al * tau + be) / 2))


def part_c():
    print("C. arXiv:2102.00683: class alpha0 repeats class 0 times (-1)^beta")
    tau = 0.13 + 1.1j
    for k, s, al in ((1, 1, 4), (3, 1, 12), (1, 3, 4), (1, 2, 2), (3, 2, 6)):
        worst = 0
        for be in range(8):
            for j in (3, 4, 2):
                x, y = turned(j, al, be, tau) ** s, turned(j, 0, be, tau) ** s
                worst = max(worst, abs(x - (-1) ** be * y))
        print(f"  K {k}, s {s}, alpha0 {al}: largest difference {worst:.1e}")
        assert worst < 1e-8


if __name__ == "__main__":
    part_a()
    part_b()
    order_four()
    quaternion()
    lattice_test()
    part_c()
