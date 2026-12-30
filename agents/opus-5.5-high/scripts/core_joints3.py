"""Checks for reports/core-joints3.md (a few seconds).

1. D = 8, four massless momenta: five directions orthogonal to all of them; pure
   graviton polarisations e_r x e_r whose only contractions are 12 and 34.
2. D = 8, three massless momenta: stabiliser of dimension 15 containing so(4), which is perfect;
   no invariant with an odd number of spinors; symmetry of the cubic factors.
3. The external factor is common before inserting the supercurrent and not after.
4. Lemma 2: the diagonal function of a carrier around a spin 1/2 string, its energy, and the
   superghost exponents of the auxiliary operators.
"""

from fractions import Fraction as F
from itertools import combinations, permutations, product

import numpy as np

TOL = 1e-9


def rank(m):
    return int(np.linalg.matrix_rank(m, tol=1e-8))


def null(m):
    _, s, v = np.linalg.svd(m)
    return v[int((s > 1e-8).sum()) :]


def four_points():
    eta = np.diag([-1] + [1] * 7)
    p = np.zeros((4, 8), int)  # 3-4-5 kinematics: all massless, sum zero
    p[0, :3] = 5, 5, 0
    p[1, :3] = 5, -5, 0
    p[2, :3] = -5, -3, -4
    p[3, :3] = -5, 3, 4
    gram = p @ eta @ p.T
    assert not np.diag(gram).any() and not p.sum(axis=0).any()
    s, t, u = 2 * gram[0, 1], 2 * gram[0, 2], 2 * gram[0, 3]
    assert s + t + u == 0 and s * t * u != 0 and rank(p) == 3
    a, b, c, d = np.eye(8, dtype=int)[3:7]
    assert not (p @ eta @ np.array([a, b, c, d]).T).any()
    twice = [a + 1j * b, a - 1j * b, c + 1j * d, c - 1j * d]  # sqrt(2) e_r
    dots = np.array([[x @ eta @ y / 2 for y in twice] for x in twice])
    want = np.zeros((4, 4))
    want[0, 1] = want[1, 0] = want[2, 3] = want[3, 2] = 1
    assert np.array_equal(dots, want)  # the diagonal zero says each e_r x e_r is traceless
    print("four points: span 3, orthogonal 8 - 3 = 5 >= 4; only contractions 12 and 34")


def boosts(eta):
    """Basis of so(eta): m with m^T eta + eta m = 0."""
    out = []
    inv = np.linalg.inv(eta)
    for i, j in combinations(range(8), 2):
        w = np.zeros((8, 8))
        w[i, j], w[j, i] = 1, -1
        out.append((w, inv @ w))
    return out


def gammas(eta):
    """Clifford matrices of the metric with light-cone pairs (0,4), (1,5), (2,6), (3,7)."""
    up, one, z = np.array([[0, 1.0], [0, 0]]), np.eye(2), np.diag([1.0, -1.0])
    g = []
    for m in (up, up.T):
        for i in range(4):
            f = [z] * i + [m * np.sqrt(2)] + [one] * (3 - i)
            x = f[0]
            for y in f[1:]:
                x = np.kron(x, y)
            g.append(x)
    for i, j in product(range(8), repeat=2):
        assert np.allclose(g[i] @ g[j] + g[j] @ g[i], 2 * eta[i, j] * np.eye(16))
    return g


def invariants(actions):
    """Dimension of the common kernel on the tensor product; actions[r][x] = x on factor r."""
    blocks = []
    for x in range(len(actions[0])):
        dims = [a[x].shape[0] for a in actions]
        total = np.zeros((int(np.prod(dims)),) * 2)
        for r, a in enumerate(actions):
            left, right = int(np.prod(dims[:r])), int(np.prod(dims[r + 1 :]))
            total += np.kron(np.kron(np.eye(left), a[x]), np.eye(right))
        blocks.append(total)
    square = sum(b.T @ b for b in blocks)
    return int((np.linalg.eigvalsh(square) < 1e-8).sum())


def three_points():
    eta = np.zeros((8, 8))
    for i in range(4):
        eta[i, i + 4] = eta[i + 4, i] = 1
    p1, p2 = np.eye(8)[0], np.eye(8)[1]  # null and orthogonal: p1, p2, -p1-p2 massless
    base = boosts(eta)
    cond = np.array([np.concatenate([m @ p1, m @ p2]) for _, m in base]).T
    ker = null(cond)
    stab = [sum(c * m for c, (_, m) in zip(k, base, strict=True)) for k in ker]
    assert len(stab) == 15  # so(4) 6, translations 8, one more
    perp = [2, 3, 6, 7]  # what is left after the null plane and its duals
    idx = [n for n, (i, j) in enumerate(combinations(range(8), 2)) if i in perp and j in perp]
    so4 = [base[n][1] for n in idx]
    assert len(so4) == 6 and all(not (m @ p1).any() and not (m @ p2).any() for m in so4)
    comm = [(x @ y - y @ x).ravel() for x, y in combinations(so4, 2)]
    assert rank(np.array(comm)) == 6  # perfect: no non-trivial character
    g = gammas(eta)
    spin = []
    for n in idx:
        w = base[n][0]
        up = np.linalg.inv(eta) @ w @ np.linalg.inv(eta)
        spin.append(sum(up[i, j] * g[i] @ g[j] for i in range(8) for j in range(8)) / 4)
    # the spin matrices rotate the gammas as vectors
    for m, s in zip(so4, spin, strict=True):
        for j in range(8):
            want = sum(m[i, j] * g[i] for i in range(8))
            assert np.allclose(s @ g[j] - g[j] @ s, want)
    chir = np.eye(16)
    for i in range(4):
        chir = chir @ (g[i] @ g[i + 4] - np.eye(16))
    even = [k for k in range(16) if chir[k, k] > 0]
    s8 = [s[np.ix_(even, even)] for s in spin]
    counts = {
        "vector vector spinor": invariants([so4, so4, s8]),
        "vector spinor spinor": invariants([so4, s8, s8]),
        "spinor spinor spinor": invariants([s8, s8, s8]),
    }
    assert counts["vector vector spinor"] == counts["spinor spinor spinor"] == 0
    assert counts["vector spinor spinor"] > 0
    print("three points: stabiliser 15, so(4) perfect; so(4) invariants:", counts)

    # physical polarisations p-perp / p for the three momenta, with the whole stabiliser
    p3 = -p1 - p2
    acts, quot = [], []
    for p in (p1, p2, p3):
        perp_p = null((eta @ p)[None, :])
        q = perp_p - np.outer(perp_p @ p, p) / (p @ p)  # drop the pure gauge direction
        uu, ss, vv = np.linalg.svd(q)
        b = vv[: int((ss > 1e-8).sum())]
        assert len(b) == 6
        quot.append(b)
        # dual action on covectors of the quotient
        acts.append([-(b @ m @ b.T).T for m in stab])
    two, three = invariants(acts[:2]), invariants(acts)

    def dot(x, y):
        return x @ eta @ y

    def m_c(e1, k1, e2, k2):
        return dot(e1, k2) * dot(e2, k1)

    def ym(e, k):
        cyc = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
        return sum(dot(e[a], e[b]) * dot(e[c], k[a]) for a, b, c in cyc)

    def cube(e, k):
        return dot(e[0], k[1]) * dot(e[1], k[2]) * dot(e[2], k[0])

    rng = np.random.default_rng(1)
    k = [p1, p2, p3]
    rows = []
    for _ in range(6):
        e = [rng.integers(-3, 4, 6) @ quot[r] for r in range(3)]
        sw_e, sw_k = [e[1], e[0], e[2]], [k[1], k[0], k[2]]
        assert abs(m_c(e[0], k[0], e[1], k[1]) - m_c(e[1], k[1], e[0], k[0])) < TOL
        assert abs(ym(e, k) + ym(sw_e, sw_k)) < TOL and abs(cube(e, k) + cube(sw_e, sw_k)) < TOL
        for r in range(3):  # gauge invariance
            f = list(e)
            f[r] = e[r] + k[r]
            assert abs(ym(f, k) - ym(e, k)) < TOL and abs(cube(f, k) - cube(e, k)) < TOL
        rows.append([ym(e, k), cube(e, k)])
    assert two == 1 and three == 2 and rank(np.array(rows)) == 2
    print("two vectors and a scalar: 1 factor, symmetric; three vectors: 2 factors, antisymmetric")


def pairings(ops, z):
    """Free real fermions: ops = list of (label, position index)."""
    if not ops:
        return F(1)
    total = F(0)
    (a, i), rest = ops[0], ops[1:]
    for n, (b, j) in enumerate(rest):
        if a == b and i != j:
            total += (-1) ** n * pairings(rest[:n] + rest[n + 1 :], z) / (z[i] - z[j])
    return total


def current(a):
    """j_a = (1/2) eps_abc chi_b chi_c, the partner of chi_a (factors i left out)."""
    even = {(0, 1, 2), (1, 2, 0), (2, 0, 1)}
    return [(F(1 if q in even else -1, 2), q[1:]) for q in permutations(range(3)) if q[0] == a]


def insertion():
    """Three free fermions, SU(2) level 2.  Carriers 1, 1, 2, 2 and gravitons e_1..e_4."""
    z = [F(0), F(1), F(3), F(7)]
    z12, z34 = z[0] - z[1], z[2] - z[3]
    before = pairings([(0, 0), (0, 1), (1, 2), (1, 3)], z)
    assert before * z12 * z34 == 1  # four carriers over four gravitons, no insertion
    jj = F(0)
    for (x, (b, c)), (y, (d, e)) in product(current(1), repeat=2):
        jj -= x * y * pairings([(0, 0), (0, 1), (b, 2), (c, 2), (d, 3), (e, 3)], z)
    ratios = []
    for t in (F(1, 3), F(2, 3), F(5, 3)):  # t = momentum product of strings 3 and 4
        carriers = t / z34 * before + jj
        gravitons = (1 + t) / (z12 * z34**2)
        ratios.append(carriers / gravitons)
    assert len(set(ratios)) == 3
    print("ratio carriers/gravitons after inserting, three momenta:", [str(r) for r in ratios])
    print("       it depends on the momenta: the external factor is common only before inserting")


def spinor_string():
    """S at 0, conjugate at infinity: sqrt(zw) F = g(u), u = z/w, g = A + B/(u - 1)."""
    # residue 1 at z = w gives B = 1; g(1/u) = -g(u) gives A = 1/2

    def g(u, a=F(1, 2)):
        return a + 1 / (u - 1)

    for u in (F(3), F(5, 2), F(-7, 3)):
        assert g(u) == (u + 1) / (2 * (u - 1)) and g(1 / u) == -g(u)
        assert g(1 / u, F(1, 3)) != -g(u, F(1, 3))
    for root in (F(1001, 1000), F(999, 1000)):  # w = 1, z = root^2, so sqrt(zw) = root
        e = root**2 - 1
        rest = g(root**2) / root - 1 / e - e / 8
        assert abs(rest) < e * e  # F = 1/e + e/8 + O(e^2); a free fermion has 1/e + 2 e T
    own, spin = F(1, 2), F(6, 16)
    room = own - spin
    assert room == F(1, 8) and max(n for n in range(9) if room - F(n, 16) >= 0) == 2

    def power(q1, q2):  # e^(q1 phi)(z) e^(q2 phi)(0) ~ z^(-q1 q2)
        return -F(q1) * F(q2)

    half = F(-1, 2)
    assert 4 * -1 + 2 == -2 and -1 - 1 + 2 * half + 1 == -2
    assert -1 - 1 + half + F(-3, 2) + 2 == -2
    assert power(1, half) == F(1, 2) and power(1, -1) == 1  # cut with R, none with NS
    assert power(2, half) == 1 and power(2, F(-3, 2)) == 3 and power(2, -1) == 2
    print("spin 1/2 string: <T_chi> = N/16, room 1/8, N <= 2; e^phi has a cut with R only")


if __name__ == "__main__":
    four_points()
    three_points()
    insertion()
    spinor_string()
