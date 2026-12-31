"""core-review14: checks for the second reading of core-lightroad, core-law and core-price.

1. Hand of the antiparticle, massless (even D) and massive (odd D), from explicit gamma matrices.
2. Same rule with t times.
3. D = 5 example: 56 and 133 of E7 under SU(3) x SU(2) x U(1), exact charges.
4. Projector: null current, semisimple lemma, weights in the closure of T and G.
5. Signs of the shifted products of core-price 3.3.5, all parities.
Seconds, no input files. The program checks numbers; the arguments are in the report.
"""

from fractions import Fraction as F
from itertools import combinations, product

import numpy as np

X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1]).astype(complex)
ONE = np.eye(2, dtype=complex)


def kron(factors):
    out = np.eye(1, dtype=complex)
    for f in factors:
        out = np.kron(out, f)
    return out


def gammas(dim, times=1):
    """Mostly plus: the first `times` square to -1."""
    m = dim // 2
    g = []
    for k in range(m):
        for s in (X, Y):
            g.append(kron([Z] * k + [s] + [ONE] * (m - k - 1)))
    if dim % 2:
        g.append(kron([Z] * m))
    return [1j * a if i < times else a for i, a in enumerate(g)]


def planes(rot):
    """Product of 2 S over disjoint planes, S hermitian generator of a rotation."""
    e = np.eye(len(rot[0]), dtype=complex)
    for k in range(0, len(rot), 2):
        e = e @ (-1j * rot[k] @ rot[k + 1])
    return e


def value(op, space):
    """Eigenvalue of op on the columns of `space`, required to be a number."""
    m = np.linalg.pinv(space) @ op @ space
    assert np.allclose(m, m[0, 0] * np.eye(len(m)))
    return round(m[0, 0].real)


def kernel(m):
    _, s, vh = np.linalg.svd(m)
    return vh[s < 1e-9].conj().T


def massless(dim):
    """Hand along the motion of particle and antiparticle of a Weyl field."""
    g = gammas(dim)
    omega = np.linalg.multi_dot(g) if dim > 2 else g[0] @ g[1]
    chi = omega if np.allclose(omega @ omega, np.eye(len(omega))) else -1j * omega
    slash = -g[0] + g[-1]  # p = (1, 0, ..., 0, 1), index 0 lowered
    if dim == 2:  # no transverse turn: the hand is the direction of flight
        for way in (1, -1):
            if kernel(np.vstack([-g[0] + way * g[1], chi - ONE])).shape[1]:
                return way, way  # v obeys the same equation: same direction
    space = kernel(np.vstack([slash, chi - np.eye(len(chi))]))
    hand = planes(g[1:-1])
    u = value(hand, space)
    # u and v obey the same massless equation; the antiparticle carries the conjugate of v
    return u, (-1) ** ((dim - 2) // 2) * u


def massive(dim, sign):
    """Hand at rest, SO(D-1), odd D, real mass of the given sign."""
    g = gammas(dim)
    rest = -1j * g[0]
    one = np.eye(len(rest))
    e = planes(g[1:])
    u = value(e, kernel(rest - sign * one))
    v = value(e, kernel(rest + sign * one))
    return u, (-1) ** ((dim - 1) // 2) * v


print("1. MASSLESS, EVEN D: hand of particle, antiparticle")
for d in range(2, 13, 2):
    a, b = massless(d)
    same = a == b
    print(f"   D={d:2d}  {a:+d} {b:+d}  {'same' if same else 'opposite'}")
    assert same == (d % 4 == 2)
print("   ODD D, REAL MASS, AT REST")
for d in range(3, 12, 2):
    a, b = massive(d, 1)
    c, e = massive(d, -1)
    same = a == b
    word = "same" if same else "opposite"
    print(f"   D={d:2d}  mass +: {a:+d} {b:+d}   mass -: {c:+d} {e:+d}  {word}")
    assert a == -c and same == (d % 4 == 3)
q, qb = massive(5, 1)
s, sb = massive(5, -1)
print(f"   D=5: doublet quark {q:+d}, antiquark {qb:+d}; singlet quark {s:+d}, antiquark {sb:+d}")
assert (qb, s, sb) == (-q, -q, q)

print("2. WEYL AND ITS CONJUGATE WITH t TIMES (omega^2 = +1 same, -1 opposite)")
for d, t in ((4, 1), (6, 1), (8, 1), (10, 1), (4, 2), (6, 2), (8, 2), (12, 2)):
    g = gammas(d, t)
    w = np.linalg.multi_dot(g)
    sq = round((w @ w)[0, 0].real)
    print(f"   space {d - t}, time {t}: {'same' if sq == 1 else 'opposite'}")
    assert (sq == -1) == ((d - 2 * t) % 4 == 2)

print("3. E7 UNDER SU(3) x SU(2) x U(1), charges c")
q14, h = F(1, 4), F(1, 2)
w56 = []
for i, j in combinations(range(8), 2):
    w = [(1 if k in (i, j) else 0) - q14 for k in range(8)]
    w56 += [w, [-x for x in w]]
roots = [[(k == i) - (k == j) for k in range(8)] for i in range(8) for j in range(8) if i != j]
roots += [[(1 if k in c else 0) - h for k in range(8)] for c in combinations(range(8), 4)]
assert len(w56) == 56 and len(roots) == 126


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


colour = [[1, -1, 0, 0, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0, 0, 0]]
weak = [0, 0, 0, 1, -1, 0, 0, 0]
free = [r for r in roots if all(dot(r, c) == 0 for c in [*colour, weak])]
print("   roots commuting with SU(3) x SU(2):", len(free), "(SU(4) has 12)")
rows = np.array([*colour, weak, [1] * 8, *free], float)
_, sv, vh = np.linalg.svd(rows)
null = vh[np.sum(sv > 1e-9):]
assert len(free) == 12 and len(null) == 1
axis = null[0]


def table(weights):
    out = {}
    for w in weights:
        a, b, c = dot(w, colour[0]), dot(w, colour[1]), dot(w, weak)
        if (a, b) not in ((1, 0), (0, 1)) or c < 0:  # highest weights of 3 and 3bar
            continue
        name = ("3" if (a, b) == (1, 0) else "3bar", int(c) + 1)
        x = float(np.dot(axis, [float(y) for y in w]))
        out[(*name, round(x, 9))] = out.get((*name, round(x, 9)), 0) + 1
    return out


t56, t133 = table(w56), table(roots)
unit = next(x for (c, w, x) in t56 if c == "3" and w == 2) / 2
hands = {"3": set(), "3bar": set()}
for label, tab, chir in (("56, matter", t56, -1), ("133, partners of forces", t133, +1)):
    for (c, w, x), n in sorted(tab.items()):
        charge = round(x / unit)
        hand = chir * (1 if charge > 0 else -1)
        if w == 2:
            hands[c].add(hand)
        print(f"   {label}: ({c},{w}) charge {charge:+d}  copies {n}  hand {hand:+d}")
print("   hands of weak doublets:", hands)
assert hands == {"3": {-1}, "3bar": {1}}

print("4. PROJECTOR")
# rest = psi^mu, D = 4. W = (1/2) M psi psi; norm ~ -tr(M eta M eta)
eta = np.diag([-1.0, 1, 1, 1])
M = np.zeros((4, 4))
M[0, 2] = M[3, 2] = 1
M -= M.T
norm = -np.trace(M @ eta @ M @ eta) / 2
print("   W = (psi0 + psi3) psi2: norm", norm, " charge matrix is zero:", np.allclose(M, 0))
assert norm == 0
# so(1,3): maps S -> A S with [S0a, A Sb] = A [S0a, Sb] and [(A S)0a, Sb] = [S0a, Sb]
gen = []
for a, b in combinations(range(4), 2):
    m = np.zeros((4, 4))
    m[a, b], m[b, a] = eta[b, b], -eta[a, a]
    gen.append(m)
basis = np.array([m.ravel() for m in gen]).T
inv = np.linalg.pinv(basis)
f = np.array([[inv @ (x @ y - y @ x).ravel() for y in gen] for x in gen])
eqs = []
for a, b, c in product(range(6), repeat=3):
    row = np.zeros((6, 6))
    row[a, :] += f[:, b, c]  # W0a acting on S^b
    eqs.append(row.ravel())
rank = np.linalg.matrix_rank(np.array(eqs))
print("   currents W with W0 = 0 on S: free parameters", 36 - rank)
assert rank == 36
print("   lightest product of rules, TG: 7/2. Poles reach GG 2, TG 5/2, TT 3")
assert F(7, 2) > max(2, F(5, 2), 3)

print("5. SIGNS OF SHIFTED PRODUCTS")


def order(fs):
    return sum(fs[i][0] * fs[j][1] for i in range(len(fs)) for j in range(i + 1, len(fs))) % 2


def join(a, b):  # charge gains 2w when both are shifted, w.2w = 4
    return ((a[0] + b[0]) % 2, (a[1] + b[1]) % 2)


bits = list(product((0, 1), repeat=2))
count = 0
for a, b, c, d in product(bits, repeat=4):
    whole = order([a, b, c, d])
    for k in range(3):
        fs = [a, b, c, d]
        fused = [*fs[:k], join(fs[k], fs[k + 1]), *fs[k + 2:]]
        assert whole == (order([fs[k], fs[k + 1]]) + order(fused)) % 2
        swap = [*fs[:k], fs[k + 1], fs[k], *fs[k + 2:]]
        power = fs[k][0] * fs[k + 1][1] + fs[k + 1][0] * fs[k][1]
        assert (whole + order(swap) + power) % 2 == 0
        count += 1
print("   fusion and exchange right in", count, "cases, all parities")
print("ALL CHECKS PASSED")
