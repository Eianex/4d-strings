"""core-anti2: exact controls of the short proof of the antiparticle (Gaussian integers).

1. The residue of a massless one-handed fermion is N(k) = k-slash on Weyl spinors.
   For D = 4, 6, 8, 10, 12:
   Lam = exp(i pi K) = i G0 Gz turns N(k) into N(-k), commutes with transverse
   turns, keeps the rank;
   the string y read at -k has the weights of the left factor, i.e. minus those of x.
2. D = 4, four null outside legs: the pole is generic only if left and right lie on
   opposite branches.
3. Without (R), or with a norm not definite at real k, the product of two vertices can vanish.
"""
from functools import reduce

import numpy as np

I2, Z = np.eye(2, dtype=complex), np.diag([1, -1]).astype(complex)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])


def rank(m):
    return int(np.linalg.matrix_rank(m))


def gammas(n):
    """Euclidean gammas, 2n of them, entries 0, +-1, +-i."""
    out = []
    for a in range(n):
        for s in (X, Y):
            out.append(reduce(np.kron, [Z] * a + [s] + [I2] * (n - a - 1)))
    return out


def fermion(D):
    n = D // 2
    g = gammas(n)
    # plane 0 = (time, flight): G0 = i g0 (squares to -1), Gz = g1; planes 1.. = transverse
    G0, Gz = 1j * g[0], g[1]
    chi = reduce(np.kron, [Z] * n)
    P = (np.eye(2**n) + chi) / 2                      # one Weyl hand on the left data
    k = -G0 + Gz                                      # k = (1, 0..0, 1), mostly plus
    assert not (k @ k).any()
    lam, inv = 1j * G0 @ Gz, -1j * G0 @ Gz            # (G0 Gz)^2 = 1
    assert (lam @ inv == np.eye(2**n)).all()
    assert (lam @ k @ inv == -k).all()
    spins = [-0.5j * g[2 * a] @ g[2 * a + 1] for a in range(1, n)]
    assert all((lam @ s == s @ lam).all() for s in spins)
    N = k @ P
    Nturn = lam @ N @ inv
    assert (Nturn == -N).all() and rank(N) == 2 ** (n - 2)
    # x leaves: a left function eta -> xbar.eta. The span of functions = row space of N.
    # weight of a function under (g.f)(eta) = f(g^-1 eta) is minus that of the component it reads.
    diag = [np.real(np.diag(s)) for s in spins]
    read = [c for c in range(2**n) if N[:, c].any()]
    functions = sorted(tuple(-d[c] for d in diag) for c in read)
    x = sorted(tuple(d[c] for d in diag) for c in read)                 # f_x is antilinear in x
    readt = [c for c in range(2**n) if Nturn[:, c].any()]
    y = sorted(tuple(-d[c] for d in diag) for c in readt)               # h_y is linear in y
    assert y == functions == sorted(tuple(-w for w in v) for v in x)

    def hand(v):
        return {int(np.sign(np.prod(w))) for w in v}
    assert len(hand(x)) == len(hand(y)) == 1
    return x, y, hand(x) == hand(y)


for D in (4, 6, 8, 10, 12):
    x, y, same = fermion(D)
    assert same == (D % 4 == 2)
    word = "same" if same else "opposite"
    print(f"D={D:2d}: states {len(x):2d}, antiparticle has the {word} hand; y = -x weights")

k = np.array([1, 0, 0, 1])
eta = np.diag([-1, 1, 1, 1])


def dot(p, q):
    return p @ eta @ q


def legs(alpha, branch):
    v = np.array([0, 1, branch * 1j, 0])
    return alpha * k + v, (alpha - 1) * k + v         # A and B, A - B = k


for bl in (1, -1):
    for br in (1, -1):
        (A, B), (A1, B1) = legs(3, bl), legs(5, br)
        assert all(dot(p, p) == 0 for p in (A, B, A1, B1)) and (A - B == A1 - B1).all()
        s = dot(A + B1, A + B1)
        word = "generic" if s else "NOT generic"
        print(f"four null legs, branches {bl:+d} {br:+d}: s = {s.real:.0f}", word)
        assert (s != 0) == (bl != br)

g = np.array([[1], [1]])                              # one absorbed combination of two strings
for name, metric in (("definite", np.diag([1, 1])), ("indefinite", np.diag([1, -1]))):
    print(f"norm {name}: emission after absorption = {int((g.T @ metric @ g)[0, 0])}")
timesi = int((1j * g.T @ (1j * g))[0, 0].real)
print("all joinings times i:", timesi, "(sign wrong, rank 1: the antiparticle still follows)")
print("one-way string, never emitted:", int((0 * g.T @ g)[0, 0]), "(rank 0: nothing follows)")
