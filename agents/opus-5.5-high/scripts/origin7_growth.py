# ruff: noqa: E501, E731, E741
r"""When can an internal plane grow without limit? (task origin-7)

A massless field is L(z) R(zbar), R of weight 1/2.  Two whole-number tests.

Test A (is R a free fermion?).  g = twist of the sector on the right lattice R0, D = R0*/R0.  index(g) = [D : D^g] is the square of the quantum dimension of R.
  index 1: R = exp(i x.X), the field is current x coordinate, another choice of Cartan torus makes the direction a torus modulus (exact).
  index > 1: take r in R0* whose class moves.  2(1 - g)(l, r) lies in 2N (N = lattice inverted by g, order 2 case), acts as +-1 on the fixed-point space and appears in
  the product of the field with its conjugate for EVERY fixed-point state; its right weight is not an integer: R is not a free fermion.
Test B (does the torus open?).  The commuting left directions and the right plane span a rational quadratic space of signature (k, 2).  Its Witt index w (dimension of
  the largest null space) is the number of directions that can become infinite: w = 2 a plane, 1 a circle, 0 bounded.  For an order 3 plane with currents of level k the
  form is k N(a) - N(b), N(a) = a1^2 - a1 a2 + a2^2: null vectors exist iff k is a value of N.
Bound C (central charge).  Unbroken currents survive a growing direction with the same levels, so in D' flat dimensions c(unbroken) <= 26 - D', and what is left over is
  0, a value 1 - 6/(m(m+1)), or >= 1.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import itertools
import json
from fractions import Fraction as Fr

import numpy as np
import origin6_lattice as la
import origin6_limit as ol
import origin6_other_models as om
from origin6_lattice import pari, to_pari

A2 = np.array([[2, -1], [-1, 2]])
ROT = np.array([[0, 1], [-1, -1]])  # order 3 on simple roots (rows = images)


# ---------------------------------------------------------------- test A
def index(gram, g):
    """[D : D^g] for the lattice with Gram matrix gram and isometry g (rows = images of the basis)."""
    n = len(gram)
    inv = np.linalg.inv(gram)
    det = int(round(np.linalg.det(gram)))
    seen, fixed = set(), 0
    ex = next(e for e in range(1, det + 1) if np.abs(e * inv - np.round(e * inv)).max() < 1e-6)
    for a in itertools.product(range(ex), repeat=n):  # weights a.inv in the root basis
        w = np.array(a) @ inv
        k = tuple(np.round((w % 1) * det).astype(int) % det)
        if k in seen:
            continue
        seen.add(k)
        d = w @ g - w
        fixed += bool(np.abs(d - np.round(d)).max() < 1e-6)
    assert len(seen) == det and det % fixed == 0
    return det // fixed


def plane_index(turn):
    """Index of a turn by `turn` (a fraction of 360 degrees) on one A2 plane."""
    m = {Fr(0): np.eye(2, dtype=int), Fr(1, 3): ROT, Fr(2, 3): ROT @ ROT, Fr(1, 2): -np.eye(2, dtype=int), Fr(1, 6): -ROT @ ROT, Fr(5, 6): -ROT}
    return index(A2, m[Fr(turn) % 1])


def m1_sectors():
    """{sector (theta, phi): index} for M1: right lattice A2^3, theta = (1/6, 1/6, -1/3), phi = (1/3, -1/3, 0)."""
    th, ph = (Fr(1, 6), Fr(1, 6), Fr(-1, 3)), (Fr(1, 3), Fr(-1, 3), Fr(0))
    return {(m, k): int(np.prod([plane_index(m * a + k * b) for a, b in zip(th, ph, strict=True)])) for m in range(6) for k in range(3)}


def m1_witness():
    """A vector of the inverted lattice N of M1's order 2 element, in 2N, whose right norm is not an even integer: (left norm, right norm, in the even lattice?)."""
    d = json.loads((la.DATA / "a2cubed_wide.json").read_text())
    m = next(x for x in d["models"] if x["key"] == "551D40AD725A")
    c = d["cases"][m["case"]]
    from origin4_planes import E6, block

    g = block(E6, *[A2] * 8)
    glue = [np.concatenate([k * np.linalg.inv(E6 if i == 0 else A2)[0] for i, k in enumerate(w)]) for w in c["code"]]
    base = np.array(la.reduce_basis(np.vstack([np.eye(22), *glue]), 3))
    dual = np.linalg.inv(base @ g @ base.T) @ base
    off = [0, *range(6, 22, 2)]
    nu = np.zeros((22, 22), int)
    for i, k in enumerate(c["blocks"]):
        n = 6 if k == "6" else 2
        fl = range(n) if c["sign"][i] == 1 else ([5, 1, 4, 3, 2, 0] if k == "6" else (1, 0))
        for x, y in enumerate(fl):
            nu[off[i] + x, off[c["perm"][i]] + y] = 1
    norm = lambda x: float(x @ g @ x)
    near = lambda x: np.abs(x - np.round(x)).max() < 1e-6
    minus = int(np.linalg.matrix_rank(np.eye(22) - nu))
    # classes l of L*/L that nu inverts; w = (l - nu l, 2 r) is in Gamma for the partner r of l, and 2w is in 2N
    coef = lambda x: x @ np.linalg.inv(base)
    out = set()
    for l in dual:
        if near(coef(l)) or not near(coef(l + l @ nu)):
            continue
        w = l - l @ nu
        nl = norm(2 * w)
        r2 = norm(l) % 2  # r^2 = l^2 mod 2, r in A2* + A2* (planes 1, 2): right norm of 2w = 16 r^2 mod 32
        out.add((round(nl % 2, 6), round(16 * r2 % 2, 6)))
        assert near(np.array([(nl - 16 * r2) / 2]))
    return minus, sorted(out)


# ---------------------------------------------------------------- test B
def null_index(gram):
    """Dimension of the largest rational null space of an integral quadratic form (pari qfsolve, splitting off hyperbolic planes)."""
    g = np.array(gram, dtype=object)
    w = 0
    while len(g):
        s = pari.qfsolve(to_pari(g))
        if s.type() != "t_COL" and s.type() != "t_MAT":
            return w
        v = la.from_pari(pari.Mat(s))[:, 0]
        assert v @ g @ v == 0
        w += 1
        u = next(e for e in np.eye(len(g), dtype=int).astype(object) if v @ g @ e)
        k = la.from_pari(pari.matkerint(to_pari(np.array([v @ g, u @ g])))).T
        if not k.size:
            return w
        g = k @ g @ k.T
    return w


def triples(w):
    """Largest set of mutually orthogonal triples with sum zero (greedy with restarts over the first triple)."""
    ks = {ol.key(p): i for i, p in enumerate(w)}
    t = {tuple(sorted((i, j, ks[ol.key(-w[i] - w[j])]))) for i in range(len(w)) for j in range(i) if ol.key(-w[i] - w[j]) in ks}
    t, best = sorted(t), []
    for a in t:
        s = [a]
        for b in t:
            if all(np.abs(w[list(b)] @ w[list(c)].T).max() < 1e-6 for c in s):
                s.append(b)
        if len(s) > len(best):
            best = s
    return [w[i] for s in best for i in s]


def forms(m):
    """For each class of T-type fields with commuting neutral directions: (sector order, fields, neutral, complex directions c, signature, Witt index)."""
    g, out, seen = ol.supercurrent(), [], set()
    for cl in la.classes(m.fields).values():
        cl = np.array(cl)
        x = cl[0, 22:]
        if ol.key(-x) in seen:
            continue
        seen.add(ol.key(x))
        w = cl[np.abs(cl[:, :22] @ m.sm.T).max(1) < 1e-6][:, :22]
        dx = np.array([x + u for u in g if abs(x @ u + 1) < 1e-6])
        kind = 2 if len(dx) == 6 else 3
        if not len(w):
            continue
        left = ol.commuting(w) if kind == 2 else triples(w) if len(dx) == 3 else []
        if not left:
            continue
        if kind == 2:
            p = []
            for v in dx:
                if not any(abs(abs(v @ u) - 2) < 1e-6 for u in p):
                    p.append(v)
            right = np.array([p[0] - p[1], p[1] - p[2]])
        else:
            right = dx[:2]
        span = np.vstack([np.c_[np.array(left), np.zeros((len(left), 9))], np.c_[np.zeros((2, 22)), right]])
        r = np.linalg.matrix_rank(span, tol=1e-6)
        null = np.linalg.svd(span)[2][r:]
        lat = ol.rational_kernel(m.b @ null.T) @ m.b
        assert len(lat) == r, (len(lat), r)
        gr = ol.gram(lat)
        ev = np.linalg.eigvalsh(gr.astype(float))
        assert (ev < 0).sum() == 2
        c = len(left) if kind == 2 else len(left) // 3
        out.append((kind, len(cl), len(w), c, (int((ev > 0).sum()), 2), null_index(gr)))
    return sorted(out, reverse=True)


def eisenstein(kmax=13):
    """Levels k for which k N(a) = N(b) has a solution (rational): the order 3 plane opens; checked with null_index."""
    out = []
    for k in range(1, kmax + 1):
        z = np.zeros((2, 2), int)
        if null_index(np.block([[k * A2, z], [z, -A2]])):
            out.append(k)
    return out


# ---------------------------------------------------------------- bound C
def central(factors, u1):
    """c of a product of SU(n) at level k (list of (n, k)) and u1 U(1)s."""
    return sum(Fr(k * (n * n - 1), k + n) for n, k in factors) + u1


def allowed(c, dim):
    """Can the currents (central charge c) sit in the 26 - dim left directions of a string in dim flat dimensions?"""
    left = 26 - dim - c
    return left == 0 or left >= 1 or any(left == 1 - Fr(6, m * (m + 1)) for m in range(3, 60))


CASES = {
    "M1, x on": ([(3, 2), (3, 1), (2, 2), (2, 1)], 11),
    "M1, SM with all levels as they are": ([(3, 2), (2, 2)], 1),
    "SU(3)^7, E2 off, P_Z on": ([(3, 1)] * 3 + [(3, 2)] * 3, 2),
    "T3 symmetric point": ([(5, 1), (4, 1), (4, 1), (3, 1)] + [(2, 1)] * 5, 5),
}


if __name__ == "__main__":
    print("A. index of one A2 plane by turn", {str(Fr(k, 6)): plane_index(Fr(k, 6)) for k in range(6)})
    print("   M1 sectors", m1_sectors())
    print("   M1 witness: inverted left directions, (left norm, right norm) of 2w mod 2", m1_witness())
    swap = np.kron(np.array([[0, 1], [1, 0]]), np.eye(2, dtype=int))
    print("   exchange of two A2 planes", index(np.kron(np.eye(2, dtype=int), A2), swap))
    one, no = np.eye(2, dtype=int), np.zeros((2, 2), dtype=int)
    cube = np.kron(np.eye(3, dtype=int), A2)
    print("   SU(3)^7 (planes 1 and 2 exchanged): g^3", index(cube, np.block([[no, one, no], [one, no, no], [no, no, -one]])), "g^2", index(cube, np.kron(np.eye(3, dtype=int), ROT)))
    print("B. levels k with a null vector", eisenstein())
    for name, m in (("T3", ol.t3()), ("T1", om.t_model(1)), ("T2", om.t_model(2))):
        for r in forms(m):
            print("  ", name, "order of the plane, fields, neutral, c, signature, null directions", r)
    print("C.", {k: (str(central(*v)), {d: allowed(central(*v), d) for d in (10, 8, 6)}) for k, v in CASES.items()})
