# ruff: noqa: E501, E731, E741
r"""Whole unbroken abelian group of a vacuum, by the Smith form: lattice of all massless charges over the lattice of the charges with a vev  (task asym-planes, part 6c)

Generators act on every state; those of the confining hidden factors, colour, weak SU(2) and hypercharge are of course unbroken too and appear mixed in.
A term is forbidden to all orders in the vevs (gauge symmetry, exact) when its charge is not in the lattice of the vevs; it is allowed by charges when it is in the cone of non-negative integer combinations.
Run: python FILE CONFINED.json SCAN.json INDEX VACUUM.json (output of asym_planes_sm.py) [N]
"""
import itertools
import json
import sys

import numpy as np
from asym_planes_flat import flat
from asym_planes_proton import prepare
from asym_planes_scan import pari


class Quotient:
    """Z^f / lattice of the rows of V."""

    def __init__(self, V):
        f = V.shape[1]
        M = pari.matrix(f, len(V), [int(x) for x in V.T.ravel()])
        U, _, D = M.matsnf(1)                                          # U M W = D
        self.U = np.array([[int(U[i, j]) for j in range(f)] for i in range(f)], object)
        m = max(0, len(V) - f)
        d = np.array([[int(D[i, j]) for j in range(len(V))] for i in range(f)], object)
        self.d = [next((abs(int(x)) for x in row if x), 0) for row in d]
        assert m >= 0

    def __call__(self, n):
        v = self.U @ np.array([int(x) for x in n], object)
        return tuple(int(a % d) if d else int(a) for a, d in zip(v, self.d, strict=True) if d != 1)

    def orders(self):
        return [d for d in self.d if d != 1]


if __name__ == "__main__":
    o = json.loads(open(sys.argv[1]).read())[int(sys.argv[3])]
    s = json.loads(open(sys.argv[2]).read())[o["case"]][o["kind"]]
    m = json.loads(open(sys.argv[4]).read())
    st, on, A, S, f = prepare(o["case"], s, np.array(o["w"]))
    N = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    chi = np.array(m["delta"])
    P, V = zip(*[(p, n) for n, p in on if n @ chi % N == 0], strict=True)
    P, i = np.unique(np.round(P, 9), axis=0, return_index=True)
    V = np.array(V)[i]
    yes, sup = flat(P, A)
    V = V[sup]
    Q = Quotient(np.vstack([V, S]))                                    # colour and weak roots divided out: only the centres are left
    print("on", len(V), "unbroken group modulo colour and weak roots: orders (0 = U(1), hypercharge and confining torus included)", Q.orders())
    for a in st:
        if a != "N" and "(" not in a:
            print(a, [Q(n) for n, *_ in st[a]])
    zero = tuple([0] * len(Q.orders()))
    name = lambda *t: sum(np.array(st[a][i][0]) for a, i in t)
    for a, b in (("d", "~d"), ("L or H_d", "H_u")):
        print("mass", a, b, "in the lattice of the vevs:", [[Q(name((a, i), (b, j))) == zero for j in range(len(st[b]))] for i in range(len(st[a]))])
    for t in (("Q", "u", "H_u"), ("Q", "d", "L or H_d"), ("e", "L or H_d", "L or H_d"), ("u", "d", "d"), ("Q", "Q", "Q", "L or H_d"), ("u", "u", "d", "e"), ("L or H_d", "L or H_d", "H_u", "H_u")):
        ok = [c for c in itertools.product(*[range(len(st[a])) for a in t]) if Q(name(*zip(t, c, strict=True))) == zero]
        print(" ".join(t), "allowed by the unbroken group:", ok)
