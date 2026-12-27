# ruff: noqa: E501, E741
r"""The models by charges (task w-minus).  E8 > SU(3) x SU(2) x SU(6): what commutes with colour and the weak force inside E8 is SU(6), so the shift and the lines are three vectors v, a, b of F_3^6 with sum 0:
    Q_i (3,2): charge x_i      triplets T_ij (3bar,1): x_i + x_j      doublets D_ijk (1,2): x_i + x_j + x_k      singlets x_i - x_j
Hypercharge of the SU(5) kind singles out index 5 (the last one):  Q_i, u_i5, e = i - 5, d_ij, and doublets {i,j,5} with Y = +1/2 or -1/2 against {i,j,k}.
Symmetries that fix the forces and hypercharge permute the indices 0..4.
half_turn(kind): all (v, a, b) with such a permutation r, r v = v, and  A: r a = -a, r b = -b (half turn of the three planes);  B: r a = -a, r b = b (half turn of the plane of a).
second(): the triples of the other E8 with a Weyl element of the same kind.   model(...): the net matter with the weights the symmetry leaves alone.
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import numpy as np
import origin3_quarks as qk
import wminus_flags as W
from origin8_twist import SIMPLE

E8R = np.rint(2 * W.R @ SIMPLE).astype(int) / 2                     # roots in the orthogonal basis


def embed():
    """(alpha1, alpha2, beta, q_0..q_5, Y): colour, weak root, highest weights of the six (3,2)."""
    a1, a2, b = np.eye(8)[0] - np.eye(8)[1], np.eye(8)[1] - np.eye(8)[2], np.eye(8)[3] - np.eye(8)[4]
    q = E8R[(np.rint(E8R @ a1) == 1) & (np.rint(E8R @ a2) == 0) & (np.rint(E8R @ b) == 1)]
    assert len(q) == 6
    B = np.array([a1, a2, b, *q])
    y = np.linalg.lstsq(B, np.array([0, 0, 0] + [1 / 6] * 5 + [-5 / 6]), rcond=None)[0]
    assert np.abs(B @ y - np.array([0, 0, 0] + [1 / 6] * 5 + [-5 / 6])).max() < 1e-9 and abs(2 * y @ y - 5 / 3) < 1e-9
    return a1, a2, b, q, y


A1, A2, B0, QW, Y = embed()
_l = W.ALL @ W.G % 3                                                  # products with the simple roots
_x = W.ALL @ SIMPLE                                                   # a vector of every class
_c = np.rint(_x @ np.array([A1, A2, B0, *QW]).T).astype(int) % 3
CLASS = {tuple(c[3:]): i for i, c in enumerate(_c) if not c[:3].any()}
assert len(CLASS) == 243 and all(sum(k) % 3 == 0 for k in CLASS)


def vec(x):
    """E8 vector (orthogonal basis) with charges x in F_3^6."""
    return _x[CLASS[tuple(int(k) % 3 for k in x)]]


def half_turn(kind):
    """{(v, a, b): r}, r a permutation of 0..4, one representative per orbit of S5."""
    out = {}
    rs = [(0, 1, 2, 3, 4), (1, 0, 2, 3, 4), (1, 0, 3, 2, 4)]
    T = range(3)
    seen = set()
    for r in rs:
        fixv = [x for x in itertools.product(T, repeat=6) if sum(x) % 3 == 0 and all(x[r[i]] == x[i] for i in range(5))]
        odd = [x for x in itertools.product(T, repeat=6) if sum(x) % 3 == 0 and x[5] == 0 and all((x[r[i]] + x[i]) % 3 == 0 for i in range(5))]
        for v in fixv:
            for a in odd:
                for b in odd if kind == "A" else fixv:
                    key = (tuple(sorted(zip(v[:5], a[:5], b[:5], strict=True))), v[5], b[5])
                    if key not in seen:
                        seen.add(key)
                        out[v, a, b] = r
    return out


def integer(m):
    """Integer Weyl matrix (simple-root coordinates) from the matrix mod 3."""
    want = W.lab(np.eye(8, dtype=int) @ m)
    all_ = {int(k): r for k, r in zip(W.lab(W.R), W.R, strict=True)}
    return np.array([all_[int(k)] for k in want])


def second(o, kind):
    """{gram: [(triple, matrix in the orthogonal basis)]}: V fixed, a -> -a, b -> -b (A) or b (B); order 2^k."""
    out = defaultdict(list)
    si = np.linalg.inv(SIMPLE)
    sg = -1 if kind == "A" else 1
    for t in o["triples"]:
        t = t[:3]
        x = W.ALL[list(t)]
        c, m = W.canon(o, x[0], -x[1], sg * x[2])
        if c != t:
            continue
        r = si @ integer(m) @ SIMPLE                                   # row action x -> x r
        k, p = 1, r
        while np.abs(p - np.eye(8)).max() > 1e-6:
            p, k = p @ r, k + 1
        while k % 2 == 0:
            k //= 2
        r = np.linalg.matrix_power(r, k)                               # odd power: same action, order 2^j
        out[W.gram(t)].append((t, r))
    return out


KIND = {(1, 0, 1, 1): ("Q", 1), (0, 1, 1, -1): ("Q", -1), (0, 1, 0, -4): ("u", 1), (1, 0, 0, 4): ("u", -1), (0, 1, 0, 2): ("d", 1), (1, 0, 0, -2): ("d", -1), (0, 0, 1, -3): ("L", 1), (0, 0, 1, 3): ("L", -1), (0, 0, 0, 6): ("e", 1), (0, 0, 0, -6): ("e", -1)}


def raw(w):
    """Left-handed massless matter: (weights, copies of the plane or oscillator index, twisted?, fixed point (f1, f2)); each twisted weight stands for the three points of the quiet plane."""
    t = qk.table()
    r = qk.fam.e8_roots()
    ph = np.rint(r @ w.T).astype(int) % 3
    un = r[(ph[:, 1:3] == 0).all(1) & (ph[:, 0] == 1)]
    out = [(un, np.full(len(un), 3), np.zeros(len(un), int), np.zeros((len(un), 2), int))]
    for f in itertools.product(range(3), repeat=2):
        s = w[0] + f[0] * w[1] + f[1] * w[2]
        a, na = t[int(qk.label(s[:8]))]
        b, nb = t[int(qk.label(s[8:]))]
        n = na[:, None] + nb[None]
        for level, mult in ((12, 1), (6, 3)):
            i, j = np.nonzero(n == level)
            out.append((np.c_[a[i], b[j]] / 3, np.full(len(i), mult), np.full(len(i), 1 + (mult == 3)), np.tile(f, (len(i), 1))))
    return [np.concatenate(z) for z in zip(*out, strict=True)]


def kinds(p):
    lab = np.rint(np.c_[p[:, :8] @ A1, p[:, :8] @ A2, p[:, :8] @ B0, 6 * p[:, :8] @ Y] * 100).astype(int)
    hw = (lab[:, :3] >= 0).all(1)
    return lab, hw


if __name__ == "__main__":
    o = W.orbits()
    for kind in "AB":
        h, s = half_turn(kind), second(o, kind)
        print(kind, "first E8:", len(h), "second E8 triples:", sum(map(len, s.values())), flush=True)
