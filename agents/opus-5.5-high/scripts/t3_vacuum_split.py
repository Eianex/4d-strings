# ruff: noqa: E501, E741, E731, B007
"""Smaller protected sets inside a protected set S: one more character of order p on the lattice of S (task t3-vacuum).

children(S, p): all psi of order p on the lattice of S and the picture-changing roots (order 9 elements of the full group appear here as order 3 ones),
kept if n_F <= n_D + slack, n_F <= maxF and the charges of S' admit a positive relation with full rank.  n_F = fields x outside S' with W - x in the lattice,
minus the broken roots of that class; n_F = 0 with no such x is protection to every order, for any coefficients.
content_of(S): extra pairs massless to every degree, {f: half-charged singlets, D: (1,2)_0, t: triplets 1/6, e, L (Higgs pairs), u, d}, from t2_vacuum.content.
Kernel: t3_vacuum_split.c.
"""

import subprocess
import tempfile
from collections import defaultdict

import numpy as np
from t2_vacuum import hnf, member, summary
from t2_vacuum_scan import coords
from t3_vacuum_two import Torus, dot, nullp

KIND = {"0 0 0 -1": "e", "0 0 0 -1/2": "f", "0 0 1 -1/2": "L", "0 0 1 0": "D", "0 1 0 -2/3": "u", "0 1 0 -1/6": "t", "0 1 0 1/3": "d", "1 0 1 1/6": "Q"}


def content_of(m, S):
    return {KIND[k]: min(v) for k, v in summary(m, S).items()}


class Split:
    def __init__(self, m, binary):
        self.m, self.T, self.bin = m, Torus(m), binary
        self.pos = {i: a for a, i in enumerate(self.T.ne)}

    def frame(self, S):
        """Lattice of S and the roots; sources (every neutral x with W - x in it, S included or not), roots inside, roots r with W - r inside."""
        m = self.m
        h = hnf([m.v[i] for i in S] + m.R)
        co = lambda v: coords(h, v)
        off = lambda v: co([a - b for a, b in zip(m.W, v, strict=True)])
        assert not member(h, m.W)
        X = [(x, off(m.v[x])) for x in m.ne]
        return h, [co(m.v[i]) for i in S], [(x, c) for x, c in X if c], [c for c in map(co, self.T.hidden) if c], [c for c in map(off, self.T.hidden) if c]

    def children(self, S, p, maxF, slack=0, keep=lambda s: True):
        h, cs, X, r0, r1 = self.frame(S)
        z = nullp([coords(h, r) for r in self.m.R], len(h), p)
        cols = cs + [c for _, c in X] + r0 + r1
        mat = np.array([[dot(a, c, p) for c in cols] for a in z], dtype=np.int16)
        with tempfile.NamedTemporaryFile("w", suffix=".txt") as t:
            t.write(f"{p} {len(z)} {len(cs)} {len(X)} {len(r0)} {len(r1)}\n" + "\n".join(" ".join(map(str, r)) for r in mat.tolist()) + "\n")
            t.flush()
            o = subprocess.run([self.bin, t.name, str(self.T.k + 1), str(self.T.k), str(maxF), str(slack)], capture_output=True, text=True, check=True).stdout.splitlines()
        out, bad = [], 0
        idx = np.array([self.pos[i] for i in S])
        for line in o:
            w = line.split()
            c = (np.frombuffer(w[0].encode(), dtype=np.uint8).astype(np.int16) - 48) @ mat[:, : len(cs)] % p
            on = np.zeros(len(self.T.ne), bool)
            on[idx[c == 0]] = True
            al = self.T.alive(on)
            if al is None:
                bad += 1
                continue
            n = list(map(int, w[1:]))
            out.append((n[0] - self.T.k - n[2], n[1] - n[3], n[1], [self.T.ne[i] for i in al]))
        return len(o), bad, out


def signature(m, S):
    """Invariant of S under the Weyl group (hash of refined inner products by sector)."""
    q = m.q[S] @ np.linalg.cholesky(m.gi)
    g = np.round(q @ q.T * 36).astype(np.int64)
    h = (g * 7919 % 10007) ** 2 % 10007
    x = np.array([m.t[i] for i in S]) * 131
    for _ in range(3):
        x = (h @ x + 17 * x) % 1000003
    return tuple(np.sort(x).tolist())


def by_signature(m, sets):
    d = defaultdict(list)
    for s in sets:
        d[signature(m, s)].append(s)
    return [(len(v), v[0]) for v in d.values()]
