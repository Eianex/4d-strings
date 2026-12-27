# ruff: noqa: E501, E741, E731, B007
"""What an exact symmetry leaves for the light fields of T3 (task t3-vacuum).  No coefficient enters: 'allowed' = the class of the product is that of W.

For a set S: fields split into classes modulo the lattice of S and the picture-changing roots; in every class the excess over the conjugate class stays
massless.  With those light classes: largest possible rank of the up matrix with one light H_u, of the down and lepton matrices for each choice of H_d among
the doublets (1,2)_-1/2, whether mu is allowed, and how many of the dangerous couplings udd, QdL, LLe, QQQL, uude among light fields are allowed.
Run: python FILE TABLE SETS.json [NUMBER]
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from t2_vacuum import Model, content, hnf, member

X = lambda *x: tuple(Fr(a) for a in x)
KEY = {"Q": X(1, 0, 1, "1/6"), "u": X(0, 1, 0, "-2/3"), "d": X(0, 1, 0, "1/3"), "L": X(0, 0, 1, "-1/2"), "e": X(0, 0, 0, 1), "H": X(0, 0, 1, "1/2")}


def rank(a):
    if not len(a) or not len(a[0]):
        return 0
    a = np.array(a).astype(int)
    r, c = linear_sum_assignment(-a)
    return int(a[r, c].sum())


class Physics:
    def __init__(self, m):
        self.m = m
        six = lambda v: [int(6 * Fr(x)) for x in v] + [0] * 10
        self.ra, self.rb, self.rw = map(six, m.d["colour and weak"])
        self.th = [a + b for a, b in zip(self.ra, self.rb, strict=True)]
        self.ix = {tuple(v): i for i, v in enumerate(m.v)}

    def sub(self, v, *r):
        return [a - sum(b) for a, *b in zip(v, *r, strict=True)]

    def highest(self, j):
        v, go = self.m.v[j], True
        while go:
            go = False
            for r in (self.ra, self.rb, self.rw):
                w = [a + b for a, b in zip(v, r, strict=True)]
                if tuple(w) in self.ix:
                    v, go = w, True
        return self.ix[tuple(v)]

    def light(self, S):
        """{kind: [one field per light multiplet]} (one representative of its class, repeated by multiplicity)."""
        ct, out = content(self.m, S), {}
        for k, x in KEY.items():
            conj = (x[1], x[0], x[2], -x[3])
            if x in ct:
                b = [(v[2], v[0] - v[1]) for v in ct[x].values()]
            else:
                b = [([self.highest(j) for j in v[3]], v[1] - v[0]) for v in ct[conj].values()]
            out[k] = [f[0] for f, n in b if n > 0 for _ in range(n)]
        return out

    def table(self, S):
        m, s = self.m, self.sub
        h, lt = hnf([m.v[i] for i in S] + m.R), self.light(S)
        ok = lambda *p: member(h, [w - sum(a) for w, *a in zip(m.W, *p, strict=True)])
        v = m.v
        yuk = lambda q, u, x: ok(s(v[q], self.th), v[u], s(v[x], self.rw))
        Q, U, D, L, E, H = (lt[k] for k in ("Q", "u", "d", "L", "e", "H"))
        r = {"light": {k: len(x) for k, x in lt.items()}, "up": max([rank([[yuk(q, u, x) for u in U] for q in Q]) for x in set(H)] or [0])}
        best = []
        for x in set(L):
            rest = list(L)
            rest.remove(x)
            best.append({"down": rank([[yuk(q, d, x) for d in D] for q in Q]), "lepton": rank([[ok(v[l], s(v[x], self.rw), v[e]) for e in E] for l in rest]), "mu": any(ok(v[y], s(v[x], self.rw)) for y in H),
                         "QdL": sum(yuk(q, d, l) for q in Q for d in D for l in rest), "LLe": sum(ok(v[a], s(v[b], self.rw), v[e]) for a, b in itertools.combinations(rest, 2) for e in E),
                         "QQQL": sum(ok(v[a], s(v[b], self.ra), s(v[c], self.th, self.rw), s(v[l], self.rw)) for a, b, c in itertools.combinations_with_replacement(Q, 3) for l in rest)})
        best.sort(key=lambda b: (b["mu"], -b["down"] - b["lepton"], b["QdL"]))
        r["H_d choices"] = best
        r["udd"] = sum(ok(v[u], s(v[a], self.rb), s(v[b], self.th)) for u in U for a, b in itertools.combinations(D, 2))
        r["uude"] = sum(ok(v[a], s(v[b], self.rb), s(v[c], self.th), v[e]) for a, b in itertools.combinations(U, 2) for c in D for e in E)
        return r


if __name__ == "__main__":
    from t3_vacuum_split import content_of

    mo = Model(sys.argv[1])
    ph = Physics(mo)
    sets = json.loads(Path(sys.argv[2]).read_text())
    sets = sets.items() if isinstance(sets, dict) else enumerate(x[1] if isinstance(x[0], list) else x for x in sets)
    seen = Counter()
    for n, S in itertools.islice(sets, int(sys.argv[3]) if len(sys.argv) > 3 else None):
        t = ph.table(S)
        print(n, len(S), {k: v for k, v in content_of(mo, S).items() if v}, "up", t["up"], "udd", t["udd"], "uude", t["uude"], t["H_d choices"][:2], flush=True)
