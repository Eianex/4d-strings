# ruff: noqa: E501, E741, E731, UP031, B007
"""Couplings of T1 or T2 in a vacuum given by its set S of neutral fields on (task t2-vacuum).

For every operator: 0 = no such term with any number of fields of S (exact: lattice test), otherwise the lowest degree in the fields at which the integer
rules allow it (cubic = 3).  Allowed is not computed: only the cubic coefficients are known (modulus 1, times g).
Run: python FILE TABLE.json SETS.json NAME
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from t2_vacuum import Model, hnf, member, summary
from t2_vacuum_solve import sources


def sm(m):
    x = lambda *a: m.by.get(tuple(Fr(b) for b in a), [])  # noqa: E731
    if m.name == "11/3":  # colour = second label for Q
        k = {"Q": x(0, 1, 1, "1/6"), "u": x(1, 0, 0, "-2/3"), "d": x(1, 0, 0, "1/3"), "db": x(0, 1, 0, "-1/3"), "ub": x(0, 1, 0, "2/3")}
    else:
        k = {"Q": x(1, 0, 1, "1/6"), "u": x(0, 1, 0, "-2/3"), "d": x(0, 1, 0, "1/3"), "db": x(1, 0, 0, "-1/3"), "ub": x(1, 0, 0, "2/3")}
    k |= {"L": x(0, 0, 1, "-1/2"), "H": x(0, 0, 1, "1/2"), "e": x(0, 0, 0, 1), "eb": x(0, 0, 0, -1), "n": x(0, 0, 1, 0), "f": x(0, 0, 0, "1/2"), "fb": x(0, 0, 0, "-1/2")}
    return k


class Couplings:
    def __init__(self, m, S, cap=16):
        self.m, self.S, self.cap = m, sorted(S), cap
        self.h = hnf([m.v[i] for i in self.S] + m.R)
        six = lambda w: [int(6 * Fr(x)) for x in w] + [0] * 10  # noqa: E731
        self.r = [six(w) for w in m.d["colour and weak"]]  # colour simple roots a, b and the weak root
        self.ix = {tuple(v): i for i, v in enumerate(m.v)}
        self.w = {i: self.weights(i) for i in range(len(m.v)) if any(m.lab[i])}

    def weights(self, i):
        out, st = {self.m.lab[i][:3]: i}, [i]
        while st:
            j = st.pop()
            for r in self.r:
                for s in (1, -1):
                    k = self.ix.get(tuple(p + s * q for p, q in zip(self.m.v[j], r, strict=True)))
                    if k is not None and self.m.lab[k][:3] not in out:
                        out[self.m.lab[k][:3]] = k
                        st.append(k)
        return out

    def deg(self, *f):
        for ch in itertools.product(*[self.w[i].items() for i in f if any(self.m.lab[i])]):
            if all(sum(x) == 0 for x in zip(*[c[0] for c in ch], strict=True)) and len({c[1] for c in ch}) == len(ch):
                ii = [c[1] for c in ch] + [i for i in f if not any(self.m.lab[i])]
                if not member(self.h, [a - b for a, b in zip(self.m.W, self.m.add(*ii), strict=True)]):
                    return 0
                r = self.m.first(self.S, ii, cap=self.cap, limit=5)
                return -1 if r is None or len(r) < 3 else r[0]
        return 0


def table(c, name, ops):
    n = Counter(c.deg(*o) for o in ops)
    print("  %-10s" % name, "forbidden", n.pop(0, 0), "of", len(ops), " allowed from degree", dict(sorted(n.items())), flush=True)


if __name__ == "__main__":
    m = Model(sys.argv[1])
    S = json.loads(Path(sys.argv[2]).read_text())[sys.argv[3]]
    t0 = time.time()
    xs, w = sources(m, S)
    print(sys.argv[3], "fields on", len(S), "rank", np.linalg.matrix_rank(m.q[S], tol=1e-7), "of", np.linalg.matrix_rank(m.q[m.ne], tol=1e-7), "| terms of W allowed at any degree:", w, "| F sources:", len(xs))
    print("massless to every degree (X, conjugate):", {k: v for k, v in summary(m, S).items() if any(v)})
    c, k = Couplings(m, S), sm(m)
    pr = itertools.product
    top = [(q, u, h, c.deg(q, u, h)) for q, u, h in pr(k["Q"], k["u"], k["H"])]
    print("  Q u Hu    ", sorted(((d, q, u, h) for q, u, h, d in top if d), key=lambda x: (x[0] < 0, x))[:12], Counter(x[3] for x in top))
    table(c, "Q d L", list(pr(k["Q"], k["d"], k["L"])))
    for q in k["Q"]:
        print("     Q", q, "(d or L, field, lowest degree):", sorted(((c.deg(q, d, x), d, x) for d, x in pr(k["d"], k["L"]) if 0 < c.deg(q, d, x) < 6))[:6], flush=True)
    table(c, "L L e", [(a, b, e) for a, b in itertools.combinations(k["L"], 2) for e in k["e"]])
    table(c, "mu: Hu L", list(pr(k["H"], k["L"])))
    table(c, "u u-bar", list(pr(k["u"], k["ub"])))
    table(c, "d d-bar", list(pr(k["d"], k["db"])))
    table(c, "e e-bar", list(pr(k["e"], k["eb"])))
    table(c, "n n", list(itertools.combinations(k["n"], 2)))
    table(c, "f f-bar", list(pr(k["f"], k["fb"])))
    table(c, "L Hu N", [(a, b, x) for a, b in pr(k["L"], k["H"]) for x in m.ne if x not in set(S)])
    table(c, "u d d", [(u, a, b) for u in k["u"] for a, b in itertools.combinations(k["d"], 2)])
    table(c, "Q Q Q L", [(*q, x) for q in itertools.combinations(k["Q"], 3) for x in k["L"]])
    table(c, "u u d e", [(*u, d, e) for u in itertools.combinations(k["u"], 2) for d in k["d"] for e in k["e"]])
    print(round(time.time() - t0), "s")
