# ruff: noqa: E501
"""28:666: all maximal sets of triality-neutral vevs S with W outside the lattice spanned by their labels (so W = 0 on S at any order,
an exact R symmetry), D = 0 possible (Cartan), rank 15 and the two ties. Complete tree when it ends in time.
Run: PYTHONPATH=<repo>/src:. python FILE OUT.json SECONDS
"""

import json
import sys
import time
from collections import Counter

import numpy as np
from m8_common import M8
from scipy.optimize import linprog


class Lat:
    """Integer echelon form; the first place counts modulo 3."""

    __slots__ = ("r",)

    def __init__(self, r=None):
        self.r = r or {0: (3, *[0] * 16)}

    def has(self, v):
        for j in range(17):
            if v[j]:
                p = self.r.get(j)
                if p is None or v[j] % p[j]:
                    return False
                q = v[j] // p[j]
                v = [a - q * b for a, b in zip(v, p, strict=True)]
        return True

    def add(self, v):
        r, v = dict(self.r), list(v)
        for j in range(17):
            if not v[j]:
                continue
            if j not in r:
                r[j] = tuple(v if v[j] > 0 else [-a for a in v])
                break
            p = list(r[j])
            while v[j]:
                q = p[j] // v[j]
                p, v = v, [a - q * b for a, b in zip(p, v, strict=True)]
            r[j] = tuple(p if p[j] > 0 else [-a for a in p])
        return Lat(r)


def run(m, n, seconds):
    x = {i: [int(t) for t in m.x[i]] for i in n}
    w = [int(t) for t in m.w]
    q, t = m.x[:, 1:].astype(float), m.trace.astype(float)
    an = {i: round(float(m.f.p[m.g.states[i][0]] @ m.f.trace)) for i in n}
    t0, st, out, seen, memo = time.time(), Counter(), set(), set(), {}

    def flat(s):
        k = tuple(s)
        if k not in memo:
            memo[k] = []
            if len(s) >= 15 and np.linalg.matrix_rank(q[s]) == 15:
                z = linprog(np.r_[-np.ones(len(s)), np.zeros(len(s)), 0], A_eq=np.c_[q[s].T, q[s].T, t], b_eq=np.zeros(16),
                            bounds=[(0, 1)] * len(s) + [(0, None)] * len(s) + [(1, None)], method="highs")
                if z.status == 0:
                    y = [i for i, v in zip(s, z.x[:len(s)] + z.x[len(s):2 * len(s)], strict=True) if v > 1e-7]
                    if np.linalg.matrix_rank(q[y]) == 15 and 38 in y and {22, 24} & set(y):
                        memo[k] = y
        return memo[k]

    def go(lat, no):
        """no: fields switched off by a branch."""
        st["nodes"] += 1
        if time.time() - t0 > seconds:
            st["out of time"] = 1
            return
        if any(lat.has(x[i]) for i in no):
            st["cut: not maximal"] += 1
            return
        on, maybe = [], []
        for i in n:
            if i not in no:
                if lat.has(x[i]):
                    on.append(i)
                elif not lat.add(x[i]).has(w):
                    maybe.append(i)
        y = flat(sorted(on + maybe))
        if not y:
            st["cut: D, rank, ties"] += 1
            return
        maybe = [i for i in maybe if i in y]
        if not maybe:
            out.add(tuple(on))
            return
        k = tuple(sorted(lat.r.items())), tuple(maybe)
        if k in seen:
            st["repeated"] += 1
            return
        seen.add(k)
        i = min(maybe, key=lambda i: (an[i], i))
        go(lat.add(x[i]), no)
        go(lat, no | {i})
    # 84 is on in every D = 0 point (certificate in the report), 38 is the only weak tie
    go(Lat().add(x[84]).add(x[38]), frozenset())
    mx = [s for s in out if not any(set(s) < set(u) for u in out)]
    print(dict(st), "sets", len(out), "maximal", len(mx), dict(sorted(Counter(map(len, mx)).items())), round(time.time() - t0), "s", flush=True)
    return mx


if __name__ == "__main__":
    m = M8()
    r = run(m, m.neutral(m.kept[0]), float(sys.argv[2]))
    json.dump(r, open(sys.argv[1], "w"))
