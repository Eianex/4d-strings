# ruff: noqa: E501, E741
"""Which sets S can have F = 0 with all their vevs small and different from zero (task t3-small).  Exact integer rules, to every degree.

Along any branch of solutions that shrinks to zero the vevs behave as a_i v^(w_i), w_i > 0, and the terms of least weight of every F_x must cancel: at least two of them.  Hence
  blocked source: F_x has a term m such that every other term of F_x, of any degree, is divisible by m.  Then F_x = m (c + small) and one field of m must be off.
Test: for every field a of m (once more for each repetition) no term of F_x has a smaller power of a.  For squarefree m: Model.first(S without a, x) is None for all a in m.
The coefficient of m has to be different from zero: cubic ones are (computed, modulus g); the degree of m is always reported.
blocked(m, S): {x: m}.  descend: switch one field of a blocked term off, make D = 0 stable again (Torus.alive), keep the children where every pair is still in K.
Run: python FILE LIST.json OUT.json SECONDS [WEIGHT <=]
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model, hnf, member
from t2_vacuum_solve import terms
from t3_point_exact import WEIGHT
from t3_small_list import in_k
from t3_vacuum_two import Torus


class Screen:
    def __init__(self, m):
        self.m, self.T, self.memo = m, Torus(m), {}
        self.at = {i: a for a, i in enumerate(self.T.ne)}

    def has(self, S, x):
        """Is there any term x S^n?  Lattice first, then the integer program."""
        k = (frozenset(S), x)
        if k not in self.memo:
            m = self.m
            self.memo[k] = member(hnf([m.v[i] for i in S] + m.R), [a - b for a, b in zip(m.W, m.v[x], strict=True)]) and m.first(S, x, limit=10) is not None
        return self.memo[k]

    def blocked(self, S, xs=None, stop=False):
        """({x: m}, {x: number of terms up to degree 5})."""
        m = self.m
        xs = m.generates_w(S)[1] if xs is None else xs
        tm, out, cnt = terms(m, S, xs, 4), {}, {}
        for x in xs:
            l = tm.get(x, [])
            cnt[x] = len(l)
            u = l[0] if l else None
            if u is None:
                f = m.first(S, x, limit=10)
                if f is None or len(f) < 3:
                    continue
                u = tuple(sorted(i for i, k in f[1].items() for _ in range(k)))
            cu = Counter(u)
            if any(any(Counter(w)[a] < n for a, n in cu.items()) for w in l):
                continue
            if max(cu.values()) == 1 and not any(self.has([i for i in S if i != a], x) for a in cu):
                out[x] = u
                if stop:
                    break
        return out, cnt

    def alive(self, S):
        on = np.zeros(len(self.T.ne), bool)
        on[[self.at[i] for i in S]] = True
        a = self.T.alive(on)
        return None if a is None else tuple(self.T.ne[int(j)] for j in a)


if __name__ == "__main__":
    m, t0 = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time()
    s, path, top = Screen(m), Path(sys.argv[2]), int(sys.argv[4]) if len(sys.argv) > 4 else 99
    rows = sorted((r for r in json.loads(Path(sys.argv[1]).read_text()) if r["weight"] <= top), key=lambda r: (r["weight"], r["sources"]))
    out, seen = [], {}
    for r in rows:
        k = json.dumps([r["content"], len(r["S"]), r["degrees"]], sort_keys=True)
        if k in seen:
            seen[k]["copies"] += 1
            continue
        if time.time() - t0 > float(sys.argv[3]):
            print("stopped by time")
            break
        b, c = s.blocked(r["S"])
        s.memo.clear()
        q = {"content": r["content"], "weight": r["weight"], "copies": 1, "S": r["S"], "sources": r["sources"], "degrees": r["degrees"], "blocked": {str(x): list(u) for x, u in b.items()}, "blocked by degree": dict(Counter(len(u) + 1 for u in b.values()))}
        seen[k] = q
        out.append(q)
        path.write_text(json.dumps(out))
        print(r["weight"], r["content"], len(r["S"]), r["degrees"], "BLOCKED" if b else "FREE", q["blocked by degree"], round(time.time() - t0), "s", flush=True)
