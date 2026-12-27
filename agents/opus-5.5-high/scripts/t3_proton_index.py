# ruff: noqa: E501, E741
"""Which finite gauge symmetries of T3 can forbid u d d, Q d L, L L e for the three chiral families when every other pair is massive (task t3-proton).

Statement.  Let P be a finite element of the hidden torus that the vevs keep (gauge: P(W) = 1).  A mass from W joins X and X^c with P(X) P(X^c) = P(W) = 1; a mass from K joins them with P(X) P(X^c) = 1.
A vector boson that eats a pair is real.  So number of X minus number of X^c in every class of P does not depend on the vacuum: the charges of the three chiral families are read in the massless spectrum.
Conditions, for every kernel of order 2 (all 873 of Torus.kernels) or 3: the index of every class and kind is >= 0 (otherwise a pair stays massless), and then the operators.
Q, u, d, e: the three chiral fields are in known classes.  L: the light H_u is in some class c of H, H_d in the class with the same P (mu from K or W), so the three L have the index classes too.
udd (and the others) for the chiral fields: allowed if some product is in the class of W.  Extra K pairs can sit in any class: `extra` is not looked at here.
Run: python FILE P CACHE.json OUT.json
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import k_masses as km
from t2_vacuum import Model, hnf, member, rep
from t3_vacuum_two import Torus

OPS = {"udd": ("u", "d", "d"), "QdL": ("Q", "d", "L"), "LLe": ("L", "L", "e"), "QQQL": ("Q", "Q", "Q", "L"), "uude": ("u", "u", "d", "e")}


class Index:
    def __init__(self, m):
        self.m = m
        ra, rb, rw = ([int(6 * Fr(x)) for x in v] + [0] * 10 for v in m.d["colour and weak"])
        self.x = defaultdict(list)
        for v, l in zip(m.v, m.lab, strict=True):
            if min(l[:3]) >= 0 and any(l):
                self.x[km.KIND[int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])]].append(km.project(v, l, ra, rb, rw))
        self.w = [6 * z for z in m.W]
        self.R = [[6 * z for z in r] for r in m.R]

    def lattice(self, idx, ne):
        return hnf([[6 * z for z in self.m.v[ne[i]]] for i in idx] + self.R + [self.w])

    def families(self, h):
        """{kind: Counter(class: index)} or None if an index is negative; classes modulo the kernel, W and the picture changes (roots of the gauge algebra cancel in the index)."""
        out = {}
        for k, o in (("Q", "Qb"), ("u", "ub"), ("d", "db"), ("e", "eb"), ("L", "H"), ("f", "f-"), ("t", "tb")):
            n = Counter(rep(h, v) for v in self.x.get(k, []))
            n.subtract(Counter(rep(h, [-a for a in v]) for v in self.x.get(o, [])))
            if min(n.values()) < 0:
                return None, k
            out[k] = {c: z for c, z in n.items() if z}
        # (1,2)_0 pair among themselves: classes c and -c
        n = Counter(rep(h, v) for v in self.x.get("D", []))
        if any(n[c] != n[rep(h, [-a for a in c])] for c in n) or any(z % 2 for c, z in n.items() if rep(h, [-a for a in c]) == c):
            return None, "D"
        return out, None

    def allowed(self, h, fam):
        out = {}
        for op, kinds in OPS.items():
            f = {k: [c for c, n in fam[k].items() for _ in range(n)] for k in set(kinds)}
            one = [itertools.combinations(f[k], kinds.count(k)) if k != "Q" or kinds.count(k) == 1 else itertools.combinations_with_replacement(f[k], kinds.count(k)) for k in dict.fromkeys(kinds)]
            t = [sum(p, ()) for p in itertools.product(*one)]
            out[op] = [sum(member(h, [sum(z) for z in zip(*x, strict=True)]) for x in t), len(t)]
        return out


if __name__ == "__main__":
    m, t0, p = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time(), int(sys.argv[1])
    T, ix, cache = Torus(m), Index(m), Path(sys.argv[2])
    if not cache.exists():
        cache.write_text(json.dumps(T.kernels(p)))
        print("kernels", round(time.time() - t0), "s", flush=True)
    ker, bad, out = json.loads(cache.read_text()), Counter(), []
    for n, idx in enumerate(ker):
        h = ix.lattice(idx, T.ne)
        fam, why = ix.families(h)
        if fam is None:
            bad[why] += 1
            continue
        out.append({"kernel": n, "fields": len(idx), "split": {k: sorted(v.values(), reverse=True) for k, v in fam.items() if v}, "allowed": ix.allowed(h, fam)})
    print("order", p, len(ker), "kernels; a pair must stay massless:", sum(bad.values()), dict(bad), "| left", len(out), round(time.time() - t0), "s")
    print("split of the families:", Counter(json.dumps(r["split"]) for r in out).most_common(12))
    for o in OPS:
        print(o, "never for the chiral families:", sum(r["allowed"][o][0] == 0 for r in out))
    print("udd never, or QdL and LLe never:", [(r["kernel"], r["fields"], r["split"], r["allowed"]) for r in out if not r["allowed"]["udd"][0] or not (r["allowed"]["QdL"][0] or r["allowed"]["LLe"][0])][:12])
    Path(sys.argv[3]).write_text(json.dumps(out))
