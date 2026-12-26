# ruff: noqa: E501
"""a2cubed_check_engine.Model with a faster `solve` (task wide-2): the same equations for the constants c(g, h), with the phases of one
sample evaluated for all h at once, and shared by the three torsions of one (h, s). Every assertion is kept.
`check` compares the constants with those of the original. Run: python FILE CASE HITS.jsonl NUMBER
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import a2cubed_check_engine as ce
import a2cubed_check_models as cm
import a2cubed_lattices as al
import numpy as np
from a2cubed_check_left import Left

G18, DEN, add = ce.G18, ce.DEN, ce.add


class Fast(ce.Model):
    last = (None, None)

    def bases(self, g, p):
        """base(g, h, p) for every h: {h: array}."""
        ug = self.shift(g)
        x = (p - ug / 2) @ self.met
        d = self.delta_l(g, p) if g[0] % 2 else None
        return {h: x @ (self.shift(h) - ug) + d if g[0] % 2 and h[0] % 2 else x @ self.shift(h) for h in G18}

    def solve(self, torsion):
        key = (np.concatenate([np.ravel(self.shift((1, 0))), np.ravel(self.shift((0, 1))), np.ravel(self.X)])).tobytes()
        if Fast.last[0] != key:
            Fast.last = key, self.equations()
        pot, orbit, val, sols, pairs = Fast.last[1]
        assert len(sols) == 3
        t = {**val, **sols[torsion]}
        self.c = {x: float((pot[x] + t[orbit[x]]) % 1) for x in pairs}

    def equations(self):
        pairs = [(g, h) for g in G18 for h in G18]
        smp = {x: self.samples(*x) for x in pairs}
        bas = {x: self.bases(x[0], smp[x]) for x in pairs}  # phases of the sample of the pair x = (g, h) in the sector g
        edges = defaultdict(list)

        def link(a, b, k):
            edges[a].append((b, k))
            edges[b].append((a, -k))

        for g, h in pairs:
            p, hg = smp[g, h], add(g, h)
            link((g, h), (g, hg), self.const(bas[g, h][h] + self.delta_l(g, p) - bas[g, h][hg]))
            if not (g[0] % 2 and h[0] % 2):
                gi = (-g[0] % 6, -g[1] % 3)
                p = smp[h, gi]
                f = -(p - self.shift(h) / 2) @ self.met @ self.shift(g)
                link((g, h), (h, gi), self.const(f - bas[h, gi][gi]))
        pot, orbit, n = {}, {}, 0
        for start in pairs:
            if start in pot:
                continue
            pot[start], orbit[start] = Fr(0), n
            todo = [start]
            for a in todo:
                for b, k in edges[a]:
                    if b not in pot:
                        pot[b], orbit[b] = (pot[a] + k) % 1, n
                        todo.append(b)
            n += 1
        for a in pairs:
            for b, k in edges[a]:
                assert (pot[a] + k - pot[b]).denominator == 1, ("modular closure fails", a, b)
        val = {}
        for g in G18:
            v = -pot[g, (0, 0)] % 1
            assert val.setdefault(orbit[g, (0, 0)], v) == v, "degeneracy not positive"
        eqs = set()
        even = [a for a in G18 if not a[0] % 2]
        for g, b in pairs:
            m = np.array([bas[g, b][a] + bas[g, b][b] - bas[g, b][add(a, b)] for a in even])
            y = m - m[:, :1]
            assert np.abs(y - np.round(y)).max() < 1e-5, "phases do not match"
            for a, x in zip(even, m[:, 0], strict=True):
                c = add(a, b)
                k = self.const(np.array([x])) + pot[g, a] + pot[g, b] - pot[g, c]
                co = Counter()
                for z, sg in ((a, 1), (b, 1), (c, -1)):
                    o = orbit[g, z]
                    if o in val:
                        k += sg * val[o]
                    else:
                        co[o] += sg
                eqs.add((tuple(sorted((o, w) for o, w in co.items() if w)), k % 1))
        assert all(k == 0 for c, k in eqs if not c), "phases not additive on cyclic pairs"
        assert all((k * DEN).denominator == 1 for _, k in eqs)
        free = sorted(set(range(n)) - set(val))
        sols = [{}]
        for i, o in enumerate(free):
            done = set(free[: i + 1])
            use = [(c, k) for c, k in eqs if {x for x, _ in c} <= done and o in dict(c)]
            sols = [t for s in sols for t in ({**s, o: Fr(v, DEN)} for v in range(DEN)) if all((sum(w * t[x] for x, w in c) + k).denominator == 1 for c, k in use)]
            assert len(sols) < 6000
        self.info = {"orbits of pairs": n, "free orbits": len(free), "torsions": len(sols)}
        return pot, orbit, val, sols, pairs


def check(case, hits, number):
    b = list(al.cases().values())[int(case)]
    lat = Left(b.kinds, b.code.tolist(), b.perm, b.sign)
    R = cm.glue_vectors(lat)
    for i, x in enumerate(open(hits, encoding="utf8")):
        if i % 700:
            continue
        r = json.loads(x)
        h, s = (np.array(r[k], float) / 432 for k in "hs")
        for t in range(3):
            assert ce.Model(lat, ce.a2cubed_right(), R, h, s, t).c == Fast(lat, ce.a2cubed_right(), R, h, s, t).c
        number = int(number) - 1
        if not number:
            break
    print("case", case, "same constants")


if __name__ == "__main__":
    check(*sys.argv[1:])
