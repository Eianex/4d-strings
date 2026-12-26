# ruff: noqa: E501
"""The nine sets of fields of the SU(3)^7 model with a top from a family singlet and the Standard Model group (task su3-7-nine).

count              for each set: F conditions allowed by the lattice, exact relations between them from broken gauge generators, D-flat dimensions.
terms N TOP [OMIT] minimal allowed monomials of every open F condition of set N up to degree TOP, with the span of their exact SU(3)^6 invariants
                   (rank 0 = the invariant vanishes on the set, for any coefficient).
light N...         pairs without mass to every degree (lattice test, Goldstones out).
Run: python FILE count | terms N TOP [OMIT,...] | light N [N ...]
"""

import itertools
import re
import sys
from collections import Counter, defaultdict

import numpy as np
import su3_7_lattice as la
import su3_7_pairs as sp
import su3_7_poly as po
import su3_7_supports as ss
import su3_7_w as sw

# the only other set with the Standard Model group and more D-flat dimensions than conditions (su3_7_nine_read.py every)
TENTH = [2, 3, 10, 16, 21, 30, 35, 39, 42, 43]
SM_BLOCKS = {"Y2": 0, "X1": 2, "X2": 4}


def sets():
    line = next(x for x in (ss.DATA / "su3_7_top_singlets.txt").read_text().splitlines() if "| without: [" in x)
    return [[int(i) for i in r.split(",")] for r in re.findall(r"\}, \[([\d, ]+)\]\)", line.split("| without: ")[1])] + [TENTH]


def roots():
    """Non-diagonal generators of the commutant: (factor, up index, down index, row of rules)."""
    e = np.eye(3, dtype=int)
    out = []
    for i, j in itertools.permutations(range(3), 2):
        d = e[i] - e[j]
        for f, at in SM_BLOCKS.items():
            if f != "X1" or 0 not in (i, j):
                r = np.zeros(19, int)
                r[at : at + 2] = d[0] - d[1], d[1] - d[2]
                out.append((f, i, j, r))
    return out


def count():
    s = la.Search()
    for n, on in enumerate(sets(), 1):
        b, bad = s.violations(np.array(on))
        inside = lambda v, b=b: la.coords(b, v) is not None  # noqa: E731
        kept = [r[:3] for r in roots() if inside(r[3])]
        rel = [r[:3] for r in roots() if inside(s.t - r[3])]
        nb, nr = len([x for x in bad if x >= 0]), len(rel) + 6 * (-1 in bad)
        eq, dim = nb - nr, len(on) - 6 - len(kept)
        print(n, len(on), dict(Counter(s.w.tag[i] for i in on)), "| W itself allowed" if -1 in bad else "| W = 0 on the set", "| F conditions", nb, "exact relations", nr, "left", eq, "| D-flat dimensions", dim, "| excess", dim - eq)


class Terms:
    """Exact invariants restricted to a few weight components."""

    def __init__(self):
        self.w = w = ss.Weights()
        v = po.Vars()
        ov = po.embedding(v, w.md).conj().T @ w.vec.T
        self.comp = {}
        for i in range(64):
            j = np.flatnonzero(np.abs(ov[:, i]) > 1e-9)
            self.comp[i] = [(ix, i, c * ov[k, i].real) for k in j for ix, x, c in v.comps[w.tag[i]] if x == k]
        self.m = np.round(w.m.T).astype(int)

    def name(self, i):
        return f"{self.w.tag[i]}[{''.join(map(str, self.comp[i][0][0])) if len(self.comp[i]) == 1 else f'h{i}'}]"

    def ok(self, t):
        i = np.flatnonzero((t[:, :7] == 0).all(1))
        t = t[i]
        k = t[:, 14:17] - 6
        q1, q2 = t[:, 17] - 1, t[:, 18] - 4
        a = ((t[:, 7:13] % 3) == 0).all(1) & (t[:, 13] % 6 == 0) & ((k % 6 == 0) & (k >= 0)).all(1)
        a &= (q1 >= 0) & (q1 % 3 == 0) & (q1 // 3 <= k[:, 0] // 6) & (q2 >= 0) & (q2 % 6 == 0)
        return i[a]

    def monomials(self, on, offs, top):
        """{off: [(exponents)]}: allowed monomials (vevs of `on`, one field off), minimal under division, total degree <= top."""
        def half(f, out):
            def go(i, left, e):
                if i == len(f):
                    out[top - 1 - left].append(tuple(e))
                    return
                for c in range(left + 1):
                    go(i + 1, left - c, [*e, c])
            go(0, top - 1, [])
            return [np.array(x, np.int16).reshape(-1, len(f)) for x in out]

        a, b = on[: len(on) // 2], on[len(on) // 2 :]
        ha, hb = half(a, [[] for _ in range(top)]), half(b, [[] for _ in range(top)])
        key = []
        for x in hb:
            t, dd = x @ self.m[b], defaultdict(list)
            for i, q in enumerate(map(tuple, t[:, :7].tolist())):
                dd[q].append(i)
            key.append((t, dd))
        out = {x: [] for x in offs}
        for d in range(1, top):
            for x in offs:
                for k in range(d + 1):
                    ta = ha[k] @ self.m[a] + self.m[x]
                    tb, dd = key[d - k]
                    for i, q in enumerate(map(tuple, (-ta[:, :7]).tolist())):
                        js = dd.get(q)
                        if js:
                            for j in self.ok(tb[js] + ta[i]):
                                e = np.concatenate([ha[k][i], hb[d - k][js[j]]])
                                if not any((e >= f).all() for f in out[x]):
                                    out[x].append(e)
        return out

    def rank(self, fields, seed=0, tries=300):
        """Coefficient vectors, over contractions of the content, of the monomial made of the given components (list of indices)."""
        rng = np.random.default_rng(seed)
        blocks = sorted((self.w.tag[i] for i in fields), key=sw.ru.NAMES.index)
        want = tuple(sorted(fields))
        comps = defaultdict(list)
        for i in dict.fromkeys(fields):
            comps[self.w.tag[i]] += self.comp[i]
        cnt = Counter(fields)
        fine = lambda vs: Counter(vs) <= cnt  # noqa: E731
        gen = sw.split_patterns(blocks, rng, tries) if all(x[0] in "ABDE" for x in blocks) else sw.patterns(blocks, rng, tries)
        best, n = 0.0, 0
        for p in itertools.islice(gen, tries):
            n += 1
            if len(p) > 2 and p[2]:
                p = self.virtual(p)
            c = sw.expand(blocks, p, comps, fine).get(want, 0) if p else 0
            best = max(best, abs(c))
            if best > 1e-9:
                break
        return best, n

    @staticmethod
    def virtual(p):
        raise NotImplementedError


def terms(n, top, omit=()):
    t = Terms()
    s = la.Search()
    on = sets()[n - 1]
    bad = [x for x in s.violations(np.array(on))[1] if x >= 0]
    print("set", n, [t.name(i) for i in on])
    on = [i for i in on if i not in omit]
    for x, ms in t.monomials(on, bad, top).items():
        print("F of", t.name(x))
        for e in sorted(ms, key=lambda e: e.sum()):
            f = [i for i, c in zip(on, e, strict=True) for _ in range(c)] + [x]
            if len(f) == 3:
                r = "exact cubic"
            else:
                try:
                    a, k = t.rank(f)
                    r = "allowed" if a else f"ZERO in {k} contractions"
                except NotImplementedError:
                    r = "content of A, B, D, E only: not tested"
            print("  ", len(f), " ".join(t.name(i) + (f"^{c}" if c > 1 else "") for i, c in zip(on, e, strict=True) if c), "|", r, flush=True)


def light(ns):
    s, p = la.Search(), sp.Pairs()
    w, md = s.w, s.w.md
    gen = md.gen.reshape(-1, md.dim, md.dim)
    for n in ns:
        on = np.array(sets()[n - 1])
        b, _ = s.violations(on)
        phi = ss.dflat(w, np.isin(np.arange(64), on), np.random.default_rng(1), 3)[1]
        print("set", n)
        for k in sp.KEYS:
            ta, tb = ([t for t, c in p.types(x).items() for _ in range(c)] for x in (sp.KEYS[k], sp.anti(sp.KEYS[k])))
            m = np.array([[la.coords(b, s.t - sp.row(*x) - sp.row(*y)) is not None for y in tb] for x in ta])
            v = po.Vars(k)
            e, pt = po.embedding(v, md)[:, 64:], np.array(v.part[64:])
            eaten = [int(np.linalg.matrix_rank(e[:, pt == q].conj().T @ (gen @ phi).T, 1e-8)) for q in (1, 2)]
            h = sp.matching(np.where(m, 1, 99), 1)
            print("  ", k, "copies", (len(ta), len(tb)), "eaten", eaten, "mass terms allowed (matching)", h, "| left", max(0, len(ta) - h - eaten[0]), max(0, len(tb) - h - eaten[1]))


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "count":
        count()
    elif a == "terms":
        terms(int(sys.argv[2]), int(sys.argv[3]), [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else ())
    else:
        light([int(x) for x in sys.argv[2:]])
