# ruff: noqa: E501
"""Superpotential of the SU(3)^7 model on one of the nine sets, with exact SU(3)^6 invariants (task su3-7-nine).

W = exact cubic + one drawn combination of the invariants of every allowed content (one fixed example of the unknown coefficients: seed 1, size 0.5 to 1.5).
Only monomials with vevs of the set and at most one open neutral field, or one pair of charged fields, are expanded.
Used by su3_7_nine_point.py.  Contents made only of A, B, C, P beyond the cubic are left out (N = 2 of the parent, as in su3_7_w.py).
"""

import itertools
import math
from collections import Counter, defaultdict

import numpy as np
import su3_7_nine as nn
import su3_7_pairs as sp
import su3_7_rules as ru
import su3_7_w as sw

EPS = sw.EPS


def expand(fields, pat, comps, fine):
    """Polynomial of a contraction (su3_7_w pattern, legs of a virtual splitting allowed) on given components."""
    link, eps = {}, [list(t) for t in pat[1]]
    ren = lambda x: (x[0], {"b": 1, "c": 2}.get(x[1], x[1]))  # noqa: E731
    virt = {t[0][0] for t in pat[2]} if len(pat) > 2 else set()
    for a, b in pat[0]:
        a, b = ren(a), ren(b)
        link[a], link[b] = b, a
    eps = [[ren(x) for x in t] for t in eps]
    where = {x: k for k, t in enumerate(eps) for x in t}
    out, val = defaultdict(complex), {}
    use = []
    for s, f in enumerate(fields):
        c = comps.get(f, ())
        if s in virt:  # the X index of E_i as epsilon(b_i, c_i)
            c = [((ix[0], b, d), v, x * EPS[ix[1], b, d]) for ix, v, x in c for b in range(3) for d in range(3) if EPS[ix[1], b, d]]
        use.append(c)

    def go(s, vs, co):
        if s == len(fields):
            for t in eps:
                co *= EPS[val[t[0]], val[t[1]], val[t[2]]]
            if co:
                out[tuple(sorted(vs))] += co
            return
        for ix, var, c in use[s]:
            put, good = [], True
            for a, i in enumerate(ix):
                key = (s, a)
                if key in link:
                    if val.get(link[key], i) != i:
                        good = False
                        break
                elif any(val.get(x) == i for x in eps[where[key]]):
                    good = False
                    break
                val[key] = i
                put.append(key)
            if good and fine((*vs, var)):
                go(s + 1, (*vs, var), co * c)
            for key in put:
                del val[key]

    go(0, (), 1.0)
    return {k: v for k, v in out.items() if abs(v) > 1e-12}


class Potential:
    """Polynomials {content: {monomial: coefficient}}; variables 0..63 neutral weight components, then charged copies."""

    def __init__(self, n, seed=1, copies=14):
        self.t = nn.Terms()
        self.on = nn.sets()[n - 1]
        self.seed, self.copies = seed, copies
        self.tag = list(self.t.w.tag)
        self.rows = [r for r in self.t.m]
        self.comp = dict(self.t.comp)
        self.charged = {}
        self.pat = {}
        p = sp.Pairs()
        for k, key in sp.KEYS.items():
            self.charged[k] = ([], [])
            for part, q in enumerate((key, sp.anti(key))):
                for i in p.by[q]:
                    nm, ix, tor, *_ = p.comp[i]
                    self.charged[k][part].append(len(self.tag))
                    self.comp[len(self.tag)] = [(ix[0] if nm[0] == "P" else ix, len(self.tag), 1.0)]
                    self.tag.append(nm)
                    self.rows.append(sp.row(nm, tor).astype(int))
        self.rows = np.array(self.rows)

    def patterns(self, blocks):
        k = ru.text(Counter(blocks))
        if k not in self.pat:
            rng = np.random.default_rng([self.seed, *map(ord, k)])
            gen = sw.split_patterns(blocks, rng, 100) if all(x[0] in "ABDE" for x in blocks) else sw.patterns(blocks, rng, 100)
            ps = list(itertools.islice(gen, self.copies))
            r = rng.uniform(0.5, 1.5, len(ps)) * rng.choice([-1, 1], len(ps)) / max(1, len(ps)) ** 0.5
            nrm = math.prod(math.factorial(c) for c in Counter(blocks).values())
            self.pat[k] = [(p, x / nrm) for p, x in zip(ps, r, strict=True)]
        return self.pat[k]

    def monomials(self, offs, top):
        """{off tuple: [exponents over self.on]} complete list (not only minimal), total degree <= top; offs = tuples of variables."""
        t = self.t
        rows, inv = {}, defaultdict(list)
        for o in offs:
            r = tuple(self.rows[list(o)].sum(0).tolist())
            inv[r].append(o)
        on = self.on
        a, b = on[: len(on) // 2], on[len(on) // 2 :]
        sizes = max(len(o) for o in offs)

        def half(f):
            out = [[] for _ in range(top - sizes + 1)]

            def go(i, left, e):
                if i == len(f):
                    out[top - sizes - left].append(tuple(e))
                    return
                for c in range(left + 1):
                    go(i + 1, left - c, [*e, c])
            go(0, top - sizes, [])
            return [np.array(x, np.int16).reshape(-1, len(f)) for x in out]

        ha, hb = half(a), half(b)
        key = []
        for x in hb:
            q, dd = x @ t.m[b], defaultdict(list)
            for i, z in enumerate(map(tuple, q[:, :7].tolist())):
                dd[z].append(i)
            key.append((q, dd))
        for r, os in inv.items():
            r = np.array(r)
            res = []
            for ka in range(len(ha)):
                ta = ha[ka] @ t.m[a] + r
                kt = list(map(tuple, (-ta[:, :7]).tolist()))
                for kb in range(len(hb) - ka):
                    tb, dd = key[kb]
                    for i, z in enumerate(kt):
                        js = dd.get(z)
                        if js:
                            res += [np.concatenate([ha[ka][i], hb[kb][js[j]]]) for j in t.ok(tb[js] + ta[i])]
            for o in os:
                rows[o] = res
        return rows

    def poly(self, offs, top):
        """{sorted variables: coefficient} of every monomial linear in one of the off tuples."""
        want = defaultdict(set)
        for o, es in self.monomials(offs, top).items():
            for e in es:
                f = [i for i, c in zip(self.on, e, strict=True) for _ in range(c)] + list(o)
                if len(f) > 3:
                    bl = tuple(sorted((self.tag[i] for i in f), key=ru.NAMES.index))
                    if not sw.only_untwisted(Counter(bl)):
                        want[bl].add(tuple(sorted(f)))
        out = self.cubic(offs)
        for bl, ms in want.items():
            cnt = [Counter(m) for m in ms]
            comps = defaultdict(list)
            for i in sorted({i for m in ms for i in m}):
                comps[self.tag[i]] += self.comp[i]
            fine = lambda vs, c=cnt: any(Counter(vs) <= x for x in c)  # noqa: E731
            for p, x in self.patterns(list(bl)):
                for m, v in expand(list(bl), p, comps, fine).items():
                    out[m] = out.get(m, 0) + x * v
        return {m: complex(v).real for m, v in out.items() if abs(v) > 1e-13}

    def cubic(self, offs):
        out = {}
        off = {x for o in offs for x in o}
        comps = defaultdict(list)
        for i in [*self.on, *off]:
            comps[self.tag[i]] += self.comp[i]
        need = [Counter(o) for o in offs]
        inside = set(self.on)
        for x, f, p in sw.cubic_terms():
            for m, v in expand(f, p, comps, lambda vs: True).items():
                if any(Counter([i for i in m if i not in inside]) == c for c in need):
                    out[m] = out.get(m, 0) + x * v
        return out


def evaluate(poly, off, z):
    """Coefficient of the off fields at vevs z (dict or array)."""
    tot = 0
    for m, v in poly.items():
        m = list(m)
        ok = True
        for o in off:
            if o not in m:
                ok = False
                break
            m.remove(o)
        if ok:
            tot += v * math.prod([z[i] for i in m]) if len(m) else v
    return tot
