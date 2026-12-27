# ruff: noqa: E501
"""Superpotential of the SU(3)^7 model on one of the nine sets, with exact SU(3)^6 invariants (task su3-7-nine).

W = exact cubic + one drawn combination of the invariants of every allowed content (one fixed example of the unknown coefficients: seed 1, size 0.5 to 1.5).
Only monomials with vevs of the set and at most one open neutral field, or one pair of charged fields, are expanded.
Used by su3_7_nine_point.py.  Contents made only of A, B, C, P beyond the cubic are left out (N = 2 of the parent, as in su3_7_w.py).
"""

import itertools
import math
import pickle
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import su3_7_lattice as la
import su3_7_nine as nn
import su3_7_pairs as sp
import su3_7_rules as ru
import su3_7_w as sw

EPS = sw.EPS
TMP = Path("/tmp/su3-7-nine")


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

    def __init__(self, n, seed=1, tries=200):
        self.t = nn.Terms()
        self.on = nn.sets()[n - 1]
        self.seed, self.tries, self.zero = seed, tries, {}
        self.tag = list(self.t.w.tag)
        self.rows = [r for r in self.t.m]
        self.comp = dict(self.t.comp)
        self.charged = {}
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

    def terms_of(self, f):
        """Index tuples of the fields of a monomial, all colour choices of the neutral A (weight zero ones only)."""
        for c in itertools.product(*[self.comp[i] for i in f]):
            w = np.zeros((6, 3), int)
            for i, (ix, _, _) in zip(f, c, strict=True):
                for (fac, sg), k in zip(sw.axes(self.tag[i]), ix, strict=True):
                    w[fac, k] += sg
            if (w == w[:, :1]).all():
                yield [ix for ix, _, _ in c]

    def compatible(self, bl, f, rng, tries):
        """Contractions whose term on the monomial f (one index per leg) is not zero before symmetrisation: every contraction that can contain f is one of
        these up to a relabelling of equal blocks.  All of them if there are at most `tries`, otherwise a sample; second value: complete or not."""
        if all(x[0] in "ABDE" for x in bl):
            k = list(itertools.islice(sw.split_patterns(list(bl), rng, tries), 20 * tries))
            return k, len(k) < 20 * tries
        opts, total = [], 0
        for ixs in itertools.islice(self.terms_of(f), 6):
            per = []
            for fac in range(6):
                up, dn = [[] for _ in range(3)], [[] for _ in range(3)]
                for s, (nm, ix) in enumerate(zip(bl, ixs, strict=True)):
                    for a, ((g, sg), i) in enumerate(zip(sw.axes(nm), ix, strict=True)):
                        if g == fac:
                            (up if sg > 0 else dn)[i].append((s, a))
                big, small = (up, dn) if len(up[0]) >= len(dn[0]) else (dn, up)
                per.append((big, small, big is up))
            n = math.prod(math.factorial(len(x)) for big, _, _ in per for x in big)
            opts.append((per, n))
            total += n
        out = []
        full = total <= tries
        if full:
            ch = [(per, ps) for per, _ in opts for ps in itertools.product(*[itertools.permutations(range(len(x))) for big, _, _ in per for x in big])]
        else:
            ch = ((per, [rng.permutation(len(x)) for big, _, _ in per for x in big]) for per in (opts[int(rng.integers(len(opts)))][0] for _ in range(tries)))
        for per, ps in ch:
            it, d, e = iter(ps), [], []
            for big, small, isup in per:
                left = []
                for x, y in zip(big, small, strict=True):
                    o = [x[i] for i in next(it)]
                    d += [((p, q) if isup else (q, p)) for p, q in zip(o, y, strict=False)]
                    left.append(o[len(y) :])
                e += list(zip(*left, strict=True))
            out.append((d, e))
        return out, full

    def content(self, bl, ms, comps, fine):
        """Drawn combination of invariants of one content: contractions are added until every monomial that can appear has appeared.
        Monomials that never appear are stored in self.zero with True if all contractions were tried."""
        rng = np.random.default_rng([self.seed, *map(ord, ru.text(Counter(bl)))])
        nrm = math.prod(math.factorial(c) for c in Counter(bl).values())
        tot = defaultdict(float)
        for m in sorted(ms):
            if abs(tot.get(m, 0)) > 1e-12:
                continue
            ps, full = self.compatible(bl, sorted(m, key=lambda i: ru.NAMES.index(self.tag[i])), rng, self.tries)
            hit = False
            for p in ps:
                q = expand(list(bl), p, comps, fine)
                if abs(q.get(m, 0)) > 1e-12:
                    x = rng.uniform(0.5, 1.5) * rng.choice([-1, 1]) / nrm
                    for k, v in q.items():
                        tot[k] += x * complex(v).real
                    hit = True
                    break
            if not hit:
                self.zero[m] = full
        return tot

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

    def poly(self, *jobs):
        """{sorted variables: coefficient} of every monomial linear in one of the off tuples; jobs = (off tuples of one length, highest total degree).
        One call = one W: contents shared by neutral, mass and Yukawa terms get the same drawn combination."""
        want, offs = defaultdict(set), []
        for o_, top in jobs:
            offs += o_
            for o, es in self.monomials(o_, top).items():
                for e in es:
                    f = [i for i, c in zip(self.on, e, strict=True) for _ in range(c)] + list(o)
                    if len(f) > 3:
                        bl = tuple(sorted((self.tag[i] for i in f), key=ru.NAMES.index))
                        if not sw.only_untwisted(Counter(bl)):
                            want[bl].add(tuple(sorted(f)))
        out = self.cubic(offs)
        for bl, ms in sorted(want.items()):
            # two wanted monomials never mix their charged fields: prune on each
            cnt = [Counter(m) for m in sorted(ms)]
            comps = defaultdict(list)
            for i in sorted({i for m in ms for i in m}):
                comps[self.tag[i]] += self.comp[i]
            memo = {}

            def fine(vs, c=cnt, memo=memo):
                k = tuple(sorted(vs))
                if k not in memo:
                    memo[k] = any(Counter(k) <= x for x in c)
                return memo[k]

            for m, v in self.content(bl, ms, comps, fine).items():
                if m in ms:
                    out[m] = out.get(m, 0) + v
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


def build(n, top, seed=1, yuk=None):
    """W on set n: neutral F conditions, all mass matrices (degree <= top) and Q u H_u, Q d H_d couplings (degree <= yuk).  Cached.
    Set 1 is slower: no Yukawa couplings and at most 40 contractions per monomial."""
    yuk = (7 if n == 2 else 0) if yuk is None else yuk
    path = TMP / f"w_{n}_{top}_{seed}_{yuk}.pkl"
    if path.exists():
        return pickle.loads(path.read_bytes())
    p = Potential(n, seed, 200 if n == 2 else 40)
    bad = [x for x in la.Search().violations(np.array(p.on))[1] if x >= 0]
    ch = p.charged
    pairs = [(x, y) for a, b in ch.values() for x in a for y in b]
    # Q (-1,0),+1,1 with u^c (1,0),0,-4 and H_u (0,0),-1,3: the second member of the pair L; Q with d^c (1,0),0,2 and the T3 = -1/2 member of (1,2)_-3
    jobs = [([(x,) for x in bad], top), (pairs, top)]
    if yuk:
        jobs.append(([(q, u, h) for q in ch["Q"][0] for u in ch["u"][0] for h in ch["L"][1]], yuk))
    out = {"set": n, "on": p.on, "bad": bad, "charged": ch, "names": p.tag, "poly": p.poly(*jobs), "zero": p.zero, "rows": p.rows}
    TMP.mkdir(exist_ok=True)
    path.write_bytes(pickle.dumps(out))
    return out
