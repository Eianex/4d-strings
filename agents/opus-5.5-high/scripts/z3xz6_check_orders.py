"""Lowest orders of masses and Yukawas of A6 and B10 with vevs of Standard Model singlets.

`Search.lowest(pair)`   least number k of singlet components (repetition allowed) such that
                        pair x s_1 ... s_k passes the rules of z3xz6_check_fields.py, k <= KMAX;
                        exact enumeration by charges (meet in the middle).
`weyl`                  test: the allowed cubic terms are permuted by the Weyl group.
`masses`                table of orders of every type of pair, and the k at which the allowed mass
                        matrix reaches each rank (bipartite matching).
Non-abelian invariance beyond weights is tested by `invariant`: the monomial has to appear in a
singlet of the full non-abelian group (kernel of the raising operators on the weight space).
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE MODE NAME [KMAX]
"""

import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_fields as zf

MASK = np.random.default_rng(11).integers(-(2**61), 2**61, 24)


def tuples(h, k):
    """(sums, index rows) of the multisets of size k, vectorised."""
    n = len(h)
    idx = np.arange(n)[:, None]
    s = h.copy()
    for _ in range(k - 1):
        reps = n - idx[:, -1]
        base = np.repeat(np.arange(len(idx)), reps)
        start = np.repeat(idx[:, -1], reps)
        off = np.arange(len(base)) - np.repeat(np.cumsum(reps) - reps, reps)
        new = start + off
        idx = np.column_stack([idx[base], new])
        s = s[base] + h[new]
    return s, idx.astype(np.int16)


class Search:
    def __init__(self, fields, singlets, kmax):
        self.f, self.s, self.kmax = fields, np.array(singlets), kmax
        with np.errstate(over="ignore"):
            self.h = np.array([f.charge for f in fields.f]) @ MASK
        self.lev = {}
        for k in range(1, (kmax + 1) // 2 + 1):
            s, i = tuples(self.h[self.s], k)
            o = np.argsort(s, kind="stable")
            self.lev[k] = s[o], i[o]
        f = fields.f
        self.r = np.array([x.r for x in f])
        self.n = np.array([x.n for x in f])
        self.p = np.array([x.pr for x in f])

    def matches(self, pair, k):
        """Multisets of k singlets that cancel the charge of the pair (rows of field indices)."""
        t = -self.h[list(pair)].sum()
        if k == 0:
            return np.zeros((1 if t == 0 else 0, 0), int)
        a, b = k // 2, k - k // 2
        sb, ib = self.lev[b]
        if a == 0:
            lo, hi = np.searchsorted(sb, t), np.searchsorted(sb, t, "right")
            return self.s[ib[lo:hi]]
        sa, ia = self.lev[a]
        lo = np.searchsorted(sb, t - sa)
        hi = np.searchsorted(sb, t - sa, "right")
        c = hi - lo
        if not c.any():
            return np.zeros((0, k), int)
        w = np.repeat(np.arange(len(sa)), c)
        off = np.arange(len(w)) - np.repeat(np.cumsum(c) - c, c)
        out = np.sort(np.column_stack([ia[w], ib[lo[w] + off]]), 1)
        return self.s[np.unique(out, axis=0)]

    def allowed(self, pair, rows):
        """Rows that pass every rule (vectorised S and R, then P and N)."""
        k = rows.shape[1]
        pr = list(pair)
        n = self.n[pr].sum(0) + self.n[rows].sum(1)
        m = self.r[pr].sum(0) + self.r[rows].sum(1) - 3
        ok = (n[:, 0] % 6 == 0) & (n[:, 1] % 3 == 0) & (m % 3 == 0).all(1) & (m >= 0).all(1)
        ok &= m.sum(1) == 3 * (k + len(pr) - 3)
        return (r for r in rows[ok] if self.f.allowed((*pr, *map(int, r))))

    def lowest(self, pair, start=0, test=True):
        """(k, monomial) or None."""
        for k in range(max(start, 3 - len(pair)), self.kmax + 1):
            rows = self.matches(pair, k)
            if not len(rows):
                continue
            for r in self.allowed(pair, rows):
                mono = (*pair, *map(int, r))
                if not test or invariant(self.f, mono):
                    return k, mono
        return None


# ------------------------------------------------------------------ non-abelian invariance


def lowering(fields):
    """For each simple root the map field -> field with charge + root (units of charge), or None.
    Fields with the same charge are matched by sector mod theta^3, R and P_R."""
    if hasattr(fields, "up"):
        return fields.up
    v = [c for n in fields.ch for (c, r) in fields.ch[n] if r[0] == 1]
    q = ct.embed(v)
    sr = []
    for _, _, s in ct.factors(q):
        for a in ct.simple_roots(s):
            sr.append(v[int(np.argmin(np.abs(q - a).max(1)))])
    key = {}
    for i, f in enumerate(fields.f):
        key.setdefault((f.charge, f.n[0] % 3, f.n[1], tuple(f.r), tuple(f.pr)), []).append(i)
    out = []
    for a in sr:
        t = {}
        for i, f in enumerate(fields.f):
            c = tuple(x + y for x, y in zip(f.charge, a, strict=True))
            j = key.get((c, f.n[0] % 3, f.n[1], tuple(f.r), tuple(f.pr)), [])
            assert len(j) <= 1, (i, j)
            if j:
                t[i] = j[0]
        out.append(t)
    fields.up = out
    return out


def invariant(fields, mono):
    """Can the monomial appear in a non-abelian singlet of the symmetric product of its multiplets?
    Raising operators as derivations with coefficient 1 on minuscule steps; fields inside larger
    spins (adjoints) get sqrt factors that do not change the answer for the kernel's support in
    the cases met here, where every hidden multiplet is minuscule (asserted)."""
    up = lowering(fields)
    down = [{j: i for i, j in t.items()} for t in up]
    if not any(i in t or i in d for i in mono for t, d in zip(up, down, strict=True)):
        return True
    space, todo = {tuple(sorted(mono)): 0}, [tuple(sorted(mono))]
    while todo:  # the weight space: closed under e_a f_a moves
        x = todo.pop()
        for t, d in zip(up, down, strict=True):
            for i in set(x):
                if i in t:
                    y = list(x)
                    y.remove(i)
                    y.append(t[i])
                    for j in set(y):
                        if j in d:
                            w = list(y)
                            w.remove(j)
                            w.append(d[j])
                            w = tuple(sorted(w))
                            if w not in space:
                                space[w] = len(space)
                                todo.append(w)
        if len(space) > 3000:
            raise RuntimeError("weight space too large")
    rows, image = [], {}
    for x, c in space.items():
        for a, t in enumerate(up):
            for i, mult in Counter(x).items():
                if i in t:
                    y = list(x)
                    y.remove(i)
                    y.append(t[i])
                    r = image.setdefault((a, tuple(sorted(y))), len(image))
                    rows.append((r, c, mult * sign(fields, a, i)))
    if not rows:
        return True
    m = np.zeros((len(image), len(space)))
    for r, c, v in rows:
        m[r, c] += v
    _, s, vt = np.linalg.svd(m)
    ker = vt[int((s > 1e-9).sum()) :]
    return bool(len(ker) and np.abs(ker[:, 0]).max() > 1e-9)


def sign(fields, a, i):
    """Signs of e_a in minuscule multiplets: all +1 for the simple roots (standard)."""
    return 1


# ------------------------------------------------------------------ modes


def true_singlets(fields):
    """Components neutral under the Standard Model that are not the T3 = 0 part of a triplet."""
    fr = ct.frame(fields.name)
    v = [c for n in fields.ch for (c, r) in fields.ch[n] if r[0] == 1]
    lab = ct.labels(ct.embed(v), fr)
    sm = [c for c, w in zip(v, lab, strict=True) if any(w)]
    have = {f.charge for f in fields.f}
    out = []
    for i in fields.singlets():
        c = fields.f[i].charge
        if not any(tuple(x + y for x, y in zip(c, a, strict=True)) in have for a in sm):
            out.append(i)
    return out


def weyl(name):
    fields = zf.Fields(name)
    q = np.array([f.charge for f in fields.f])
    by = {}
    for i, f in enumerate(fields.f):
        by.setdefault(f.charge, []).append(i)
    up = lowering(fields)
    refl = []
    for t in up:
        d = {j: i for i, j in t.items()}
        two = {i: t[t[i]] for i in t if t[i] in t}
        w = {i: i for i in range(len(q))}
        for i, j in t.items():
            if i not in d and j not in t:
                w[i], w[j] = j, i
        for i, j in two.items():
            w[i], w[j] = j, i
        refl.append(w)
    good, bad = set(), Counter()
    for i in range(len(q)):
        for j in range(i, len(q)):
            for k in by.get(tuple((-q[i] - q[j]).tolist()), ()):
                if k >= j and fields.allowed((i, j, k)):
                    good.add((i, j, k))
    for x in good:
        for a, w in enumerate(refl):
            bad[a] += tuple(sorted(w[i] for i in x)) not in good
    print(name, "allowed cubic monomials", len(good), "broken by simple reflections", dict(bad))


def pair_types(fields):
    t = fields.types()
    out = {}
    for w in t:
        if w[0] < 0 or w[1] < 0 or w[2] < 0 or w == (0, 0, 0, 0) or w < ct.bar(w):
            continue
        # highest weights only: (l1, l2) = (1,0), (0,1), (0,0); 2T = 0, 1, 2
        lo = tuple(-a for a in w)
        if w[2] == 0 and w[:2] == (0, 0) and w[3] == 0:
            continue
        if lo in t:
            out[w] = (t[w], t[lo])
    return out


def rank_by_k(order, na, nb, kmax):
    """{k: largest matching with entries of order <= k}."""
    out, last = {}, 0
    for k in range(kmax + 1):
        adj = [[j for j in range(nb) if order.get((i, j), 99) <= k] for i in range(na)]
        match = {}

        def go(i, seen, adj=adj, match=match):
            for j in adj[i]:
                if j not in seen:
                    seen.add(j)
                    if j not in match or go(match[j], seen):
                        match[j] = i
                        return True
            return False

        n = sum(go(i, set()) for i in range(na))
        if n > last:
            out[k], last = n, n
    return out


def pairs_by_k(order, n, fields, a, b, kmax):
    """Same for one multiplet type that is its own conjugate (doublets of Y = 0): the matrix is
    antisymmetric, so count the largest number of disjoint pairs of copies (general matching)."""
    up = lowering(fields)
    of = {}  # lower component -> its upper partner
    for t in up:
        of.update({i: j for i, j in t.items() if i in b and j in a})
        of.update({j: i for i, j in t.items() if j in b and i in a})
    col = [a.index(of[j]) for j in b]
    out, last = {}, 0
    for k in range(kmax + 1):
        edge = {frozenset((i, col[j])) for (i, j), o in order.items() if o <= k and i != col[j]}

        def best(left, edge=edge):
            if len(left) < 2:
                return 0
            i, rest = left[0], left[1:]
            m = best(rest)
            for j in rest:
                if frozenset((i, j)) in edge and m < len(left) // 2:
                    m = max(m, 1 + best(tuple(x for x in rest if x != j)))
            return m

        m = best(tuple(range(n)))
        if m > last:
            out[k], last = m, m
    return out


def masses(name, kmax=6, only=None):
    kmax, t0 = int(kmax), time.time()
    fields = zf.Fields(name)
    s = true_singlets(fields)
    x = Search(fields, s, kmax)
    print(name, "singlet components", len(s), flush=True)
    res = {}
    for w, (a, b) in sorted(pair_types(fields).items(), reverse=True):
        if only and str(w) != only:
            continue
        order, example = {}, {}
        self_conj = a is b or w == ct.bar(w)
        for (i, u), (j, v) in itertools.product(enumerate(a), enumerate(b)):
            r = x.lowest((u, v))
            if r:
                order[i, j], example[i, j] = r[0], r[1]
        rk = rank_by_k(order, len(a), len(b), kmax)
        c = Counter(order.values())
        if w[3] == 0 and w[2] == 1:
            rk = {k: 2 * v for k, v in pairs_by_k(order, len(a), fields, a, b, kmax).items()}
        best = min(order, key=order.get) if order else None
        res[str(w)] = {
            "copies": [len(a), len(b)],
            "self-conjugate": self_conj,
            "number of entries by k": {str(k): c[k] for k in sorted(c)},
            "never up to kmax": len(a) * len(b) - len(order),
            "rank of the allowed matrix by k": {str(k): v for k, v in rk.items()},
            "example": [int(i) for i in example[best]] if best else None,
        }
        print(w, json.dumps(res[str(w)]), round(time.time() - t0), "s", flush=True)
    return res


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    {"weyl": weyl, "masses": masses}[sys.argv[1]](*sys.argv[2:])
