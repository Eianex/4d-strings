# ruff: noqa: E501
"""Is F = 0 solvable on a set of vevs for generic coefficients, degree by degree?  (task generic-count)

W to degree N = sum of a_k I_k over the hidden invariants I_k of every allowed product, a_k free.  At a random point of the set and random a with F = 0 there:
the zeros exist for an open dense set of coefficients if and only if the image of dF/d(vevs) contains the image of dF/da (the pairs (point, a) with F = 0 form a vector
bundle over the generic points, so the projection to a is onto a dense set exactly when this holds at a random point).
Run: python FILE LABELS.pkl CHAR SET.json KEY TOP [ZEROS.json]     SET.json {KEY: [names multiplet.component]}; two seeds; every neutral field gives an equation
"""

import itertools
import json
import math
import sys
import time
from collections import Counter, defaultdict

import numpy as np
from e62f_set_rules import Content
from wide2_chosen import normalise


class Terms:
    def __init__(self, labels, char, on):
        self.c = c = Content(labels, char)
        normalise(c)
        self.on = [c.name.index(x) if isinstance(x, str) else x for x in on]
        self.n = len(self.on)
        self.one = [j for j, t in enumerate(c.type) if t == "1"]
        self.tab = {}
        self.memo = {}

    def table(self, k):
        if k not in self.tab:
            t = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(self.n), k)), np.int16).reshape(-1, k) if k else np.zeros((1, 0), np.int16)
            h = np.zeros(len(t), np.int64)
            hv = self.c.h[self.on]
            with np.errstate(over="ignore"):
                for i in range(k):
                    h += hv[t[:, i]]
            o = np.argsort(h, kind="stable")
            self.tab[k] = h[o], t[o]
        return self.tab[k]

    def rows(self, f, k):
        """Products of k vevs of the set allowed with the fields f."""
        c, f = self.c, list(f)
        with np.errstate(over="ignore"):
            goal = -c.h[f].sum() if f else np.int64(0)
        a = min(k, max(4, (k + 1) // 2))
        h, t = self.table(a)
        hb, tb = self.table(k - a)
        found = []
        for s in range(0, len(hb), 1 << 17):
            with np.errstate(over="ignore"):
                z = goal - hb[s : s + (1 << 17)]
            lo, hi = np.searchsorted(h, z), np.searchsorted(h, z, "right")
            n = hi - lo
            i = np.repeat(np.arange(len(z)), n)
            if not len(i):
                continue
            j = np.arange(len(i)) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)
            x, y = tb[s + i], t[j]
            ok = x[:, -1] <= y[:, 0] if k > a else np.ones(len(x), bool)
            found.append(np.c_[x[ok], y[ok]])
        r = np.concatenate(found) if found else np.zeros((0, k), np.int16)
        if not len(r):
            return r
        v = np.array(self.on)
        s = lambda q: q[f].sum(0) + q[v][r].sum(1)  # noqa: E731
        g, m = s(c.g), -s(c.r) - 6
        r = r[(g[:, 0] % 6 == 0) & (g[:, 1] % 3 == 0) & (m >= 0).all(1) & (m % 6 == 0).all(1)]
        r = [x for x in r if self.ok([*f, *v[x]])]
        return np.array(r, np.int16).reshape(len(r), k)

    def ok(self, f):
        """allowed, with the labels as key (many products share them)."""
        c = self.c
        key = tuple(sorted(f))
        if key not in self.memo:
            self.memo[key] = c.allowed(f) and (v := c.vector(f)) is not None and bool(np.abs(v).max(initial=0) > 1e-9)
        return self.memo[key]


def system(t, top, zero=()):
    """List of (equation, exponents on the set, invariant block, vector) for every monomial with at most one field off, by degree."""
    c = t.c
    out = []
    off = [j for j in t.one if j not in set(t.on)]
    seen = {}
    for k in range(3, top + 1):
        for x in [None, *off]:
            # copies with the same labels share the search
            f = [] if x is None else [x]
            for r in t.rows(f, k - len(f)):
                e = np.bincount(r, minlength=t.n)
                fl = [*f, *(t.on[i] for i in r)]
                if tuple(sorted(fl)) in zero:
                    continue
                ids = tuple(sorted(c.comp[j][0] for j in fl))
                v = c.vector(fl)
                seen.setdefault(ids, len(v))
                out.append((k, x, e, ids, v))
    return out, seen


def test(t, mons, sizes, top, rng, x=None):
    """(independent equations, rank of dF/dvevs, rank of both, equations) with the terms to degree TOP.
    x: a stored point instead of a random one (needed when hidden multiplets are aligned: the random point breaks more)."""
    ms = [m for m in mons if m[0] <= top]
    if not ms:
        return 0, 0, 0, 0, 0
    ids = sorted({m[3] for m in ms})
    at = dict(zip(ids, np.cumsum([0, *(sizes[i] for i in ids)]), strict=False))
    na = sum(sizes[i] for i in ids)
    x = np.exp(rng.normal(0, 0.3, t.n) + 1j * rng.uniform(-math.pi, math.pi, t.n)) if x is None else x
    eq = {}
    lin, size = defaultdict(lambda: np.zeros(na, complex)), defaultdict(float)
    parts = []
    for _, f, e, i, v in ms:
        w = np.prod(x**e)
        for z, k in ([(f, 1)] if f is not None else [(("on", int(q)), int(e[q])) for q in np.flatnonzero(e)]):
            eq.setdefault(z, len(eq))
            lin[z][at[i] : at[i] + len(v)] += k * w * v
            size[z] = max(size[z], abs(k * w) * np.abs(v).max())
            parts.append((eq[z], k * w, e, at[i], v))
    m = np.array([lin[z] for z in eq])
    big = np.array([size[z] for z in eq])
    m = m / big[:, None]
    a = rng.normal(size=na) + 1j * rng.normal(size=na)
    q, s, vt = np.linalg.svd(m, full_matrices=False)
    need = int((s > 1e-8 * s[0]).sum())
    a = a - vt[:need].conj().T @ (vt[:need] @ a)
    j = np.zeros((len(eq), t.n), complex)
    for r, w, e, k, v in parts:
        j[r] += w * (v @ a[k : k + len(v)]) * e / big[r]
    rk = lambda z: int((np.linalg.svd(z, compute_uv=False) > 1e-7).sum())  # noqa: E731
    return need, rk(j), rk(np.hstack([j, m])), len(eq), sum(1 for z in eq if isinstance(z, tuple))


def single(t, mons, top):
    """Equations with exactly one monomial to degree TOP (they force a zero whatever the coefficient)."""
    by = defaultdict(list)
    for m in mons:
        if m[0] <= top and m[1] is not None:
            by[m[1]].append(m)
    return {t.c.name[z]: (len(v), min(m[0] for m in v)) for z, v in by.items() if len({tuple(m[2]) for m in v}) == 1}


def gauge(t, rng, y=None):
    """Dimension of the complexified gauge orbit inside the space of all neutral fields, and how much of it stays on the set."""
    c = t.c
    x = np.zeros(len(c.comp), complex)
    x[t.on] = np.exp(rng.normal(0, 0.3, t.n) + 1j * rng.uniform(-math.pi, math.pi, t.n))
    if y is not None:
        x[t.on] = y
    g = [c.p[:, i] * x / 1e3 for i in range(c.p.shape[1])]
    nr = len(c.raising(c.comp[t.on[0]][0]))
    simple = []
    for r in range(nr):
        m = np.zeros((len(c.comp), len(c.comp)))
        for i in range(len(c.d["mult"])):
            e = c.raising(i)[r]
            for a, b in zip(*np.nonzero(e), strict=True):
                m[c.at[i, int(a)], c.at[i, int(b)]] = e[a, b]
        simple.append(m)
    every = list(simple)
    for _ in range(2):
        for a, b in itertools.product(list(every), simple):
            k = a @ b - b @ a
            if np.abs(k).max() > 1e-9 and not any(np.abs(k * np.abs(z).max() - s * z * np.abs(k).max()).max() < 1e-9 for z in every for s in (1, -1)):
                every.append(k)
    g += [e @ x for e in every] + [e.T @ x for e in every]
    g = np.array(g)
    r = int(np.linalg.matrix_rank(g, tol=1e-7))
    off = [j for j in range(len(c.comp)) if j not in set(t.on)]
    return r, r - int(np.linalg.matrix_rank(g[:, off], tol=1e-7)), 2 * len(every) + int(np.linalg.matrix_rank(c.p[:, :].astype(float)))


def main(labels, char, sets, key, top, zeros=None):  # noqa: C901
    t0 = time.time()
    on, y = json.load(open(sets))[key], None
    if isinstance(on, dict):  # a stored point {name: [re, im]}
        y = np.array([complex(float(a), float(b)) for a, b in on.values()])
        on = list(on)
    t = Terms(labels, int(char), on)
    z0 = set()
    if zeros and zeros != "-":
        z0 = {tuple(sorted(t.c.name.index(a) for a in m)) for m in json.load(open(zeros))["zero monomials"]}
    mons, sizes = system(t, int(top), z0)
    r, inside_, tot = gauge(t, np.random.default_rng(5), y)
    print(key, "vevs", t.n, "gauge orbit", r, "of", tot, "tangent to the set", inside_, f"{time.time() - t0:.0f} s", flush=True)
    cnt = Counter((m[0], m[1] is None) for m in mons)
    for k in range(3, int(top) + 1):
        o = {test(t, mons, sizes, k, np.random.default_rng(s), y) for s in (1, 2)}
        for need, have, both, eq, eon in o:
            print(f"  degree {k}: monomials with one field off {cnt[k, False]}, all on {cnt[k, True]} | equations {eq} ({eon} on the set) independent {need} | rank dF {have}, with dF/da {both} |",
                  "SOLVABLE for generic coefficients" if both == have else f"NOT solvable: {both - have} too many", "| flat directions", t.n - have - inside_, "| single-term equations", single(t, mons, k), flush=True)
    print(f"  {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(*sys.argv[1:])
