"""Three families on the lattices of det 192, colour and weak anywhere in the rank-22 group.

All gauge roots have level 1 (index_audit_rank22.py). Colour of level k3 = 1 is an A2 of roots, of
level 2 the diagonal of two orthogonal A2; the weak force the same with A1. For each different
spectrum, every colour up to the unbroken Weyl group and every weak force orthogonal to it:

    filter   net 3 (3,2) + 6 (3bar,1) and nothing else coloured, without assuming a hypercharge
    tie      each diagonal has a massless scalar, neutral under it, that breaks its two halves

scan DIR LOG [type ...] [sSTEP]
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE scan ...
"""

import json
import sys
import time
from collections import Counter

import index_audit_rank22 as r22
import numpy as np

EPS = 1e-4
GEN = np.random.default_rng(8).normal(size=22)
LEVELS = ((2, 2), (2, 1), (1, 2), (1, 1))


def gram(x, y):
    return x @ r22.metric(y).T


def lead(ip, x, sub):
    """Indices x dominant for the positive roots sub."""
    return x[(ip[np.ix_(x, sub)] > -EPS).all(1)] if len(sub) and len(x) else x


class Roots:
    """Inner products of the unbroken roots, positive ones."""

    def __init__(self, r):
        self.r, self.ip = r, np.round(gram(r, r)).astype(np.int8)
        self.pos = np.flatnonzero(r @ GEN > 0)
        self.neg = np.argmin(self.ip, 1)

    def orth(self, x, *z):
        for k in z:
            x = x[self.ip[k, x] == 0]
        return x

    def simple_pairs(self, x, p):
        """(a, b) simple roots of an A2 inside x, up to the reflections p, and what is left of p."""
        for a in lead(self.ip, x, p):
            p1 = self.orth(p, a)
            for b in lead(self.ip, x[self.ip[a, x] == -1], p1):
                yield a, b, self.orth(p1, b)

    def colours(self):
        """[(a, b)] and [(a, b, c, d)]."""
        every = np.arange(len(self.r))
        for a, b, p in self.simple_pairs(every, self.pos):
            yield (a, b)
            x = self.orth(every, a, b)
            for c, d, _ in self.simple_pairs(x, p):
                yield (a, b, c, d)


def fingerprint(s, roots):
    """The same for spectra that differ by an isometry of the charges."""
    q = np.vstack([a for a, _ in s.values()])
    n = np.concatenate([b for _, b in s.values()])
    m2 = gram(q, q)**2
    a = np.column_stack([n, m2**2 @ n / 100, (m2 * np.sqrt(m2)) @ n / 100, m2 @ n / 100,
                         (gram(q, roots)**4).sum(1)])
    a = np.round(a, 2) + 0.
    return hash((len(roots), a[np.lexsort(a.T)].tobytes()))


def signed(lab, n, t):
    """Rows with colour labels +-t and their signs times n."""
    plus = (lab == t).all(1)
    minus = (lab == [-x for x in t]).all(1)
    return np.concatenate([np.flatnonzero(plus), np.flatnonzero(minus)]), np.concatenate(
        [n[plus], -n[minus]]), plus.sum()


def weak(x, idx, sn, k):
    """Labels of the candidates on the chosen rows, conjugated."""
    y = x[idx].copy()
    y[k:] *= -1
    return y


def model(q, n, ro, stat):
    """[(levels, colour indices, weak indices)] that pass the filter."""
    lab = np.round(gram(q, ro.r)).astype(int)
    pos, hits = ro.pos, []
    for col in ro.colours():
        k3 = len(col) // 2
        c = np.stack([lab[:, col[0]], lab[:, col[1]]], 1)
        if k3 == 2:
            c += np.stack([lab[:, col[2]], lab[:, col[3]]], 1)
        w = ro.orth(pos, *col)
        if not len(w):
            continue
        ok = np.triu(ro.ip[np.ix_(w, w)] == 0, 1)
        stat[f"pairs {k3}1"] += len(w)
        stat[f"pairs {k3}2"] += int(ok.sum())
        x = lab[:, w]
        i, sn, k = signed(c, n, (0, 1))
        y = weak(x, i, sn, k)
        one, zero, two = ((y == t).astype(float) for t in (1, 0, 2))
        s1, s2 = sn @ one, sn @ two
        d1 = (one * sn[:, None]).T @ zero
        d1 = d1 + d1.T
        d2 = (one * sn[:, None]).T @ one
        good1 = (np.abs(np.abs(s1) - 3) < EPS) & (np.abs(s2) < EPS)
        good2 = ok & (np.abs(np.abs(d1) - 3) < EPS) & (np.abs(d2) < EPS)
        i, sn, k = signed(c, n, (2, 0))
        if len(i):                                         # no net sextet for any weak label
            y = weak(x, i, sn, k)
            one, zero = ((y == t).astype(float) for t in (1, 0))
            good1 &= (np.abs(sn @ one) < EPS) & (np.abs(sn @ zero) < EPS)
            e1 = (one * sn[:, None]).T @ zero
            good2 &= (np.abs(e1 + e1.T) < EPS) & (np.abs((one * sn[:, None]).T @ one) < EPS)
            if abs(sn.sum()) > EPS:
                continue
        hits += [((k3, 1), col, (w[j],)) for j in np.flatnonzero(good1)]
        hits += [((k3, 2), col, (w[j], w[m])) for j, m in np.argwhere(good2)]
        for v, name in ((s1, "1"), (d1[ok], "2")):
            u, m = np.unique(np.round(np.abs(v)).astype(int), return_counts=True)
            for a, b in zip(u.tolist(), m.tolist(), strict=True):
                stat[f"net Q {k3}{name}", a] += b
    return hits


def coroots(ro, col, w):
    r = ro.r
    a, b = r[col[0]], r[col[1]]
    if len(col) == 4:
        a, b = a + r[col[2]], b + r[col[3]]
    return np.array([a, b, r[list(w)].sum(0)])


def ties(la, col, w):
    """(scalars that tie colour, scalars that tie the weak force); None for a level 1 factor. la:
    inner products of the charged massless scalars with the roots."""
    x, y = la[:, col[0]], la[:, col[1]]
    z = la[:, w[0]]
    if len(col) == 4:
        s = (x + la[:, col[2]] == 0) & (y + la[:, col[3]] == 0)
    else:
        s = (x == 0) & (y == 0)
    s &= z + la[:, w[1]] == 0 if len(w) == 2 else z == 0
    return (int((s & ((x != 0) | (y != 0))).sum()) if len(col) == 4 else None,
            int((s & (z != 0)).sum()) if len(w) == 2 else None)


def names(roots):
    """Simple factors as text."""
    ip, left, out = np.round(gram(roots, roots)), set(range(len(roots))), []
    while left:
        grp = [left.pop()]
        for i in grp:
            near = {j for j in left if ip[i, j]}
            left -= near
            grp += near
        out.append((np.linalg.matrix_rank(roots[grp], tol=1e-5), len(grp)))
    return " ".join(r22.sc.label(*x) for x in sorted(out))


def scan(d, log, which, step):
    seen, t0 = set(), time.time()
    for t in which:
        x, stat = r22.Lift(t), Counter()
        for i, h in enumerate(r22.classes(d, t)[::step]):
            s, roots = x.spectrum(h)
            stat["classes"] += 1
            f = fingerprint(s, roots)
            if f in seen:
                continue
            seen.add(f)
            stat["different spectra"] += 1
            q, n = r22.net(s, x.keys)
            v = np.random.default_rng(i).normal(size=22)
            y = q @ r22.metric(v)
            assert abs(n @ y**3 - n @ y * (v @ r22.metric(v)) / 4) < 1e-6 * max(1, n.sum())
            if not len(q) or not len(roots):
                continue
            ro = Roots(roots)
            la = np.vstack([np.round(gram(a, roots)).astype(np.int8) for a, _ in s.values()])
            done = set()
            for lv, col, w in model(q, n, ro, stat):
                stat[f"hit {lv}"] += 1
                tie = ties(la, col, w)
                if 0 in tie:
                    continue
                co = coroots(ro, col, w)
                stat[f"tied {lv}"] += 1
                g = np.abs(np.column_stack([gram(q, q) @ n, gram(q, co)]))
                g = np.round(np.column_stack([n, g]), 2)
                sig = hash((lv, g[np.lexsort(g.T)].tobytes()))
                if sig in done:
                    continue
                done.add(sig)
                stat[f"different {lv}"] += 1
                with open(log, "a") as fo:
                    fo.write(json.dumps({"type": t, "class": i * step, "levels": lv, "group":
                        names(roots), "216 h": np.round(216 * h).astype(int).tolist(),
                        "colour": [int(z) for z in col], "weak": [int(z) for z in w],
                        "co": np.round(co, 7).tolist(), "ties": tie}) + "\n")
        q = {str(k): v for k, v in sorted(stat.items(), key=str) if isinstance(k, tuple)}
        print(json.dumps({"type": t, **{k: v for k, v in stat.items() if isinstance(k, str)},
                          "net Q": q}), len(seen), round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    a = sys.argv[4:]
    scan(sys.argv[2], sys.argv[3], [int(z) for z in a if z.isdigit()] or range(25, 46),
         next((int(z[1:]) for z in a if z[0] == "s"), 1))
