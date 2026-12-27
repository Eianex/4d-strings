# ruff: noqa: E501
r"""Exact discrete symmetries that keep one H_u of a cubic top massless at every order (task z6ii-forces, content 16).

A set S of vevs leaves the characters of the charge lattice (14 charges, x parity, eta sector) that are 1 on S. A character chi of order N allows
a mass term A B phi^k only if chi(A) chi(B) = 1, at every k. So in each class c at least n(H_u in c) - n(L in 1/c) of the H_u stay
massless: the same for the other pairs. This contains the mixed Higgs and, for large N, the covectors of a2cubed-flat.
`cyclic`: every character of order N trivial on one of the four vev patterns that break SU(4) completely (up to its Weyl group), hence every
symmetry Z_N that can survive in a vacuum with only the Standard Model. A Standard Model rotation is divided out. For each: protected H_u that
contains a component of the cubic top, D-flatness of the largest invariant set (linear programme), the Cartan directions it leaves.
`products`: Z_N x Z_M. `free`: order 2, without asking for the breaking of SU(4).
Run: python FILE FIELDS.json OUT.json [N,N,...]
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np
import z6ii_forces_search as zs
from scipy.optimize import linprog


def smith(rows):
    """(diagonal d, unimodular W): rows W = lattice with elementary entries d on its first len(d) columns (row operations not kept)."""
    a = [[int(x) for x in r] for r in rows]
    m, n = len(a), len(a[0])
    w = [[int(i == j) for j in range(n)] for i in range(n)]

    def col(j, k, t):
        for r in (*a, *w):
            r[j] += t * r[k]

    def swap(j, k):
        for r in (*a, *w):
            r[j], r[k] = r[k], r[j]
    d, i = [], 0
    while i < min(m, n):
        nz = [(abs(a[r][c]), r, c) for r in range(i, m) for c in range(i, n) if a[r][c]]
        if not nz:
            break
        _, r, c = min(nz)
        a[i], a[r] = a[r], a[i]
        swap(i, c)
        done = False
        while not done:
            done = True
            for r in range(i + 1, m):
                t = a[r][i] // a[i][i]
                if t:
                    a[r] = [x - t * y for x, y in zip(a[r], a[i], strict=True)]
                if a[r][i]:
                    a[i], a[r] = a[r], a[i]
                    done = False
            for c in range(i + 1, n):
                t = a[i][c] // a[i][i]
                if t:
                    col(c, i, -t)
                if a[i][c]:
                    swap(i, c)
                    done = False
        d.append(abs(a[i][i]))
        i += 1
    return d, np.array(w, dtype=object)


class Characters:
    def __init__(self, f):
        x = np.array([[*s["q"], s["a"], s["b"]] for s in f.f], dtype=object)
        rel = np.array([[0] * 14 + [2, 0], [0] * 14 + [0, 6]], dtype=object)
        gen = [list(r) for r in {tuple(r) for r in np.vstack([x, rel]).tolist()}]
        b = self.basis(gen)
        inv = np.linalg.inv(np.array(b, float).T)
        c, r = ((inv @ np.array(v, float).T).T for v in (x, rel))
        assert max(np.abs(v - v.round()).max() for v in (c, r)) < 1e-7
        c, r = c.round().astype(int).astype(object), r.round().astype(int).astype(object)
        self.f = f
        d, w = smith(np.vstack([c[f.one], r]))
        c, r = c @ w, r @ w
        assert set(d) == {1} and not c[f.one][:, len(d):].any()   # singlets span a direct summand: the rest is a Standard Model rotation
        self.c, self.r = c[:, :len(d)], r[:, :len(d)]
        self.t = {t: tuple(map(np.array, f.pairs(t))) for t in zs.TYPES}
        self.top = sorted({c[2] for c in f.d["cubic up (Q, u, H)"]})

    @staticmethod
    def basis(rows):
        rows, out, w = [list(map(int, r)) for r in rows], [], len(rows[0])
        for c in range(w):
            while len(nz := [r for r in rows if r[c]]) > 1:
                p = min(nz, key=lambda r: abs(r[c]))
                for r in nz:
                    if r is not p:
                        t = r[c] // p[c]
                        r[:] = [x - t * y for x, y in zip(r, p, strict=True)]
            if nz:
                out.append(nz[0])
                rows = [r for r in rows if r is not nz[0]]
        assert len(out) == w
        return out

    def values(self, on, n):
        """Values in Z_n of every field, one column for each character of order dividing n that is trivial on the fields `on`."""
        d, w = smith(np.vstack([self.c[on], self.r]) if len(on) else self.r)
        d = d + [0] * (self.c.shape[1] - len(d))
        z = np.array(list(itertools.product(*(range(0, n, n // int(np.gcd(x, n))) if x else range(n) for x in d))), dtype=np.int64)
        return (np.array(self.c @ w % n, dtype=np.int64) @ z.T) % n

    def massless(self, lab, neg, n):
        """(H_u beyond the L, {type: pairs without mass}) forced by the classes lab (fields) and neg (their inverses), n classes."""
        def low(p, q):
            return sum(np.maximum((lab[p] == c).sum(0) - (neg[q] == c).sum(0), 0) for c in range(n))
        return low(np.array(self.f.H), np.array(self.f.L)), {t: low(b, a) for t, (a, b) in self.t.items() if t != "L"}

    def keep(self, lab, neg, n, m):
        """Set S of character m if it protects a top H_u and S is D-flat; else a word."""
        f = self.f
        cl = [c for c in range(n) if (lab[f.H, m] == c).sum() > (neg[f.L, m] == c).sum()]
        if not any(lab[h, m] in cl for h in self.top):
            return "protected H_u without the top"
        s = [i for i in f.one if lab[i, m] == 0]
        if not s or linprog(np.zeros(len(s)), A_eq=f.q[s].T / 36., b_eq=-f.t / 36.).status:
            return "not D-flat"
        return s


def scan(ch, lab, neg, n, limit):
    """Counter of (protected H_u, types without mass, Cartan directions left) and the sets with at most `limit` massless pairs in all."""
    h, ms = ch.massless(lab, neg, n)
    tot = h + sum(ms.values())
    out, sets = Counter(), []
    for m in np.flatnonzero((h >= 1) & (tot <= limit)):
        s = ch.keep(lab, neg, n, m)
        if isinstance(s, str):
            out[s] += 1
            continue
        c = ch.f.unbroken(s)
        key = int(h[m]), tuple(t for t in ms for _ in range(int(ms[t][m]))), c[0]
        out[str(key)] += 1
        sets.append((key, s, lab[:, m].tolist()))
    return out, sets


def main(path, out, orders="2,3,4,5,6,7,8"):
    f = zs.Fields(path)
    ch = Characters(f)
    pat, res, found = [p[0] for p in f.su4()], [], {}
    for n in map(int, orders.split(",")):
        for i, on in enumerate(pat):
            v = ch.values(on, n)
            tot = Counter()
            for a in range(0, v.shape[1], 20000):
                x = v[:, a:a + 20000]
                c, s = scan(ch, x, (-x) % n, n, 2)
                tot += c
                for k, y, z in s:
                    if k[2] == 0:
                        found.setdefault((k, tuple(y)), (n, i, z))
            res.append({"Z": [n], "pattern": i, "characters": v.shape[1], "at most two massless": dict(tot)})
            print(res[-1], flush=True)
    for n, m in ((2, 2), (2, 3), (3, 3), (2, 4)):
        for i, on in enumerate(pat):
            va, vb, tot = ch.values(on, n), ch.values(on, m), Counter()
            for a in range(va.shape[1]):
                c, s = scan(ch, va[:, [a]] * m + vb, ((-va[:, [a]]) % n) * m + (-vb) % m, n * m, 2)
                tot += c
            res.append({"Z": [n, m], "pattern": i, "characters": va.shape[1] * vb.shape[1], "at most two massless": dict(tot)})
            print(res[-1], flush=True)
    v = ch.values([], 2)
    c, s = scan(ch, v, v, 2, 1)
    res.append({"Z": [2], "pattern": "none asked", "characters": v.shape[1], "one H_u and nothing else massless": dict(c)})
    print(res[-1])
    sets = [{"H_u protected": k[0], "others massless": k[1], "order": n, "pattern": i, "largest set": list(y), "values": z} for (k, y), (n, i, z) in found.items()]
    sets += [{"H_u protected": 1, "others massless": [], "order": 2, "pattern": None, "Cartan left": k[2], "largest set": y, "values": z} for k, y, z in s]
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump({"scan": res, "sets": sets}, fo)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
