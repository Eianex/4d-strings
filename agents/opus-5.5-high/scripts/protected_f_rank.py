# ruff: noqa: E501
"""True rank test of F = 0 and of every matrix on a set of vevs, one free coefficient for each hidden invariant (protected-f).

Everything comes from the field list of zero_scan_cache: charges, torsion, m_i >= 0, hidden multiplets (minuscule: every weight once, raising operators with entries 1).
terms(c, legs, S, N)     products of at most N vevs of S that close the fields `legs`: [tuple of components, with repetition]
Family                   the hidden invariants of a product of whole multiplets, as vectors over its weight-zero monomials
fterm(c, S, N)           at a random point of S: F = 0 is linear in the coefficients a; a solution a with every invariant on; then
                             solvable  the image of dF/dphi contains that of dF/da   (so F = 0 has solutions for an open dense set of coefficients)
                             flat      |S| - rank dF/dphi - (gauge directions inside S)
matrices(c, h, hd, S, N) ranks of the mass and Yukawa matrices with random invariant coefficients at a random point (or at PHI)
Run: python FILE CACHE.jsonl SETS.jsonl OUT.jsonl N1,N2,.. [KEY] [WHICH: full|best]
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import protected_f as pf
import zero_scan as zs


class Terms:
    """Products of vevs of ON, by charge (meet in the middle: multisets as small integers and a 64-bit sum of their charges; every hit is checked with whole numbers)."""

    def __init__(self, c, on, n):
        self.c, self.on, self.n = c, list(on), n
        self.nq = c.qi.shape[1]
        self.v = np.c_[c.qi, c.ri, c.co][self.on].astype(np.int64)
        self.r = np.random.default_rng(5).integers(1, 1 << 62, self.nq, dtype=np.int64) | 1
        w = self.v[:, : self.nq] @ self.r
        m, h = np.zeros((1, 0), np.uint8), np.zeros(1, np.int64)
        self.half = [(m, h)]
        for _ in range((n + 1) // 2):
            low = m[:, -1].astype(np.int64) if m.shape[1] else np.zeros(1, np.int64)
            k = len(self.on) - low
            i = np.repeat(np.arange(len(m)), k)
            new = (np.arange(len(i)) - np.repeat(np.cumsum(k) - k, k) + low[i]).astype(np.uint8)
            m, h = np.c_[m[i], new], h[i] + w[new]
            o = np.argsort(h, kind="stable")
            m, h = m[o], h[o]
            self.half.append((m, h))
        self.memo = {}

    def __call__(self, legs):
        """[tuple of components]: every product with at most n vevs that closes the legs."""
        c, nq = self.c, self.nq
        legs = list(legs)
        goal = -c.qi[legs].sum(0).astype(np.int64)
        co0 = c.w - c.co[legs].sum(0)
        r0 = -6 - c.ri[legs].sum(0)
        key = tuple(goal.tolist()), tuple((co0 % self.c.div).tolist()), tuple(r0.tolist())
        if key in self.memo:
            return self.memo[key]
        hg, out = goal @ self.r, []
        for size in range(self.n + 1):
            a = min(size, len(self.half) - 1)
            if size - a > a:
                continue
            (big, hb), (small, hs) = self.half[a], self.half[size - a]
            x = hg - hs
            lo, hi = np.searchsorted(hb, x, "left"), np.searchsorted(hb, x, "right")
            i = np.flatnonzero(hi > lo)
            k = (hi - lo)[i]
            if not len(i):
                continue
            j = np.repeat(lo[i], k) + np.arange(k.sum()) - np.repeat(np.cumsum(k) - k, k)
            m = np.unique(np.sort(np.c_[small[np.repeat(i, k)], big[j]], axis=1), axis=0)
            t = self.v[m].sum(1) if m.shape[1] else np.zeros((len(m), self.v.shape[1]), np.int64)
            ok = np.all(t[:, :nq] == goal, axis=1) & np.all(t[:, nq : nq + 3] <= r0, axis=1) & ~np.any((co0 - t[:, nq + 3 :]) % c.div, axis=1)
            out += [tuple(self.on[q] for q in y) for y in m[ok].tolist()]
        self.memo[key] = out
        return out


class Hidden:
    def __init__(self, c):
        self.c = c
        self.mem = {}
        for i, m in enumerate(c.mult):
            self.mem.setdefault((m, c.type[i]), []).append(i)
        gen, self.ok = pf.generators(c)
        lin = np.random.default_rng(1).normal(size=c.qi.shape[1])
        roots = [r for r, _ in gen if r @ lin > 0]
        ps = {tuple(r.tolist()) for r in roots}
        self.simple = [r for r in roots if not any(tuple((r - p).tolist()) in ps for p in roots if p is not r)]
        self.up = []
        at = {}
        for (m, t), v in self.mem.items():
            for i in v:
                at[m, t, tuple(c.qi[i].tolist())] = i
        for r in self.simple:
            u = {}
            for (m, t), v in self.mem.items():
                for i in v:
                    j = at.get((m, t, tuple((c.qi[i] + r).tolist())))
                    if j is not None:
                        u[i] = j
            self.up.append(u)
        self.kept = {}

    def orbit(self, i):
        return self.c.mult[i], self.c.type[i]

    def invariants(self, fam):
        """fam: sorted tuple of (multiplet, type). ({monomial: row}, rows x unknowns)."""
        if fam in self.kept:
            return self.kept[fam]
        c = self.c
        cnt = Counter(fam)
        parts = [list(itertools.combinations_with_replacement(self.mem[o], k)) for o, k in sorted(cnt.items())]
        # weight zero: total charge equal to that of the allowed products (all of them share it); found by the caller through `goal`
        tot = defaultdict(list)
        for z in itertools.product(*parts):
            m = tuple(sorted(i for y in z for i in y))
            tot[tuple(c.qi[list(m)].sum(0).tolist())].append(m)
        zero = (0,) * c.qi.shape[1]
        mons = tot.get(zero, [])
        at = {m: a for a, m in enumerate(mons)}
        eqs = []
        for u in self.up:
            img = {}
            rows = []
            for m, a in at.items():
                for i, k in Counter(m).items():
                    if i in u:
                        y = list(m)
                        y.remove(i)
                        rows.append((img.setdefault(tuple(sorted([*y, u[i]])), len(img)), a, k))
            e = np.zeros((len(img), len(mons)))
            for r, a, k in rows:
                e[r, a] += k
            eqs.append(e)
        e = np.vstack(eqs) if eqs else np.zeros((0, len(mons)))
        if len(e) and len(mons):
            _, s, v = np.linalg.svd(e, full_matrices=True)
            b = v[int((s > 1e-9).sum()) :].T
        else:
            b = np.eye(len(mons))
        self.kept[fam] = at, b
        return at, b


def table(hid, terms, legsets):
    """{legs: [(monomial of vevs, {unknown: weight})]}, number of unknowns.  A term belongs to the family of multiplets of legs + vevs; unknowns are shared inside a family."""
    out, unk, n = {}, {}, 0
    for legs in legsets:
        lst = []
        for m in terms(legs):
            full = tuple(sorted((*legs, *m)))
            fam = tuple(sorted(hid.orbit(i) for i in full))
            at, b = hid.invariants(fam)
            if not b.shape[1]:
                continue
            if fam not in unk:
                unk[fam] = n
                n += b.shape[1]
            row = b[at[full]]
            k = np.flatnonzero(np.abs(row) > 1e-11)
            if len(k):
                lst.append((m, full, {unk[fam] + int(a): float(row[a]) for a in k}))
        out[legs] = lst
    return out, n


def point(on, seed):
    g = np.random.default_rng(seed)
    return {i: np.exp(g.normal(0, 0.3) + 1j * g.uniform(-np.pi, np.pi)) for i in on}


def rank(a, tol=1e-9):
    if not a.size:
        return 0
    n = np.abs(a).max()
    s = np.linalg.svd(a / n, compute_uv=False) if n else np.zeros(1)
    return int((s > tol * max(s[0], 1e-300)).sum()) if n else 0


def fterm(c, on, n, seed=0, hid=None, w=None):
    """n: largest degree of W."""
    hid = hid or Hidden(c)
    terms = Terms(c, on, n - 1)
    legs = [(i,) for i in c.vev]
    t, nu = table(hid, terms, legs)
    phi = point(on, seed)
    eq = [i for i in c.vev if t[i,]]
    ins = set(on)
    a = np.zeros((len(eq), nu), complex)                    # F_i = sum_u a_iu z_u ; derivative of a monomial: multiplicity of i in the whole monomial
    for r, i in enumerate(eq):
        for m, full, u in t[i,]:
            v = full.count(i) * np.prod([phi[j] for j in m])
            for k, x in u.items():
                a[r, k] += x * v
    ra = rank(a)
    g = np.random.default_rng(seed + 100)
    z = g.normal(size=nu) + 1j * g.normal(size=nu)
    if nu:
        z = z - np.linalg.pinv(a, rcond=1e-9) @ (a @ z)
    # second derivatives: rows eq, columns S
    pos = {j: k for k, j in enumerate(on)}
    hess = np.zeros((len(eq), len(on)), complex)
    for r, i in enumerate(eq):
        for m, full, u in t[i,]:
            co = full.count(i) * sum(x * z[k] for k, x in u.items())
            for j in set(m):
                rest = list(m)
                rest.remove(j)
                hess[r, pos[j]] += co * m.count(j) * np.prod([phi[q] for q in rest])
    rh = rank(hess)
    both = rank(np.c_[hess, a / max(np.abs(a).max(initial=0), 1e-300) * max(np.abs(hess).max(initial=0), 1e-300)]) if len(eq) else 0
    w = w or pf.Walk(c, c.st(zs.HU)[0], c.st(zs.L)[0])
    k = w.margin(pf.bits(on))
    alone = [i for i in eq if len({f for _, f, _ in t[i,]}) == 1]
    return {"degree of W": n, "F": len(eq), "independent F": ra, "unknowns": nu, "rank dF/dphi": rh, "solvable": both == rh, "missing": both - rh, "flat": len(on) - rh - k["moved"], "single-term F": len(alone), "of them outside S": sum(i not in ins for i in alone)}


def matrices(c, h, hd, on, n, seed=0, hid=None, phi=None):
    """{matrix: (rank, wanted)} with one random coefficient for each invariant.  Products with at most n vevs."""
    hid = hid or Hidden(c)
    terms = Terms(c, on, n)
    phi = phi or point(on, seed)
    ms = c.matrices(h, hd)
    legs = sorted({tuple(sorted(f)) for rows, cols, term, _ in ms.values() for a in rows for b in cols if (f := term(a, b)) is not None})
    t, nu = table(hid, terms, legs)
    g = np.random.default_rng(seed + 7)
    z = g.normal(size=nu) + 1j * g.normal(size=nu)
    val = {}
    first = {}
    for k, lst in t.items():
        val[k] = sum(np.prod([phi[j] for j in m]) * sum(x * z[a] for a, x in u.items()) for m, _, u in lst) if lst else 0
        first[k] = min((len(m) for m, _, _ in lst), default=None)
    out = {}
    for tag, (rows, cols, term, want) in ms.items():
        a = np.array([[0 if (f := term(x, y)) is None else val[tuple(sorted(f))] for y in cols] for x in rows], complex).reshape(len(rows), len(cols))
        out[tag] = rank(a, 1e-10), want
    mu = [val.get(tuple(sorted((h, j)))) for j in c.st(zs.L)]
    if any(x is None for x in mu):
        mu = [len(terms(tuple(sorted((h, j))))) for j in c.st(zs.L)]
    out["mu zero"] = not any(mu)
    return out, first


def main(cache, sets, out, degrees, key="", which="full"):
    for s in map(json.loads, open(sets, encoding="utf8")):
        if key and s["key"] not in key.split(",") or not s.get(which):
            continue
        c = next(zs.cache(cache, {s["key"]}))
        at = {n: i for i, n in enumerate(c.name)}
        x = s[which]
        on, hid = [at[n] for n in x["names"]], Hidden(c)
        print(s["key"], {k: v for k, v in x.items() if k != "names"}, "hidden ok", hid.ok, flush=True)
        r = {"key": s["key"], "names": x["names"], "H_u": s["H_u"], "H_d": x["H_d"], "margin": x["margin"], "tests": []}
        for n in map(int, degrees.split(",")):
            t0 = time.time()
            f = fterm(c, on, n, hid=hid)
            m, _ = matrices(c, at[s["H_u"]], at[x["H_d"]], on, n - 2, hid=hid)
            f["short"] = {k: v[1] - v[0] for k, v in m.items() if k != "mu zero" and v[0] < v[1]}
            f["mu zero"] = m["mu zero"]
            r["tests"].append(f)
            print("  ", f, f"{time.time() - t0:.0f} s", flush=True)
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
