# ruff: noqa: E501
"""Exact search tree over ALL sets of vevs that keep one class of baryon triality (triality-old). Integers, except the linear programme of D = 0, which can be left out.

Input: the masks of triality_old_terms.py. A set passes if at once
 1. every extra pair has a mass term with at most K vevs (matchings), with the rows of the cubic top (Q, u, H_u) spare, so that the light fields may contain them;
 2. the up, down and lepton matrices, heavy fields included, have rank 3 with entries of at most K vevs; H_u and H_d are any mixture;
 3. no F equation of an invariant neutral field, on or off, has exactly one term that is on, W up to degree DEG;
 4. `D`: some |v|^2 > 0 for exactly the fields that are on gives D = 0 in the Cartan part with the Fayet-Iliopoulos sign, every U(1) and every hidden root broken;
 3b. `W0`: stronger, for W = 0 as well: no term of W with all its fields on. For generic coefficients W = dW = 0 with nonzero vevs needs it (the zeros of a generic
    polynomial with given monomials are smooth where no variable vanishes), while the equations of the fields that are off may still cancel;
 3c. `small`: stronger, for small vevs: neither may all the terms that are on in an F equation be multiples of one of them, t (1 + c P + ..), P a product of vevs;
 5. `mu=M`: the on entries of order < M do not give all H_u a mass (light doublet whatever its mixture).
`drop=x,y`: leaves out conditions (d e Q u W L up down lepton F) to see which one kills.
A branch dies when a condition is lost for every completion. An open field is probed: if switching it off (on) kills, it is switched on (off).
Without D the answer IMPOSSIBLE is exact for the stated orders; it assumes no cancellation and nonzero coefficients. Time out decides nothing.
Run: python FILE TERMS.npz K DEG SECONDS [D] [W0] [small] [mu=M] [drop=..] [K:d=8 ...] [high=FILE of triality_old_high.py] [save=FILE] [all=N]
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import numpy as np
import protected_two_sets as p2
import triality_old_classes as tc
from scipy.optimize import linprog

Q, U, D, L, E, HU = ps.Q, ps.U, ps.D, ps.L, ps.E, ps.HU
W3 = (0, 0, 2, 0)
DATA = co.DATA + "triality_old_classes_{}.json"


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def matching(adj, want):
    """adj: {row: [columns]}; True if `want` rows can be matched."""
    at, n, left = {}, 0, len(adj)
    if left < want:
        return False

    def go(r, seen):
        for c in adj[r]:
            if c not in seen:
                seen.add(c)
                if c not in at or go(at[c], seen):
                    at[c] = r
                    return True
        return False

    for r in sorted(adj, key=lambda r: len(adj[r])):
        n += go(r, set())
        left -= 1
        if n + left < want:
            return False
    return n >= want


class Need:
    """`want` disjoint entries; each entry has alternative supports."""

    def __init__(self, name, ent, want):
        self.name, self.want = name, want
        self.pairs = sorted(ent)
        self.mask = np.array([m for p in self.pairs for m in ent[p]], np.uint64)
        self.at = np.array([n for n, p in enumerate(self.pairs) for _ in ent[p]], np.int64)
        self.memo = {}

    def adj(self, off):
        ok = np.unique(self.at[(self.mask & np.uint64(off)) == 0])
        key = ok.tobytes()
        out = {}
        for n in ok:
            a, b = self.pairs[n]
            out.setdefault(a, []).append(b)
        return key, out

    def possible(self, off):
        key, a = self.adj(off)
        if key not in self.memo:
            if len(self.memo) > 20000:
                self.memo.clear()
            self.memo[key] = matching(a, self.want)
        return self.memo[key]


def load(path):
    z = np.load(path)
    m = tc.model(str(z["row"]))
    m.vev = [int(i) for i in z["vev"]]
    return m, {k: z[k] for k in z.files}


def higher(m, z, path):
    """Puts the entries of triality_old_high.py (more vevs) in the place of the stored ones."""
    idx, at = {m.name(i): i for i in m.vev}, {i: k for k, i in enumerate(m.vev)}
    name = [[m.name(x) for x in i if x >= 0] for i in z["ids"].tolist()]
    d = json.load(open(path, encoding="utf8"))
    assert d["class"] == int(z["cls"]) and str(d["row"]) == str(z["row"])
    for e in d["entries"]:
        n = name.index(e["entry"])
        ok = z["at"] != n
        mask = np.array([sum(1 << at[idx[f]] for f in t) for _, t in e["terms"]], np.uint64)
        z["mask"] = np.r_[z["mask"][ok], mask]
        z["order"] = np.r_[z["order"][ok], np.array([o for o, _ in e["terms"]], np.int8)]
        z["at"] = np.r_[z["at"][ok], np.full(len(mask), n, np.int32)]


def needs(m, z, kk, h, q, u, drop=()):
    """The list of conditions. kk(type) = K."""
    s = lambda t: co.sets(m, t)  # noqa: E731
    ent = {}
    for n, o, a in zip(z["at"], z["order"], z["mask"], strict=True):
        ent.setdefault(int(n), []).append((int(o), int(a)))
    mass, yuk = {}, {}
    for n, i in enumerate(z["ids"].tolist()):
        (yuk if i[2] >= 0 else mass)[tuple(x for x in i if x >= 0)] = ent.get(n, [])

    def pick(ids, k, src):
        return [a for o, a in src.get(ids, []) if o <= k]

    def small(a):
        a = sorted(set(a), key=lambda x: x.bit_count())
        out = []
        for x in a:
            if not any(y & x == y for y in out):
                out.append(x)
        return out

    def table(rows, cols, f):
        e = {}
        for a in rows:
            for b in cols:
                x = small(f(a, b))
                if x:
                    e[a, b] = x
        return e

    out = []
    for name, t in (("d", D), ("e", E), ("Q", Q), ("u", U), ("W", W3), ("L", L)):
        if name in drop or not s(t) or not s(ps.bar(t)):
            continue
        a, b = s(ps.bar(t)), s(t)
        if name == "L":
            a = [i for i in a if i != h]
        elif name in "Qu" and q is not None:
            b = [i for i in b if i != {"Q": q, "u": u}[name]]
        k0 = kk(name)
        out.append(Need(name, table(a, b, lambda x, y, k=k0, t=t: pick((x, y) if t != W3 or x <= y else (y, x), k, mass)), len(a) if name != "d" and name != "e" else min(len(a), len(b))))
    for name, r1, bars, c1, c2, pool in (("up", s(Q), s(ps.bar(U)), s(U), s(ps.bar(Q)), s(HU)), ("down", s(Q), s(ps.bar(D)), s(D), s(ps.bar(Q)), s(L)), ("lepton", s(L), s(ps.bar(E)), s(E), s(HU), s(L))):
        if name in drop:
            continue
        third = {"up": U, "down": D, "lepton": E}[name]

        sb, sc = frozenset(bars), frozenset(c2)

        def f(a, b, bars=sb, c2=sc, pool=pool, name=name, third=third):
            if a in bars:
                return [] if b in c2 else pick((a, b), kk({"up": "u", "down": "d", "lepton": "e"}[name]), mass)
            if b in c2:
                return pick((b, a), kk("L" if name == "lepton" else "Q"), mass)
            x = []
            for c in pool:
                if c != a:
                    x += pick((min(a, c), max(a, c), b) if third == E else (a, b, c), kk(name), yuk)
            return x

        out.append(Need(name, table([*r1, *bars], [*c1, *c2], f), len(r1) + len(bars) - (name == "lepton")))
    return out, mass


def equations(z, deg, n, small=False):
    """[(masks of what must be on, D)] for each field; D[a, b]: term a makes term b useless for a cancellation. Plain: only a = b, so an equation is broken by a term
    that is alone. small: also when the monomial a divides b, because a (1 + c P + ..) = 0 needs products of vevs P of order one."""
    out = []
    ok = z["wd"] <= deg
    w, w2 = z["w"][ok], z["w2"][ok]
    for i in range(n):
        b = np.uint64(1 << i)
        has = (w & b) != 0
        v = (w[has] & ~b) | (w2[has] & b)
        d = np.eye(len(v), dtype=bool)
        if small and len(v):
            x = np.stack([(z["wm"][ok][has] == j).sum(1) for j in range(n)], 1)
            d = (x[:, None] <= x[None]).all(2)
        out.append((v, d))
    return out


class Tree:
    def __init__(self, m, need, eq, dflat=True, mu=None, seconds=600, terms=()):
        self.terms = np.array(terms, np.uint64)
        self.m, self.need, self.eq, self.n = m, need, [e for e in eq if len(e[0])], len(m.vev)
        self.full = (1 << self.n) - 1
        self.dflat, self.mu, self.end = dflat, mu, time.time() + seconds
        g = m.g
        pos = [g.s.index(i) for i in m.vev]
        self.a, self.b = g.A[:, pos], g.b
        s = np.abs(self.a).max(1)
        self.a, self.b = self.a / s[:, None], self.b / s
        self.roots = [sum(1 << k for k in r) for r in p2.breaking(m)]
        self.stat = dict.fromkeys(("nodes", "F", "D", "mu", *(x.name for x in need)), 0)
        self.dmemo = {}

    def support(self, off):
        """Mask of the fields that can be on in a D-flat point without `off`; 0 if none breaks everything."""
        if off in self.dmemo:
            return self.dmemo[off]
        k = [i for i in range(self.n) if not off >> i & 1]
        r = 0
        a = self.a[:, k]
        if np.linalg.matrix_rank(a, tol=1e-7) == self.m.g.r:
            n = len(k)
            z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -self.b], b_eq=np.zeros(len(a)), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
            if z.status == 0:
                r = sum(1 << i for i, y in zip(k, z.x[:n], strict=True) if y > 1e-6)
                if np.linalg.matrix_rank(self.a[:, list(bits(r))], tol=1e-7) < self.m.g.r or any(not c & r for c in self.roots):
                    r = 0
        if len(self.dmemo) > 50000:
            self.dmemo.clear()
        self.dmemo[off] = r
        return r

    def reduce(self, on, off, probe=True):
        """Forced moves. None if the branch is dead."""
        while True:
            before = on, off
            if on & off:
                return None
            for v, d in self.eq:
                k = np.flatnonzero((v & np.uint64(off)) == 0)
                if not len(k):
                    continue
                part = v[k] & np.uint64(self.full & ~on)
                full = k[part == 0]
                if len(full):
                    top = next((t for t in full if d[t, full].all()), None)
                    if top is None:
                        continue
                    rest = part[~d[top, k]]  # at least one of these must come on: what they share is on
                    if not len(rest):
                        self.stat["F"] += 1
                        return None
                    on |= int(np.bitwise_and.reduce(rest))
                else:
                    top = next((t for t in range(len(k)) if d[k[t], k].all()), None)  # it can never be on
                    if top is not None and int(part[top]).bit_count() == 1:
                        off |= int(part[top])
                if on & off:
                    self.stat["F"] += 1
                    return None
            if len(self.terms):
                part = (self.terms & np.uint64(self.full & ~on))[(self.terms & np.uint64(off)) == 0]
                if (part == 0).any():
                    self.stat["F"] += 1
                    return None
                for p in part[(part & (part - np.uint64(1))) == 0]:
                    off |= int(p)
                if on & off:
                    return None
            for x in self.need:
                if not x.possible(off):
                    self.stat[x.name] += 1
                    return None
            if self.mu is not None and matching(self.mu.adj(self.full & ~on)[1], self.mu.want):
                self.stat["mu"] += 1
                return None
            if self.dflat:
                r = self.support(off)
                if on & ~r or not r:
                    self.stat["D"] += 1
                    return None
                off |= self.full & ~r
            if (on, off) != before:
                continue
            if probe:
                for i in bits(self.full & ~on & ~off):
                    b = 1 << i
                    if any(not x.possible(off | b) for x in self.need) or (self.dflat and not self.support(off | b)):
                        on |= b
            if (on, off) == before:
                return on, off

    def broken(self, v, d, s):
        """Is this F equation spoiled with exactly the fields s on?"""
        k = np.flatnonzero((v & np.uint64(self.full & ~s)) == 0)
        return any(d[t, k].all() for t in k)

    def settled(self, s):
        """F and mu with exactly the fields s on."""
        if len(self.terms) and ((self.terms & np.uint64(self.full & ~s)) == 0).any():
            return False
        if any(self.broken(v, d, s) for v, d in self.eq):
            return False
        return self.mu is None or not matching(self.mu.adj(self.full & ~s)[1], self.mu.want)

    def go(self, on=0, off=0):
        """Yields sets (masks) that pass; every completion of a dead branch is excluded."""
        todo = [(on, off)]
        while todo:
            on, off = todo.pop()
            if time.time() > self.end:
                raise TimeoutError
            self.stat["nodes"] += 1
            x = self.reduce(on, off)
            if x is None:
                continue
            on, off = x
            s = self.full & ~off
            if self.settled(s):
                yield s
                if s == on:
                    continue
            # branch: the F equation (or a mu entry) with the fewest open fields
            best = None
            for v, d in self.eq:
                k = np.flatnonzero((v & np.uint64(off)) == 0)
                part = v[k] & np.uint64(self.full & ~on)
                full = k[part == 0]
                top = next((t for t in full if d[t, full].all()), None)
                if not len(k) or (len(full) and top is None):
                    continue
                if not len(full) and best is not None and not self.broken(v, d, s):
                    continue
                p = min((int(p) for p in (part[~d[top, k]] if len(full) else part) if p), key=int.bit_count)
                key = (not len(full), len(part), p.bit_count())
                if best is None or key < best[0]:
                    best = key, p
            if len(self.terms) and (best is None or best[0][0]):
                part = [int(p) for p in (self.terms & np.uint64(self.full & ~on))[(self.terms & np.uint64(off)) == 0]]
                if part:
                    best = (), min(part, key=int.bit_count)
            if best is None:
                rest = s & ~on
                if not rest:
                    continue
                i = next(bits(rest))
            else:
                i = max(bits(best[1]), key=lambda j: sum(int(((v >> np.uint64(j)) & np.uint64(1)).sum()) for v, _ in self.eq))
            todo += [(on, off | 1 << i), (on | 1 << i, off)]


def main(path, k, deg, seconds, *opt):
    tc.watch()
    m, z = load(path)
    k, deg = int(k), int(deg)
    assert k <= int(z["k"]) and deg <= int(z["deg"])
    o = dict((x.split("=", 1) if "=" in x and not x.startswith("K:") else (x, True)) for x in opt)
    more = {x[2:].split("=")[0]: int(x.split("=")[1]) for x in opt if x.startswith("K:")}
    drop = o.get("drop", "").split(",")
    if "high" in o:
        higher(m, z, o["high"])
    good = []
    if "control" not in o:
        light = next(r["cubic tops"] for r in json.load(open(DATA.format(str(z["row"])), encoding="utf8"))["characters"] if r["class"] == int(z["cls"]))
        good = [t for t in m.cubic_up() if [m.name(i) for i in t] in light]
    if "control" in o:  # masses only, no spare rows
        good = [(None, None, None)]
    for q, u, h in [t for t in good if "H_u" not in o or o["H_u"] == m.name(t[2])]:
        t0 = time.time()
        need, mass = needs(m, z, lambda n: more.get(n, k), h, q, u, drop)
        mu = None
        if "mu" in o:
            e = {}
            ent = {}
            for n, od, a in zip(z["at"], z["order"], z["mask"], strict=True):
                if od < int(o["mu"]):
                    ent.setdefault(int(n), []).append(int(a))
            for n, i in enumerate(z["ids"].tolist()):
                if i[2] < 0 and m.g.type[i[0]] == HU and n in ent:
                    e[i[0], i[1]] = ent[n]
            mu = Need("mu", e, len(co.sets(m, HU)))
        eq = [] if "F" in drop else equations(z, deg, len(m.vev), "small" in o)
        t = Tree(m, need, eq, "D" in o, mu, float(seconds), z["w"][z["wd"] <= deg] if "W0" in o else ())
        tag = f"content {z['row']} class {int(z['cls'])} top {[i and m.name(i) for i in (q, u, h)]} K {k} {more or ''} W degree {deg} {' '.join(x for x in opt if x[:2] != 'K:' and x[:4] not in ('save', 'all='))}"
        found, best = [], None
        try:
            for s in t.go():
                found.append(s)
                if best is None:
                    print("  first set after", t.stat["nodes"], "nodes,", s.bit_count(), "fields:", [m.name(m.vev[i]) for i in bits(s)], flush=True)
                if len(found) >= int(o.get("all", 1)):
                    break
                best = s
            word = f"POSSIBLE, {len(found)} found" if found else "IMPOSSIBLE"
        except TimeoutError:
            word = f"TIME, {len(found)} found"
        print(tag, "|", word, t.stat, round(time.time() - t0, 1), "s", round(cm.memory()), "MB", flush=True)
        if "save" in o and found:
            with open(o["save"], "a", encoding="utf8", newline="\n") as f:
                for s in found:
                    f.write(json.dumps({"tag": tag, "row": str(z["row"]), "class": int(z["cls"]), "H_u": h and m.name(h), "set": [[int(v) for v in m.g.comp[m.vev[i]]] for i in bits(s)]}, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
