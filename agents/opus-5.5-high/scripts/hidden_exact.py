# ruff: noqa: E501, E741
"""Exact replacement of rule I of a2cubed_51_check_rules.py (the hidden-spin shortcut): projection on the invariants of the whole
hidden group, computed on full multiplets (task rule-i-audit).

A monomial of states with total weight zero is allowed if and only if it has a non-zero coefficient in some invariant of the product
of the full multiplets of its states. The fields commute, so repeated copies are symmetrised by the monomial basis itself.
Invariants = kernel of the raising operators of the simple roots on the weight-zero monomials.

The operators are built from the field list alone. For a simple root a and a state with u steps up and l steps down along a, the
entry of E_a to the next state is +sqrt(u (l + 1)) (weights of multiplicity one: positive entries are a consistent choice); then
[E_a, F_b] = delta_ab H_a is CHECKED on every multiplet. A weight that occurs twice inside one multiplet stops the code.

Group(c, "hidden")  roots of c.hroots (orthogonal to colour and weak isospin; some carry hypercharge)
Group(c, "all")     every non-abelian root, colour and weak isospin included (control)
"""

import itertools
import os
from collections import defaultdict
from fractions import Fraction

import numpy as np

TOL = 1e-9
BIG = int(os.environ.get("HIDDEN_BIG", 6000))                         # largest connected block of weight-zero monomials solved (dense: 6000 -> 0.3 GB)


class Group:
    def __init__(self, c, which="hidden"):
        self.c, self.which = c, which
        pos = [np.array(r) for r in c.hroots]
        if which == "all":
            pos = [np.array(r) for r in c.roots if tuple(r) > tuple(-r)]
        known = {tuple(r) for r in pos}
        self.pos = pos
        self.simple = [r for r in pos if not any(tuple(r - s) in known for s in pos)]
        self.lam = np.array([c.dynkin(r) for r in self.simple]).reshape(len(self.simple), len(c.id)).T   # Dynkin labels of every state
        at, twice = {}, set()
        for i in range(len(c.id)):
            k = c.id[i][0], tuple(c.q[i])
            if k in at:
                twice.add(k)
            at[k] = i
        # a weight that occurs twice inside one multiplet (the two neutral states of a colour octet): its whole multiplet is left
        # out of the operators (self.open); allowed only if those states carry no weight of this group, otherwise inside() says None
        self.open = {m for m, _ in twice}
        self.up = [{} for _ in self.simple]                              # a -> {i: j} with q_j = q_i + root a, same multiplet
        for a, r in enumerate(self.simple):
            for i in range(len(c.id)):
                if c.id[i][0] in self.open:
                    continue
                j = at.get((c.id[i][0], tuple(c.q[i] + r)))
                if j is not None:
                    self.up[a][i] = j
        self.bad = {i for i in range(len(c.id)) if c.id[i][0] in self.open and self.lam[i].any()} if self.simple else set()
        for m in self.open:                                              # if one state of an open multiplet is charged, all of it is undecided
            mem = [i for i in range(len(c.id)) if c.id[i][0] == m]
            if self.bad & set(mem):
                self.bad |= set(mem)
        # orbits: connected components under the simple roots
        par = list(range(len(c.id)))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        for u in self.up:
            for i, j in u.items():
                par[find(i)] = find(j)
        self.orb = [find(i) for i in range(len(c.id))]
        self.members = defaultdict(list)
        for i, o in enumerate(self.orb):
            self.members[o].append(i)
        self.coef = [{} for _ in self.simple]                           # a -> {i: entry of E_a from i to up[a][i]}
        self.sq = [{} for _ in self.simple]                             # the squared moduli, integers
        for o, mem in self.members.items():
            if len(mem) > 1:
                self._operators(o, mem)
        self.cache = {}
        self.stats = defaultdict(int)

    def _operators(self, o, mem):
        down = [{j: i for i, j in u.items()} for u in self.up]
        edges = []
        for a in range(len(self.simple)):
            for i in mem:
                if i in self.up[a]:
                    u = l = 0
                    k = i
                    while k in self.up[a]:
                        k, u = self.up[a][k], u + 1
                    k = i
                    while k in down[a]:
                        k, l = down[a][k], l + 1
                    assert self.lam[i, a] == l - u, ("incomplete root string", self.c.id[i], a)
                    self.sq[a][i] = u * (l + 1)
                    edges.append((a, i))
        for i in mem:                                                    # states at the top or bottom of every string
            for a in range(len(self.simple)):
                if i not in self.up[a] and i not in down[a]:
                    assert self.lam[i, a] == 0, ("incomplete root string", self.c.id[i], a)
        for a, b in itertools.permutations(range(len(self.simple)), 2):   # with positive entries [E_a, F_b] = 0 needs only the moduli
            for i in mem:
                lo, hi = down[b].get(i), self.up[a].get(i)
                p1 = self.up[a].get(lo) if lo is not None else None
                p2 = down[b].get(hi) if hi is not None else None
                assert p1 == p2, ("the two paths end in different states", self.c.id[i])
        for a, i in edges:
            self.coef[a][i] = float(np.sqrt(self.sq[a][i]))
        # check: [E_a, F_b] = delta_ab H_a on this multiplet
        pos = {i: k for k, i in enumerate(mem)}
        e = [np.zeros((len(mem), len(mem))) for _ in self.simple]
        for a in range(len(self.simple)):
            for i in mem:
                if i in self.up[a]:
                    e[a][pos[self.up[a][i]], pos[i]] = self.coef[a][i]
        for a, b in itertools.product(range(len(self.simple)), repeat=2):
            z = e[a] @ e[b].T - e[b].T @ e[a]
            want = np.diag(self.lam[mem, a].astype(float)) if a == b else 0.0
            assert np.abs(z - want).max() < 1e-12, ("not a representation", self.c.id[mem[0]], a, b)

    # ---- monomials -------------------------------------------------------------------------------------------------------------------
    def space(self, orbs):
        """All weight-zero monomials (sorted tuples of states) of a multiset of orbits."""
        part = {(0,) * len(self.simple): [()]}
        for o, group in itertools.groupby(sorted(orbs)):
            n = len(list(group))
            new = defaultdict(list)
            for combo in itertools.combinations_with_replacement(self.members[o], n):
                w = tuple(int(x) for x in self.lam[list(combo)].sum(0))
                for w0, lst in part.items():
                    w1 = tuple(a + b for a, b in zip(w0, w, strict=True))
                    new[w1].extend(x + combo for x in lst)
            part = new
        return [tuple(sorted(x)) for x in part.get((0,) * len(self.simple), [])]

    def raise_(self, a, mono):
        """E_a on a monomial: {image monomial: coefficient}."""
        out = defaultdict(float)
        for i in set(mono):
            if i in self.up[a]:
                y = list(mono)
                y.remove(i)
                out[tuple(sorted([*y, self.up[a][i]]))] += mono.count(i) * self.coef[a][i]
        return out

    def invariants(self, orbs, exact=False, mask=False):
        """(monomials, basis of the invariants as rows). exact=True: rational arithmetic (only if every squared modulus is 1).
        mask=True: (monomials, boolean array: the monomial has a non-zero coefficient in some invariant), without the dense basis."""
        mons = self.space(orbs)
        if not mons:
            return mons, (np.zeros(0, bool) if mask else np.zeros((0, 0)))
        col = {m: k for k, m in enumerate(mons)}
        img, ent = {}, []
        for a in range(len(self.simple)):
            for m, k in col.items():
                for y, v in self.raise_(a, m).items():
                    ent.append((img.setdefault((a, y), len(img)), k, v))
        if exact:
            return mons, _null_exact(ent, len(img), len(mons))
        # connected blocks (monomials linked by a common image), each solved alone: kernel of M = kernel of M^T M
        par = list(range(len(mons)))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        first, by_row = {}, defaultdict(list)
        for r, k, v in ent:
            by_row[r].append((k, v))
            if r in first:
                par[find(k)] = find(first[r])
            else:
                first[r] = k
        blocks = defaultdict(list)
        for k in range(len(mons)):
            blocks[find(k)].append(k)
        rows_of = defaultdict(list)
        for lst in by_row.values():
            rows_of[find(lst[0][0])].append(lst)
        out, inside = [], np.zeros(len(mons), bool)
        for root, cols in blocks.items():
            assert len(cols) <= BIG, f"a block of {len(cols)} weight-zero monomials is above the limit {BIG}: not decided"
            pos = {k: i for i, k in enumerate(cols)}
            gram = np.zeros((len(cols), len(cols)))
            for lst in rows_of.get(root, []):
                ii = [pos[k] for k, _ in lst]
                vv = np.array([v for _, v in lst])
                gram[np.ix_(ii, ii)] += np.outer(vv, vv)
            w, u = np.linalg.eigh(gram)
            top = max(float(w[-1]), 1.0)
            zero = w < TOL * top
            if zero.any() and not zero.all():
                assert w[zero].max() < 1e-11 * top, "no clean gap in the eigenvalues"
                self.stats["smallest kept eigenvalue x 1e6"] = min(self.stats.get("smallest kept eigenvalue x 1e6", 10**9), int(w[~zero].min() * 1e6))
            if zero.any():
                inside[np.array(cols)[np.abs(u[:, zero]).max(1) > TOL]] = True
            if not mask:
                for vec in u[:, zero].T:
                    full = np.zeros(len(mons))
                    full[cols] = vec
                    out.append(full)
            self.stats["largest connected block"] = max(self.stats["largest connected block"], len(cols))
        if mask:
            return mons, inside
        return mons, np.array(out).reshape(len(out), len(mons))

    def support(self, orbs):
        key = tuple(sorted(orbs))
        if key not in self.cache:
            mons, inside = self.invariants(key, mask=True) if len(key) else ([], np.zeros(0, bool))
            self.cache[key] = frozenset(m for k, m in enumerate(mons) if inside[k])
            self.stats["blocks"] += 1
            self.stats["largest block"] = max(self.stats["largest block"], len(mons))
        return self.cache[key]

    def inside(self, idx):
        """True if the monomial lies in an invariant of the group; None if a state belongs to a multiplet with a repeated weight that
        is charged under this group (not decided). States in orbits of one state (singlets) are left out."""
        if self.bad.intersection(int(i) for i in idx):
            return None
        idx = [int(i) for i in idx if len(self.members[self.orb[i]]) > 1]
        if not idx:
            return True
        if self.lam[idx].sum(0).any():
            return False
        return tuple(sorted(idx)) in self.support([self.orb[i] for i in idx])


def _null_exact(ent, nrow, ncol):
    """Null space over the rationals by fraction-free elimination; rows = basis vectors."""
    m = [[Fraction(0)] * ncol for _ in range(max(nrow, 1))]
    for r, k, v in ent:
        assert abs(v - round(v)) < 1e-12, "exact mode needs integer entries"
        m[r][k] += int(round(v))
    piv, r = [], 0
    for cidx in range(ncol):
        p = next((i for i in range(r, len(m)) if m[i][cidx]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        x = m[r][cidx]
        m[r] = [v / x for v in m[r]]
        for i in range(len(m)):
            if i != r and m[i][cidx]:
                f = m[i][cidx]
                m[i] = [a - f * b for a, b in zip(m[i], m[r], strict=True)]
        piv.append(cidx)
        r += 1
        if r == len(m):
            break
    free = [k for k in range(ncol) if k not in piv]
    out = []
    for f in free:
        v = [Fraction(0)] * ncol
        v[f] = Fraction(1)
        for i, p in enumerate(piv):
            v[p] = -m[i][f]
        out.append(v)
    return out
