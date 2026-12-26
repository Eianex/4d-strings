# ruff: noqa: E501
"""Allowed monomials -> gauge invariants of the whole hidden group, one unknown per independent invariant (task sym-coefficients).

The tables of terms (W, masses, Yukawas, proton couplings) list component monomials. Until now each one got its own random coefficient. Here:
1. every monomial is put in its family: the product of the full hidden multiplets of its fields (even, odd and charged under the Standard Model alike);
2. the invariants of the family are the kernel of the simple raising operators on its weight-zero monomials (hidden_exact.Group), with the entries of the stored
   generators, that is, in the frame of the exact couplings; null vectors are refined to 113 bits;
3. the coefficients of the table are the restriction of ONE vector sum_a z_a I_a to the monomials of the table. So one unknown z_a fixes at the same time terms of W, of
   N N, of H L, of L H_u N, of Q u H and Q d L when a hidden root links them;
4. monomials of the family that some tensor could hold, within its degree, and that are not in the table (zeros of the string rules) must have coefficient zero.
Two weak doublets a, b without colour enter as a^+ b^- - a^- b^+: the pair is written in one order, with the sign.

table_monos(d, c, legs, gens)   the monomials of a table with their signs, and the test "some tensor of the table could hold this monomial"
Sym(c, gens, monos, slots)      gens: the stored generators (root, [[j, i, re, im]]) or None (positive entries of hidden_exact)
Sym.families(k)          the families of total degree <= k: [Family]
Family.fit(known, draw)  z with the known coefficients exact (least squares, residual reported) and the least distance to the draw
"""

import json
from collections import defaultdict

import a2cubed_51_check_rules as ru
import goldstone as gs
import hidden_exact as hx
import numpy as np

L, C = np.longdouble, np.clongdouble
TOL = 1e-9


def stored_generators(key):
    return json.loads((ru.DATA / gs.QUARTIC[key]).read_text())["generators"]


def frame(group, gens):
    """The entries of the raising operators replaced by those of the stored generators (signs of the vertex operators); the moduli must be proportional in every simple factor."""
    by = {tuple(r): m for r, m in gens}
    for a, r in enumerate(group.simple):
        m = {int(i): (int(j), x) for j, i, x, y in by[tuple(int(z) for z in r)] if abs(y) < 1e-9}
        ratio = set()
        for i, j in group.up[a].items():
            jj, x = m[i]
            assert jj == j
            ratio.add(round(abs(x) / np.sqrt(group.sq[a][i]), 6))
            group.coef[a][i] = float(np.sign(x) * np.sqrt(group.sq[a][i]))
        assert len(ratio) <= 1, ratio
    return group


def weak_signs(c, gens):
    """{state: sign} so that sum over the doublet of a^+ b^- comes with s_a s_b (-1) a^- b^+, from the stored generator of the weak root."""
    out = dict.fromkeys(range(len(c.q)), 1)
    for r, m in gens or ():
        if tuple(r) in (tuple(int(z) for z in c.wk), tuple(int(-z) for z in c.wk)):
            for j, i, x, _ in m:
                if abs(c.sm[int(i), 2]) == 1:
                    out[int(i)] = out[int(j)] = int(np.sign(x))
            return out
    assert gens is None, "no weak generator"
    return out


class Family:
    """One product of multiplets (nontrivial part `orbs`, spectators `rest`): monomials of the table in it, basis of the allowed coefficients."""

    def __init__(self, rows, sign, basis, zero, dim, degree, size):
        self.rows, self.sign, self.zero, self.dim, self.degree, self.size = rows, sign, zero, dim, degree, size
        self.b = basis                                                  # (rows, unknowns), 113 bits: coefficient[row] = sign * b z

    def fit(self, hard, soft, draw):
        """hard, soft: {row: value}; draw: values for all rows. (coefficients, misfit of hard, of soft)."""
        b, n = self.b * self.sign[:, None], self.b.shape[1]
        z = np.zeros(n, C)
        miss = []
        free = np.eye(n)
        at = {int(r): i for i, r in enumerate(self.rows)}
        for known in (hard, soft):
            ix = [at[r] for r in at if r in known]
            if not ix:
                miss.append(0.0)
                continue
            v = np.array([known[int(self.rows[i])] for i in ix], C)
            a = b[ix]
            m = a.astype(float) @ free
            u, s, w = np.linalg.svd(m, full_matrices=True)
            r = int((s > TOL).sum())
            pin = (w[:r].T / s[:r]) @ u[:, :r].T if r else np.zeros((free.shape[1], len(ix)))
            for _ in range(4):
                e = v - a @ z
                top = np.abs(e).max()
                if top < 1e-31:
                    break
                g = (e / top).astype(complex)
                z = z + top * (free @ (pin @ g)).astype(C)
            miss.append(float(np.abs(v - a @ z).max()))
            free = free @ w[r:].T
        if free.shape[1]:
            m = b.astype(float) @ free
            e = (np.asarray(draw, C) - b @ z).astype(complex)
            z = z + (free @ (np.linalg.pinv(m, rcond=1e-9) @ e)).astype(C)
            # the hard and soft equations once more (free is only known in double precision)
            for known in (hard, soft):
                ix = [at[r] for r in at if r in known]
                if ix and miss[0] < 1e-12:
                    a, v = b[ix], np.array([known[int(self.rows[i])] for i in ix], C)
                    p = np.linalg.pinv(a.astype(float), rcond=1e-9)
                    for _ in range(3):
                        e = v - a @ z
                        top = np.abs(e).max()
                        if top < 1e-31 or known is soft:
                            break
                        z = z + top * (p @ (e / top).astype(complex)).astype(C)
        return b @ z, miss[0], miss[1], free.shape[1]


class Sym:
    def __init__(self, c, gens, monos, slots):
        """monos: [(tuple of states, sign)] of the table rows (None: skipped); slots(legs, k) -> True if a tensor of the table could hold this monomial."""
        self.c, self.g = c, hx.Group(c, "hidden")
        if gens is not None:
            frame(self.g, gens)
        self.slots, self.ws = slots, weak_signs(c, gens)
        self.where = {}
        self.sign = {}
        for r, z in enumerate(monos):
            if z is not None:
                assert z[0] not in self.where, (r, z)
                self.where[z[0]], self.sign[r] = r, z[1]
        by = defaultdict(lambda: defaultdict(list))
        big = self.big = {i for i in range(len(c.q)) if len(self.g.members[self.g.orb[i]]) > 1}
        for m, r in self.where.items():
            orbs = tuple(sorted(self.g.orb[i] for i in m if i in big))
            by[orbs][tuple(i for i in m if i not in big)].append(r)
        self.by = by
        self.partner = {}
        for lst in c.mult.values():
            for i in lst:
                j = [q for q in lst if tuple(c.sm[q]) == (c.sm[i, 0], c.sm[i, 1], -c.sm[i, 2], c.sm[i, 3])]
                self.partner[i] = j[0] if j else None

    def basis(self, orbs):
        """(monomials, columns of invariants in 113 bits)."""
        mons, inv = self.g.invariants(orbs) if orbs else ([()], np.ones((1, 1)))
        if not len(inv):
            return mons, np.zeros((len(mons), 0), L)
        x = inv.T.astype(L)
        row, col, val, img = [], [], [], {}
        at = {m: k for k, m in enumerate(mons)}
        for a in range(len(self.g.simple)):
            for m, k in at.items():
                for i in set(m):
                    j = self.g.up[a].get(i)
                    if j is not None:
                        y = list(m)
                        y.remove(i)
                        row.append(img.setdefault((a, tuple(sorted([*y, j]))), len(img)))
                        col.append(k)
                        val.append(m.count(i) * np.sign(self.g.coef[a][i]) * np.sqrt(L(self.g.sq[a][i])))
        if not row:
            return mons, x
        row, col, val = np.array(row), np.array(col), np.array(val, L)
        # x <- x - A^+ (A x); A^+ by blocks would be faster, the gram matrix is solved once with the invariants shifted
        n = len(mons)
        gram = np.zeros((n, n))
        order = np.argsort(row, kind="stable")
        cut = np.flatnonzero(np.diff(row[order])) + 1
        for q in np.split(order, cut):
            gram[np.ix_(col[q], col[q])] += np.outer(val[q], val[q]).astype(float)
        gram += inv.T @ inv
        inverse = np.linalg.inv(gram)
        for _ in range(3):
            e = np.zeros((len(img), x.shape[1]), L)
            np.add.at(e, row, val[:, None] * x[col])
            top = np.abs(e).max()
            if top < 1e-32:
                break
            f = np.zeros((n, x.shape[1]), L)
            np.add.at(f, col, val[:, None] * (e / top)[row])
            x = x - top * (inverse @ f.astype(float)).astype(L)
        return mons, x

    def families(self, k=99, only=None):
        """Every family of total degree <= k that holds a monomial of the table (only: a set of rows; families without them are skipped)."""
        for orbs in sorted(self.by, key=lambda o: (len(o), o)):
            todo = {r: q for r, q in self.by[orbs].items() if len(orbs) + len(r) <= k and (only is None or any(t in only for t in q))}
            if not todo:
                continue
            mons, x = self.basis(orbs)
            for rest, _ in todo.items():
                rows, sg, take, zero = [], [], [], []
                same = []
                for a, m in enumerate(mons):
                    z = tuple(sorted((*m, *rest)))
                    r = self.where.get(z)
                    if r is not None:
                        rows.append(r)
                        sg.append(self.sign[r])
                        take.append(a)
                    elif self.slots(z):
                        zero.append(a)
                    # two doublets of one gauge multiplet: odd under the exchange of the weak components
                    w = [i for i in z if self.c.sm[i, 0] == 0 and self.c.sm[i, 1] == 0 and abs(self.c.sm[i, 2]) == 1]
                    if len(w) == 2 and self.c.id[w[0]][0] == self.c.id[w[1]][0]:
                        q = list(z)
                        for i in w:
                            q.remove(i)
                        same.append((a, tuple(sorted((*q, *(self.partner[i] for i in w)))), self.ws[w[0]] * self.ws[w[1]]))
                b = x
                eq = [b[zero]] if zero else []
                if same:
                    pos = {tuple(sorted((*m, *rest))): a for a, m in enumerate(mons)}
                    eq.append(np.array([b[a] + g * b[pos[q]] for a, q, g in same]))
                dim = b.shape[1]
                if eq and b.shape[1]:
                    b = b @ kernel(np.vstack(eq))
                yield Family(np.array(rows), np.array(sg, L), reduce(b[take]), [tuple(sorted((*mons[a], *rest))) for a in zero], dim, len(orbs) + len(rest), len(mons))


def kernel(e):
    """Columns of the kernel of a real matrix, refined to 113 bits."""
    u, s, w = np.linalg.svd(e.astype(float), full_matrices=True)
    r = int((s > TOL).sum())
    if r:
        assert s[r - 1] > 1e-7, ("no clean gap", s)
    x = w[r:].T.astype(L)
    if r and x.shape[1]:
        pin = (w[:r].T / s[:r]) @ u[:, :r].T
        for _ in range(3):
            f = e @ x
            top = np.abs(f).max()
            if top < 1e-32:
                break
            x = x - top * (pin @ (f / top).astype(float)).astype(L)
    return x


def reduce(b):
    """Independent columns of the restriction to the table (unknowns that no term of the table sees are dropped)."""
    if not b.size:
        return np.zeros((len(b), 0), L)
    _, s, w = np.linalg.svd(b.astype(float), full_matrices=False)
    r = int((s > TOL).sum())
    return b @ w[:r].T.astype(L)


def table_monos(d, c, legs, gens, k=99):
    """[(states, sign) or None] for the rows of a table d of b565_walk / a2cubed_alist_walk. legs(name) -> lists of states."""
    n, ids = d["n"], [int(i) for i in d["ids"]]
    lg = {t: legs(t) for t in d["names"]}
    for t in d["names"]:
        assert t == "W" or tuple(len(z) for z in lg[t]) == tuple(d["shape"][t]), t
    par, ws = {}, weak_signs(c, gens)
    for lst in c.mult.values():
        for i in lst:
            par[i] = next((q for q in lst if tuple(c.sm[q]) == (c.sm[i, 0], c.sm[i, 1], -c.sm[i, 2], c.sm[i, 3])), None)

    def canon(st):
        """Doublet pairs without colour: the multiplet with the smaller number has the upper weak component."""
        w = [i for i in st if c.sm[i, 0] == 0 and c.sm[i, 1] == 0 and abs(c.sm[i, 2]) == 1]
        if len(w) != 2:
            return tuple(st), 1
        up, lo = (w[0], w[1]) if c.sm[w[0], 2] == 1 else (w[1], w[0])
        assert c.sm[up, 2] == 1 and c.sm[lo, 2] == -1
        if c.id[up][0] <= c.id[lo][0]:
            return tuple(st), 1
        q = list(st)
        q.remove(up)
        q.remove(lo)
        return (*q, par[up], par[lo]), -ws[up] * ws[lo]

    head = {}
    for t in d["names"]:
        for e in range(int(np.prod(d["shape"][t]))):
            head[t, e] = canon([lg[t][a][i] for a, i in enumerate(np.unravel_index(e, d["shape"][t]))]) if t != "W" else ((), 1)
    dg = (d["pos"] < n).sum(1)
    out = []
    for t, e, p, g in zip(d["ten"], d["ent"], d["pos"], dg, strict=True):
        s, z = head[d["names"][t], int(e)]
        out.append((tuple(sorted((*s, *(ids[a] for a in p[:g])))), z) if len(s) + g <= k else None)
    top = {t: int(dg[d["ten"] == a].max(initial=-1)) for a, t in enumerate(d["names"])}
    slot = {}
    for (t, _), (s, _) in head.items():
        slot[tuple(sorted(s))] = max(slot.get(tuple(sorted(s)), -1), top[t])
    even = set(ids)

    def slots(z):
        s = tuple(i for i in z if i not in even)
        return s in slot and len(z) - len(s) <= slot[s]

    return out, slots
