# ruff: noqa: E501
"""Discrete symmetries that protect the proton in the three-family models of the A2^3 class (a2cubed-proton).

Needs a2cubed_check_{left,engine,models}.py (branch local-a2cubed-check) and a2cubed_rank_fields.py (local-a2cubed-rank).
Label of a field: Cartan charges without colour and weak part, sectors (6, 3), 6 r_B and P_R, modulo the picture changes.
G0 = labels without hypercharge = Z^r x finite. A set S of vevs leaves Hom(G0 / <S>, U(1)); W may be charged.
An operator is forbidden if some character chi kept by S has chi(operator) != chi(W): this holds at every order and also for
operators made by exchange of heavy fields. "Allowed" is only a necessary condition.
Run: python FILE DEFINITIONS.json CHECK.jsonl OUT.jsonl ROWS(comma list, "factor" or "larger") [PRIMES, e.g. 2,3]
"""

import itertools
import json
import sys
import time
from collections import Counter
from math import gcd
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import numpy as np
from scipy.optimize import linprog

UR = rf.UR
ONE, Q, U, D, L, E, HU = (0,) * 4, (0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6), (0, 0, 1, 3)
FAM = {Q, U, D, L, E}
OPS = ("udd", "QLd", "LLe", "LHu", "QQQL", "uude")


def bar(t):
    return (t[1], t[0], t[2], -t[3])


# ------------------------------------------------------------------ hidden irreps that are not minuscule
def irrep(self, lab, plain=rf.Factor.irrep):
    """Same as Factor.irrep, but any highest weight whose fundamentals are minuscule: the part of the product of
    fundamentals generated from the highest vector."""
    if self.rank == 1 or sum(lab) <= 1:
        return plain(self, lab)
    if lab not in self.memo:
        reps = [plain(self, tuple(int(i == j) for j in range(self.rank))) for i, m in enumerate(lab) for _ in range(m)]
        e = [np.zeros((1, 1)) for _ in range(self.rank)]
        for _, x in reps:
            n = len(x[0])
            e = [np.kron(a, np.eye(n)) + np.kron(np.eye(len(a)), b) for a, b in zip(e, x, strict=True)]
        vec, wts = [np.eye(len(e[0]))[0]], [(lab, (0,) * self.rank)]
        for v, (x, k) in zip(vec, wts, strict=False):  # both lists grow
            for i in range(self.rank):
                y = e[i].T @ v
                for z in vec:
                    y = y - z * (z @ y)
                if np.linalg.norm(y) > 1e-9:
                    vec.append(y / np.linalg.norm(y))
                    wts.append((tuple(int(a - b) for a, b in zip(x, self.cart[i], strict=True)),
                                tuple(a + (i == j) for j, a in enumerate(k))))
        b = np.array(vec)
        self.memo[lab] = wts, [b @ m @ b.T for m in e]
    return self.memo[lab]


rf.Factor.irrep = irrep


# ------------------------------------------------------------------ integers
def echelon(rows):
    """Row basis (list of int lists, pivots increasing) of the lattice spanned by integer rows."""
    rows, out, n = [list(map(int, r)) for r in rows if any(r)], [], len(rows[0])
    for c in range(n):
        while True:
            nz = [r for r in rows if r[c]]
            if len(nz) <= 1:
                break
            p = min(nz, key=lambda r: abs(r[c]))
            for r in nz:
                if r is not p:
                    k = r[c] // p[c]
                    for j in range(c, n):
                        r[j] -= k * p[j]
            rows = [r for r in rows if any(r)]
        if nz:
            p = nz[0]
            rows = [r for r in rows if r is not p]
            for o in out:
                k = o[c] // p[c]
                if k:
                    for j in range(c, n):
                        o[j] -= k * p[j]
            out.append(p)
    return out


def coords(basis, v):
    v, x = list(map(int, v)), []
    for b in basis:
        c = next(j for j, t in enumerate(b) if t)
        k, rem = divmod(v[c], b[c])
        assert not rem, "not in the lattice"
        x.append(k)
        if k:
            v = [a - k * t for a, t in zip(v, b, strict=True)]
    assert not any(v), "not in the lattice"
    return x


def smith(rows, n):
    """(d, V): rowspan(rows) V = span of d_i e_i, V unimodular (n x n)."""
    a = echelon(rows) if rows else []
    v = [[int(i == j) for j in range(n)] for i in range(n)]
    d, k = [], 0

    def col(i, j, t):  # column i -= t column j
        for r in (*a, *v):
            r[i] -= t * r[j]

    while k < len(a):
        i, j = min(((i, j) for i in range(k, len(a)) for j in range(k, n) if a[i][j]), key=lambda t: abs(a[t[0]][t[1]]))
        a[k], a[i] = a[i], a[k]
        for r in (*a, *v):
            r[k], r[j] = r[j], r[k]
        p = a[k][k]
        for i in range(k + 1, len(a)):
            t = a[i][k] // p
            a[i] = [x - t * y for x, y in zip(a[i], a[k], strict=True)]
        for j in range(k + 1, n):
            t = a[k][j] // p
            if t:
                col(j, k, t)
        if any(a[i][k] for i in range(k + 1, len(a))) or any(a[k][k + 1:]):
            continue
        bad = next((i for i in range(k + 1, len(a)) if any(x % p for x in a[i])), None)
        if bad is not None:
            a[k] = [x + y for x, y in zip(a[k], a[bad], strict=True)]
            continue
        d.append(abs(p))
        k += 1
    return d + [0] * (n - len(d)), v


def relations():
    """Label changes that no rule sees: sectors, and one picture change of each root and plane."""
    out = []
    for i, m in ((22, 6), (23, 3)):
        r = [0] * 33
        r[i] = m
        out.append(r)
    for i in range(3):
        for x in rf.R3:
            r = [0] * 33
            r[24 + i] = 6
            if i < 2:
                r[27 + 2 * i] = r[28 + 2 * i] = int(x.sum()) * UR // 2
            else:
                r[31:33] = [int(-t) * UR for t in x]
            out.append(r)
    return out


# relation for one picture change: sum r_B = -6 - 6 k and P_R = +root (planes 1, 2) or -root (plane 3), see rule_srp:
# the class of W is r_B = (-6, -6, -6), P_R = 0; a term with k_i changes has label W - 6 k_i e_i +- roots.
def fix_sign(rel):
    for r in rel[2:]:
        r[24:27] = [-t for t in r[24:27]]
    return rel


W = [0] * 24 + [-6] * 3 + [0] * 6


class Group:
    """G0 and the label of every component."""

    def __init__(self, f):
        self.f = f
        self.comp = [(m["id"], h) for m in f.mult for h in range(m["hdim"])]
        self.type = [f.mult[i]["types"][h] for i, h in self.comp]
        lab = [self.vector(f.mult[i]["perp"][h], f.mult[i]) for i, h in self.comp]
        y = [t[3] for t in self.type]
        q0 = lab[next(i for i, t in enumerate(self.type) if t[3] == 1)]
        bare = lambda v, k: [a - k * b for a, b in zip(v, q0, strict=True)]  # noqa: E731
        lab = [bare(v, k) for v, k in zip(lab, y, strict=True)]
        self.eaten = []  # broken vectors with Standard Model charge: they eat a chiral multiplet
        a, b, w = f.sm
        for r in f.roots:
            l1, l2, t = (round(float(2 * f.lat.ip(r, x) / f.lat.ip(x, x))) for x in (a, b, w))
            yy = round(6 * float(f.lat.ip(r / rf.en.U, f.y)))
            if (l1, l2, t, yy) == (0, 0, 0, 0) or min(l1, l2, t) < 0:
                continue
            p6 = 6 * r - 2 * (2 * l1 + l2) * a - 2 * (l1 + 2 * l2) * b - 3 * t * w
            if yy == 0 and not p6.any():
                continue
            ty = (l2, l1, t, -yy) if f.flip else (l1, l2, t, yy)
            self.eaten.append((ty, bare([*p6.tolist(), *[0] * 11], ty[3])))
        rel = fix_sign(relations())
        basis = echelon([*lab, W, *rel, *(v for _, v in self.eaten)])
        n = len(basis)
        d, v = smith([coords(basis, r) for r in rel], n)
        v = np.array(v, dtype=object)
        keep = [i for i, x in enumerate(d) if x != 1]
        keep.sort(key=lambda i: d[i] != 0)
        self.div = [d[i] for i in keep]

        def image(rows):
            x = np.array([coords(basis, r) for r in rows], dtype=object) @ v
            return np.array([[int(r[i]) % d[i] if d[i] else int(r[i]) for i in keep] for r in x], dtype=object)

        self.co, self.w = image(lab), image([W])[0]
        self.eat = image([v for _, v in self.eaten]) if self.eaten else np.zeros((0, len(keep)), object)
        self.eat_type = [t for t, _ in self.eaten]
        self.set = {}
        for i, t in enumerate(self.type):
            self.set.setdefault(t, []).append(i)
        self.s = self.set[ONE]
        self.high = np.array([f.mult[i]["high"][h] for i, h in self.comp])
        self.r = self.div.count(0)
        self.flat_setup()

    @staticmethod
    def vector(p, m):
        return [*map(int, p), *m["g"], *m["rB"], *m["PR"]]

    # -------------------------------------------------------------- D = 0
    def flat_setup(self):
        t = np.array(self.f.t, dtype=float)
        x = np.vstack([self.high[self.s], t]).astype(float).T / rf.en.U
        u, s, _ = np.linalg.svd(x, full_matrices=False)
        k = int((s > 1e-8 * s[0]).sum())
        x = u[:, :k].T @ x
        self.A, self.b, self.mod = x[:, :-1], -x[:, -1], {}
        self.rank = int(np.linalg.matrix_rank(self.A, tol=1e-7))

    def flat(self, on):
        """Largest D-flat subset of the neutral positions `on` that breaks every charge, or None."""
        a, n = self.A[:, on], len(on)
        if n >= self.r and np.linalg.matrix_rank(a, tol=1e-7) == self.r:
            z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, -self.b], b_eq=np.zeros(len(a)),
                        bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
            if z.status == 0:
                p = [i for i, y in zip(on, z.x[:n], strict=True) if y > 1e-6]
                if p and np.linalg.matrix_rank(self.A[:, p], tol=1e-7) == self.r:
                    return p
        return None

    # -------------------------------------------------------------- characters
    def pairs(self):
        done = set()
        for t in self.set:
            if t == ONE or t in done:
                continue
            done |= {t, bar(t)}
            yield (bar(t), t) if t in FAM or (bar(t) not in FAM and t[3] < 0) else (t, bar(t))

    def scan(self, n, parents=None, block=1 << 10, five=False):
        """Yields blocks (int8) of the characters with values in Z_n that let every extra pair but one Higgs pair weigh.
        parents: characters mod n / p to be lifted. Nothing is lost: chi allows a mass only if p chi does."""
        p = next(q for q in (2, 3, 5, 7) if n % q == 0)
        size = [n if d == 0 else gcd(n, d) for d in self.div]
        unit = [n // z for z in size]
        if parents is not None:
            size = [1 if z == 1 else p for z in size]
            unit = [n // p] * len(size)
        total = int(np.prod(size))
        co = np.array([[int(x) % n for x in r] for r in (*self.co, self.w)], np.float32)
        eat = np.array([[int(x) % n for x in r] for r in self.eat], np.float32).reshape(-1, len(self.div))
        prs = [(self.set.get(a, []), self.set.get(b, []), a, b) for a, b in self.pairs()]
        need = self.r
        self.tried = self.massive = 0
        for base in [np.zeros(len(size), int)] if parents is None else parents:
            for lo in range(0, total, block):
                chi = np.array(np.unravel_index(np.arange(lo, min(total, lo + block)), size)).T * unit + base
                for k, d in enumerate(self.div):  # a root of chi need not exist on the finite part
                    if d:
                        chi = chi[chi[:, k] * d % n == 0]
                self.tried += len(chi)
                x = np.rint(chi.astype(np.float32) @ co.T).astype(np.int32) % n
                w = x[:, -1]
                i = np.flatnonzero((x[:, self.s] == 0).sum(1) >= need)
                chi, x, w = chi[i], x[i], w[i]
                ex = np.rint(chi.astype(np.float32) @ eat.T).astype(np.int32) % n
                keep = {}
                for ia, ib, ta, tb in prs:
                    if not len(chi):
                        break
                    ca, cb = self.count(x, ia, ex, ta, n), self.count(x, ib, ex, tb, n)
                    j = (w[:, None] - np.arange(n)) % n
                    if ta == tb:
                        dif = np.abs(ca - np.take_along_axis(ca, j, 1))
                        ok = dif.sum(1) == 0
                    else:
                        net = ca.sum(1) - cb.sum(1)
                        m = np.minimum(ca, np.take_along_axis(cb, j, 1)).sum(1)
                        lack = np.minimum(ca.sum(1), cb.sum(1)) - m
                        ok = (lack <= (HU in (ta, tb))) & (ca.min(1) >= 0) & (cb.min(1) >= 0)
                        assert (np.abs(net) == (3 if ta in FAM or tb in FAM else 0)).all()
                    chi, x, w, ex = chi[ok], x[ok], w[ok], ex[ok]
                    keep = {t: c[ok] for t, c in keep.items()}
                    if five and ta != tb and tb in FAM:
                        ca, cb = ca[ok], cb[ok]
                        j = (w[:, None] - np.arange(n)) % n
                        keep[tb] = cb - np.minimum(cb, np.take_along_axis(ca, j, 1))
                        if tb == L:
                            keep["Hu"], keep["Hu all"] = ca - np.minimum(ca, np.take_along_axis(cb, j, 1)), ca
                            keep["L all"] = cb
                self.massive += len(chi)
                if five and len(chi):
                    ok = five_filter(w, n, *(keep[t] for t in (Q, U, D, E, "Hu", L, "Hu all", "L all")))
                    chi = chi[ok]
                if len(chi):
                    yield (chi % n).astype(np.int8)

    def even(self, gens):
        """Positions of the neutral fields that every character of gens leaves invariant."""
        ok = np.ones(len(self.s), bool)
        for chi, n in gens:
            m = self.mod.setdefault(n, np.array([[int(x) % n for x in self.co[i]] for i in self.s], np.int64))
            ok &= m @ np.asarray(chi, np.int64) % n == 0
        return np.flatnonzero(ok).tolist()

    def count(self, x, ids, ex, t, n):
        c = np.stack([(x[:, ids] == q).sum(1) for q in range(n)], 1)
        for k, s in enumerate(self.eat_type):
            if s == t:
                c[np.arange(len(x)), ex[:, k]] -= 1
        return c

    # -------------------------------------------------------------- what a symmetry allows
    def phases(self, gens):
        """Joint phases of all components, of W and of the eaten multiplets: tuples."""
        def ev(rows):
            return list(zip(*[[int(sum(int(a) * int(b) for a, b in zip(r, chi, strict=True))) % n for r in rows]
                              for chi, n in gens], strict=True))
        return ev(self.co), ev([self.w])[0], ev(self.eat) if len(self.eat) else [], [n for _, n in gens]

    def light(self, gens):
        """{type: Counter of phases of the fields that stay massless}, W; None if an extra pair has no mass."""
        x, w, ex, mod = self.phases(gens)
        op = lambda a: tuple((q - b) % n for q, b, n in zip(w, a, mod, strict=True))  # noqa: E731
        out = {}
        for a, b in self.pairs():
            ca, cb = Counter(x[i] for i in self.set.get(a, [])), Counter(x[i] for i in self.set.get(b, []))
            for t, e in zip(self.eat_type, ex, strict=True):
                if t == a:
                    ca[e] -= 1
                elif t == b:
                    cb[e] -= 1
            if min((*ca.values(), *cb.values(), 0)) < 0:
                return None
            if a == b:
                if any(ca[q] != ca[op(q)] for q in ca):
                    return None
                continue
            left, right = Counter(), Counter(cb)
            for q, n in ca.items():
                k = min(n, cb[op(q)])
                left[q] = n - k
                right[op(q)] -= k
            out[a], out[b] = +left, +right
            lack = min(sum(out[a].values()), sum(out[b].values()))
            if lack > (HU in (a, b)):
                return None
        return out, x, w, mod

    def test(self, gens):
        """List of options (one for each phase of the light Higgs pair) or None."""
        z = self.light(gens)
        if z is None:
            return None
        lt, x, w, mod = z
        add = lambda *v: tuple(sum(c) % n for c, n in zip(zip(*v, strict=True), mod, strict=True))  # noqa: E731
        q, u, d, e, rest = (sorted(lt[t].elements()) for t in (Q, U, D, E, L))
        hu = sorted(lt[HU].elements())
        out = []
        for h in hu or sorted({x[i] for i in self.set[HU]}):
            if hu:
                downs = sorted(set(rest))
            else:
                k = tuple((a - b) % n for a, b, n in zip(w, h, mod, strict=True))
                downs = [k] if any(x[i] == k for i in self.set[L]) else []
            for hd in downs:
                lep = list(rest)
                if hu:
                    lep.remove(hd)
                rk = lambda a, b, s: rank(a, b, lambda y, z: add(y, z, s) == w)  # noqa: E731
                o = {"mu": add(h, hd) == w, "ranks": (rk(q, u, h), rk(q, d, hd), rk(lep, e, hd))}
                c2 = list(itertools.combinations(range(3), 2))
                o["udd"] = any(add(a, d[i], d[j]) == w for a in u for i, j in c2)
                o["QLd"] = any(add(a, b, c) == w for a in q for b in lep for c in d)
                o["LLe"] = any(add(lep[i], lep[j], c) == w for c in e for i, j in c2)
                o["LHu"] = any(add(a, h) == w for a in lep)
                # three equal Q of the same family give zero by colour and weak antisymmetry
                o["QQQL"] = any(add(q[i], q[j], q[k], b) == w for i, j, k in
                                itertools.combinations_with_replacement(range(3), 3) if not i == j == k for b in lep)
                # u u of the same family vanish too
                o["uude"] = any(add(u[i], u[j], c, s) == w for i, j in c2 for c in d for s in e)
                o["phases"] = {"Hu": h, "Hd": hd, "Q": q, "u": u, "d": d, "L": lep, "e": e, "W": w}
                o["grade"] = grade(o)
                out.append(o)
        return out


def rank(a, b, ok):
    """Largest matching (generic rank) between the lists a and b."""
    at = [-1] * len(b)

    def go(i, seen):
        for j in range(len(b)):
            if j not in seen and ok(a[i], b[j]):
                seen.add(j)
                if at[j] < 0 or go(at[j], seen):
                    at[j] = i
                    return True
        return False

    return sum(go(i, set()) for i in range(len(a)))


def five_filter(w, n, cq, cu, cd, ce, chu, cl, hu_any, l_any):
    """Mask of the rows for which some phase of the light Higgs pair forbids udd, QQQL and uude on the light fields and
    leaves the three Yukawa matrices with rank >= 1. Arguments: counts by phase (rows x n) of the unpaired fields, and the
    counts of all H_u and all L (needed when every doublet pair has an allowed mass)."""
    m, r = len(w), np.arange(len(w))

    def add(a, b):
        out = np.zeros((m, n), bool)
        for i in range(n):
            for j in range(n):
                out[:, (i + j) % n] |= a[:, i] & b[:, j]
        return out

    def two(c):  # sums of two different families
        out = np.zeros((m, n), bool)
        for i in range(n):
            out[:, 2 * i % n] |= c[:, i] >= 2
            for j in range(i):
                out[:, (i + j) % n] |= (c[:, i] > 0) & (c[:, j] > 0)
        return out

    q, u, d, e = (c > 0 for c in (cq, cu, cd, ce))
    good = ~add(two(cd), u)[r, w] & ~add(add(two(cu), d), e)[r, w]
    if not good.any():
        return good
    t = np.zeros((m, n), bool)  # sums of three Q, not three times the same family
    for i in range(n):
        t[:, 3 * i % n] |= cq[:, i] >= 2
        for j in range(n):
            if i != j:
                t[:, (2 * i + j) % n] |= q[:, i] & q[:, j]
                for k in range(j):
                    if k != i:
                        t[:, (i + j + k) % n] |= q[:, i] & q[:, j] & q[:, k]
    qu, qd = add(q, u), add(q, d)
    some, open_ = np.zeros(m, bool), chu.sum(1) == 0
    for hd in range(n):
        lep = cl.copy()
        lep[:, hd] -= ~open_
        ok = good & (lep.min(1) >= 0)
        if not ok.any():
            continue
        lep = lep > 0
        ok &= ~add(t, lep)[r, w] & qd[r, (w - hd) % n] & add(lep, e)[r, (w - hd) % n]
        for h in range(n):
            here = np.where(open_, (hu_any[:, h] > 0) & (l_any[:, hd] > 0) & ((h + hd - w) % n == 0), chu[:, h] > 0)
            some |= ok & here & qu[r, (w - h) % n]
    return some


def grade(o):
    five = not (o["udd"] or o["QQQL"] or o["uude"])
    full = five and not (o["QLd"] or o["LLe"] or o["LHu"])
    if min(o["ranks"]) == 3 and five:
        return "A" if full else "B"
    if min(o["ranks"]) >= 1 and five:
        return "C6" if full else "C3"
    if min(o["ranks"]) >= 1 and not (o["udd"] or o["QLd"] or o["LLe"] or o["LHu"]):
        return "parity3" if min(o["ranks"]) == 3 else "parity"
    return "-"


ORDER = ["A", "B", "C6", "C3", "parity3", "parity", "-"]


def best(opts):
    return min((o["grade"] for o in opts), key=ORDER.index, default="-")


def rows(path):
    """{row: (order, torsion, factor)} of the models with difference 0."""
    out = {}
    for line in open(path, encoding="utf8"):
        r = json.loads(line)
        for m in r["models"]:
            if m["difference with the author's index, all charges"] == 0 and r["row"] not in out:
                out[r["row"]] = m["order"], m["torsion"], m["Standard Model a factor of the group"]
    return out


def canonical(chi, n):
    """True for one generator of each cyclic group of exact order n."""
    c = [int(x) for x in chi]
    return gcd(n, *c) == 1 and all(c <= [x * u % n for x in c] for u in range(2, n) if gcd(u, n) == 1)


def study(g, orders=(2, 3, 4, 9, 8), log=print, budget=1.5e8, every=False):
    """Order 2, or `every`: all characters with masses are looked at one by one (statistics, parities, ranks 3). Other
    orders: only those that pass five_filter, that is every character of grade A, B or C. D-flatness last."""
    res, surv = {}, {}
    for n in orders:
        p = 2 if n % 2 == 0 else 3 if n % 3 == 0 else n
        t0, par, one = time.time(), None, n == 2 or every
        size = float(np.prod([float(n if d == 0 else gcd(n, d)) for d in g.div]))
        if n != p:
            par = parents(g, n // p, p) if n // p == p else None
            size = len(par) * float(p) ** sum(d == 0 or d % n == 0 for d in g.div) if par is not None else 1e99
        if size > budget:
            res[n] = {"skipped": size}
            log("  order", n, "skipped", f"{size:.1e}", flush=True)
            continue
        c, surv[n], tab = Counter(), [], Counter()
        for blk in g.scan(n, None if par is None else [np.array(x) for x in par], five=not one):
            for chi in blk:
                if not canonical(chi, n):
                    continue
                c["cyclic groups looked at"] += 1
                opts = g.test([(chi, n)])
                b, r = best(opts), max((min(o["ranks"]) for o in opts), default=0)
                assert one or ORDER.index(b) < 4, "five_filter"
                if one:
                    c[f"least rank {r}"] += 1
                if every and g.flat(g.even([(chi, n)])):
                    c["D-flat"] += 1
                if b != "-" or (one and r == 3):
                    fl = g.flat(g.even([(chi, n)]))
                    c[f"grade {b}, {'D-flat' if fl else 'not D-flat'}"] += 1
                    if fl:
                        tab[b] += 1
                        surv[n].append((chi, n))
        res[n] = {"characters": g.tried, "masses allowed": g.massive, **c, "D-flat": dict(tab)}
        log("  order", n, res[n], f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
    return res, surv


def parents(g, n, p):
    """Characters of prime order p whose p-th roots can have a grade: masses, Yukawas of rank >= 1, D-flat; and the
    trivial one (roots of the trivial character have order p and are skipped)."""
    out = []
    for blk in g.scan(n):
        for chi in blk:
            if any(chi) and any(min(o["ranks"]) >= 1 for o in g.test([(chi, n)])) and g.flat(g.even([(chi, n)])):
                out.append(chi)
    return out


def main(defs, check, out, which, orders="2,3,4,9,8"):
    known = rows(check)
    if which in ("factor", "larger"):
        done = {json.loads(x)["row"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
        ids = [r for r, v in known.items() if v[2] == (which == "factor") and r != 28 and r not in done]
    else:
        ids = [int(x) for x in which.split(",")]
    for r in ids:
        o, t, fac = known[r]
        t0 = time.time()
        f = rf.load(defs, r, o, t)
        for m in f.mult:
            del m["odd"]
        g = Group(f)
        print(f"content {r} torsion {t} order {o} factor {fac}: G0 divisors {g.div} W {[int(x) for x in g.w]} neutral",
              len(g.s), "eaten", len(g.eaten), "all on flat", bool(g.flat(range(len(g.s)))),
              f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        res, surv = study(g, tuple(map(int, orders.split(","))), every=r == 28)
        good = []
        for n in surv:
            for chi, _ in surv[n]:
                opts = g.test([(chi, n)])
                good.append({"n": n, "chi": [int(c) for c in chi], "grade": best(opts), "even": len(g.even([(chi, n)])),
                             "options": opts})
        good.sort(key=lambda x: ORDER.index(x["grade"]))
        for x in good[:2]:
            print("   ", x["grade"], x["n"], x["even"], min(x["options"], key=lambda o: ORDER.index(o["grade"])), flush=True)
        with open(out, "a", encoding="utf8") as h:
            h.write(json.dumps({"row": r, "torsion": t, "order": o, "factor": fac, "divisors": g.div,
                                "W": [int(x) for x in g.w], "neutral": len(g.s), "orders": res,
                                "kept": [[x["n"], x["chi"], x["grade"]] for x in good]}, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
