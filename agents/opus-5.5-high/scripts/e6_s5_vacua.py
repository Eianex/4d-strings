"""Vacua of S5, S5b, S5c with the discrete symmetry chosen first.

`Classes`    the group G = (lattice of all field vectors) / (relations of the rules, roots of colour
             and weak and, optionally, of the hidden group, first Q). A character of G is a symmetry
             of the rules, up to a hypercharge rotation; vevs keep it iff they are in its kernel.
`characters` all the characters of order n under which W is invariant, and the first test they fail:
             masses for all the extra pairs, one Higgs pair, three Yukawa matrices of rank 3, no
             u d d together with Q L d, L L e, L H_u. Then D-flatness with only hypercharge left.
`Oracle`     lowest-order monomial of vevs that completes a product of fields.
`breaking`   lowest order at which the W monomials of the vevs admit no accidental U(1)_R.
`flat_set`   integer program: vevs, D-flat, without W monomials up to order kw, with F-terms that
             have a generic solution up to order ``flat``, every extra pair heavy through explicit
             monomials of order <= 6, one light Higgs pair and an up matrix of the rank asked.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE \\
     ORB5.pkl FIELDS.pkl LOCUS.pkl symmetry|table|flat [CASE]
ORB5, FIELDS: see e6_model_s5.py. LOCUS: {(case, ...): (Weyl, spectrum_at(..., [higgs(point)]))},
written if it does not exist.
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import e6_model_s5 as s5
import e6_susy_shifts as ss
import numpy as np
import scipy.sparse as ssp
import sympy as sp
from e6_model_s import ranks
from e6_model_s5_search import rank
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from sympy.matrices.normalforms import smith_normal_decomp

PAIRS = (("D", "d"), ("H", "L"), ("Qb", "Q"), ("ub", "u"), ("eb", "e"), ("X", "Xb"), ("O", "O"),
         ("T", "T"))


def point(orb, fld, locus, case):
    """The case at a generic point where the special Higgs pair is massless."""
    st, data = ss.Start(orb), pickle.loads(Path(fld).read_bytes())
    if not Path(locus).exists():
        out = {}
        for name in s5.CASES:
            p = s5.Point(st, name, data[name])
            out[(name,)] = 0, s5.spectrum_at(orb, p, name, [s5.higgs(p)])
        Path(locus).write_bytes(pickle.dumps(out))
    ham = next(v[1] for k, v in pickle.loads(Path(locus).read_bytes()).items() if k[0] == case)
    return s5.Point(st, case, data[case], ham)


def int_vec(x):
    return [int(t) for t in s5.Rules.vector(x)]


class Classes:
    def __init__(self, p, hidden=False):
        """hidden: also divide by the hidden roots (hidden group kept)."""
        self.p = p
        rel = [[6 * (i == j) for i in range(23)] for j in (14, 15)]
        rel += [[m * (i == 16 + j) for i in range(23)] for j, m in enumerate(s5.Rules.MOD)]
        rel += [[3 * (i == 22) for i in range(23)]]
        vis = [np.array(x) for x in p.st.roots[p.rule[1]]] + [p.rule[3], -p.rule[3]]
        hid = s5.hidden_roots(p)
        self.hid = hid
        rel += [[*(int(round(6 * t)) for t in r), *[0] * 9] for r in vis + (hid if hidden else [])]
        fields = list({x.key: x for x in p.fields}.values())
        q1 = next(x for x in fields if x.y == 1 and x.t3 == 1)
        rel.append(int_vec(q1))
        self.w = [0] * 14 + [-6, -6] + [0] * 5 + [1, 4]
        gens = rel + [int_vec(x) for x in fields] + [self.w]
        b = sp.Matrix(s5.fa._int_row_reduce(gens)[0])
        b = b[:s5.fa._int_row_reduce(gens)[2], :]                    # basis of the lattice
        self.basis = np.array(b.tolist(), float)
        self.pinv = np.linalg.pinv(self.basis)
        r = sp.Matrix([self.coords(v) for v in rel])
        h, _, k = s5.fa._int_row_reduce(r.tolist())
        d, _, v = smith_normal_decomp(sp.Matrix(h[:k]))
        self.v = np.array(v.tolist(), dtype=object)
        n = b.rows
        diag = [abs(int(d[i, i])) if i < k else 0 for i in range(n)]
        keep = [i for i in range(n) if diag[i] != 1]
        self.keep, self.mod = keep, [diag[i] for i in keep]

    def coords(self, v):
        c = np.round(np.array(v, float) @ self.pinv)
        assert np.abs(c @ self.basis - v).max() < 1e-6
        return [int(x) for x in c]

    def cls(self, v):
        c = np.array(self.coords(v), dtype=object) @ self.v
        return tuple(int(c[i]) % m if m else int(c[i]) for i, m in zip(self.keep, self.mod,
                                                                       strict=True))


def multiplets(p):
    """{role: [field]} one highest-type weight per multiplet; hidden weights all kept."""
    f = p.fields
    one = next(x.colour for x in f if x.y == 1 and x.t3 == 1)
    bar = tuple(-a for a in one)
    names = {(1, 1, one): "Q", (-1, 1, bar): "Qb", (-4, 0, bar): "u", (4, 0, one): "ub",
             (2, 0, bar): "d", (-2, 0, one): "D", (-3, 1, (0, 0)): "L", (3, 1, (0, 0)): "H",
             (6, 0, (0, 0)): "e", (-6, 0, (0, 0)): "eb", (0, 0, (0, 0)): "N", (0, 2, (0, 0)): "T",
             (5, 1, bar): "X", (-5, 1, one): "Xb", (0, 0, (1, 1)): "O"}
    out = {}
    for x in f:
        k = names.get((x.y, x.t3, x.colour))
        if k:
            out.setdefault(k, []).extend([x] * x.n)
    return out



def singlets(p, hidden=True):
    """Neutral fields of the Standard Model (hidden: also of the hidden group), one per key."""
    gi, hr = p.st.gi, s5.hidden_roots(p)
    return [x for x in {x.key: x for x in p.fields}.values()
            if x.neutral and not (x.zero and x.a == 0)
            and not (hidden and any(abs(np.array(x.q) @ gi @ r) > 1e-6 for r in hr))]


# ------------------------------------------------------------------ step 1: characters

ROLES = ("D", "d"), ("Qb", "Q"), ("ub", "u"), ("eb", "e"), ("Xb", "X")


def left_over(a, b, n):
    """Classes of the ``a`` without a mirror in ``b``, and of the mirrors without a partner."""
    ca, cb = Counter(a), Counter(-x % n for x in b)
    return sorted((ca - cb).elements()), sorted((cb - ca).elements())


def fits(a, b, s, n):
    return any(all((a[i] + b[j] + s) % n == 0 for i, j in enumerate(q))
               for q in itertools.permutations(range(3)))


def test(v, n):
    """v: {role: classes mod n}, W neutral. (first test failed or "ok", choices of H_u, H_d)."""
    for x, y in ROLES:
        if left_over(v.get(y, []), v.get(x, []), n)[1]:
            return "pair " + x, []
    q, u, e = (left_over(v[a], v.get(a + "b", []), n)[0] for a in "Que")
    d = left_over(v["d"], v["D"], n)[0]
    lep, extra = left_over(v["L"], v["H"], n)
    if len(extra) > 1:
        return "more Higgs pairs", []
    cands = ([(-extra[0] % n, lep, False)] if extra else
             [(h, sorted([*lep, -h % n]), True) for h in sorted(set(v["H"]))])
    stage, out = 0, []
    for hu, ls, mu in cands:
        if not fits(q, u, hu, n):
            continue
        stage = max(stage, 1)
        for hd in sorted(set(ls)):
            if not fits(q, d, hd, n):
                continue
            stage, m = max(stage, 2), list(ls)
            m.remove(hd)
            if not fits(m, e, hd, n):
                continue
            stage = max(stage, 3)

            def zero(*s):
                return any(sum(x) % n == 0 for x in s)
            pairs = itertools.combinations
            udd = zero(*((a, *x) for a in u for x in pairs(d, 2)))
            lnv = zero(*itertools.product(q, m, d), *((*x, a) for x in pairs(m, 2) for a in e),
                       *((a, hu) for a in m))
            if udd and lnv:
                continue
            stage = 4
            out.append({"u d d": udd, "L violation": lnv, "mu allowed": mu, "H_u, H_d": (hu, hd),
                        "Q Q Q L": zero(
                            *((*x, a) for x in itertools.combinations_with_replacement(q, 3)
                              for a in m)),
                        "matter": {"Q": q, "u": u, "d": d, "e": e, "L": m}})
    return ("no up", "no down", "no lepton", "proton", "ok")[stage], out


def d_flat(q, tr):
    """Indices that can be on together in sum n q = -c Tr q, c > 0, or None."""
    q = np.array(q, float).reshape(-1, 14)
    n = len(q)
    if not n:
        return None
    r = linprog(np.r_[np.zeros(n), -np.ones(n), 0], b_eq=np.zeros(14), b_ub=np.zeros(n),
                A_eq=np.c_[q.T, np.zeros((14, n)), np.array(tr, float) / 6],
                A_ub=np.c_[-np.eye(n), np.eye(n), np.zeros(n)],
                bounds=[(0, None)] * n + [(0, 1)] * n + [(1, None)], method="highs")
    return None if r.status else [i for i in range(n) if r.x[n + i] > .5]


class Model:
    def __init__(self, p, name, hidden=True):
        self.p, self.name, self.hidden = p, name, hidden
        self.m, self.n = multiplets(p), singlets(p, hidden)
        self.g = Classes(p, hidden)
        self.q = np.array([x.q for x in self.n], float)
        self.need = int(np.linalg.matrix_rank(self.q))
        self.k = np.array([self.g.cls(int_vec(x)) for x in self.n], dtype=np.int64)
        self.c = {k: np.array([self.g.cls(int_vec(x)) for x in v], dtype=np.int64)
                  for k, v in self.m.items() if k not in ("N", "O", "T")}
        self.flip = {(a, b): self.conjugate(a, b) for a, b in PAIRS if a in self.m and b in self.m}
        w = np.array(p.rule[3]) * 6
        lower = [y for y in p.fields if y.y == 3 and y.t3 == -1 and y.colour == (0, 0)]
        self.lower = [next(y for y in lower if (y.a, y.r, y.d) == (h.a, h.r, h.d) and np.allclose(
            np.array(h.q) - np.array(y.q), np.round(w))) for h in self.m["H"]]
        self.special = [(i, j) for i, h in enumerate(self.m["H"])
                        for j, y in enumerate(self.flip["H", "L"]) if h.a in (2, 4)
                        and y.a in (2, 4) and not any(a + b for a, b in zip(h.q, y.q, strict=True))]

    def conjugate(self, a, b):
        x, y = self.m[a][0], self.m[b][0].y
        c, t = tuple(-z for z in x.colour), -x.t3
        return [z for z in self.p.fields if (z.colour, z.t3, z.y) == (c, t, y) for _ in range(z.n)]

    def flat(self, x, n):
        """D-flat support of the kernel of a character if only hypercharge is left, or its rank."""
        ker = np.flatnonzero((self.k @ np.array(x)) % n == 0)
        on = d_flat(self.q[ker], self.p.T)
        if on is None:
            return None, 0
        r = int(np.linalg.matrix_rank(self.q[ker[on]]))
        return (tuple(int(i) for i in ker[on]) if r == self.need else None), r

    def characters(self, n):
        """(numbers, {D-flat support: (character, choices)})."""
        opts = [[t for t in range(n) if t * m % n == 0] if m else range(n) for m in self.g.mod]
        x = np.array(list(itertools.product(*opts)), dtype=np.int64)
        x = x[(x @ np.array(self.g.cls(self.g.w))) % n == 0]
        cnt, out = Counter({"all": len(x)}), {}
        for blk in np.array_split(x, max(1, len(x) // 100000)):
            ok = np.ones(len(blk), bool)
            for a, b in ROLES:
                if a in self.c:
                    u, v = blk @ self.c[a].T % n, blk @ self.c[b].T % n
                    for t in range(n):
                        ok &= (u == t).sum(1) <= (v == -t % n).sum(1)
            cnt["an extra pair is massless"] += int((~ok).sum())
            for y in blk[ok]:
                s, info = test({k: [int(z) for z in v @ y % n] for k, v in self.c.items()}, n)
                if s == "ok" and y.any():
                    on, r = self.flat(y, n)
                    s = "passes" if on else "extra U(1) left" if r else "not D-flat"
                    if on:
                        out.setdefault(on, (tuple(int(t) for t in y), info))
                cnt[s] += 1
        return dict(cnt), out


def order_six(model):
    """Numbers of the products (matter parity) x (Z3 that allows masses and Yukawas) by outcome."""
    opts = [[t for t in range(3) if t * m % 3 == 0] if m else range(3) for m in model.g.mod]
    x = np.array(list(itertools.product(*opts)), dtype=np.int64)
    x = x[(x @ np.array(model.g.cls(model.g.w))) % 3 == 0]
    three, cnt = [], Counter()
    for y in x[x.any(1)]:
        s, _ = test({k: [int(z) for z in v @ y % 3] for k, v in model.c.items()}, 3)
        ker = (model.k @ y) % 3 == 0
        if s in ("proton", "ok") and np.linalg.matrix_rank(model.q[ker]) == model.need:
            three.append(y)
    for par, _ in model.characters(2)[1].values():
        for y in three:
            z = (3 * np.array(par) + 2 * y) % 6
            s, _ = test({k: [int(t) for t in v @ z % 6] for k, v in model.c.items()}, 6)
            cnt[("passes" if model.flat(z, 6)[0] else "U(1) left or not D-flat")
                if s == "ok" else s] += 1
    return dict(cnt)


# ------------------------------------------------------------------ step 2: monomials

def special_rows(model):
    return {i for i, _ in model.special}, {j for _, j in model.special}


class Oracle:
    """Lowest monomial of the vevs in a set A that completes a product (rules of e6_model_s5)."""

    def __init__(self, model, cap=60):
        self.n, self.r = model.n, s5.Rules(model.n, cap)
        self.at = {id(x): i for i, x in enumerate(self.r.on)}
        self.memo = {}

    def cubic(self, off, a):
        if len(off) == 3:
            return [frozenset()] if s5.any_cubic(off) else []
        if len(off) == 2:
            q = tuple(-x - y for x, y in zip(off[0].q, off[1].q, strict=True))
            return [frozenset([i]) for x in self.r.by.get(q, ()) if (i := self.at[id(x)]) in a
                    and s5.any_cubic([*off, x])]
        for i in sorted(a):
            for t in self.cubic([*off, self.r.on[i]], a):
                return [t | {i}]
        return []

    def solve(self, off, a, size=0, extra=None):
        """Exponents of the lowest monomial; extra = (row, lower bound)."""
        r, n, k = self.r, len(self.n), len(self.r.MOD)
        t = np.zeros(r.a.shape[0])
        t[14] = t[15] = -6
        t[-2], t[-1] = 1, 4
        for x in off:
            t -= r.vector(x)
        have = [any(x.a in s for x in off) for s in ((1,), (2, 4), (3,))]
        even = [i for i in (1, 2) if not have[i]]
        ub, best = np.zeros(n), None
        ub[list(a)] = r.cap
        for need in ([[]] if have[0] or not even else [[0], even]):
            cons = [LinearConstraint(r.a, t, t), LinearConstraint(
                np.r_[np.ones(n), np.zeros(k + 2), 1.][None], max(0, size - len(off)), np.inf)]
            cons += [LinearConstraint(np.r_[r.kinds[:, i], np.zeros(k + 3)][None], 1, np.inf)
                     for i in need]
            if extra:
                cons.append(LinearConstraint(np.r_[extra[0], np.zeros(k + 3)][None], extra[1],
                                             np.inf))
            z = milp(np.r_[np.ones(n), np.zeros(k + 3)], constraints=cons,
                     integrality=np.ones(n + k + 3), bounds=Bounds(
                         np.r_[np.zeros(n + 2), np.full(k, -999), 0],
                         np.r_[ub, 999, 999, np.full(k, 999), 1]))
            if z.x is not None and (best is None or round(z.fun) < best.sum()):
                best = np.round(z.x[:n])
        return best

    def order(self, off, a):
        """Number of vevs, or None if forbidden to all orders (exponents up to cap)."""
        key = tuple(sorted(str(x.key) for x in off)), frozenset(a)
        if key not in self.memo:
            c = self.cubic(list(off), a) if len(off) <= 3 else []
            x = self.solve(off, a, 3)
            got = [3 - len(off)] * bool(c) + ([] if x is None else [int(x.sum())])
            self.memo[key] = min(got, default=None)
        return self.memo[key]

    def matrix(self, xs, ys, a, *more):
        z = [[self.order((x, y, *more), a) for y in ys] for x in xs]
        return np.array([[-1 if t is None else t for t in r] for r in z])


def breaking(o, a):
    """(order of the first W monomial, lowest order at which no U(1)_R is left)."""
    a, n = sorted(a), len(o.n)
    row, inside = [], {i: k for k, i in enumerate(a)}
    for i, j in itertools.combinations_with_replacement(a, 2):          # exact cubic terms
        for t in o.cubic([o.r.on[i], o.r.on[j]], a):
            v = np.zeros(len(a))
            for y in (i, j, *t):
                v[inside[y]] += 1
            row.append(v)
    x = o.solve((), a, 3)
    if x is not None:
        row.append(x[a])
    if not row:
        return None, None
    first = last = int(min(v.sum() for v in row))
    while True:
        e = np.array(row)
        rho = np.linalg.lstsq(e, np.ones(len(e)), rcond=None)[0]
        if np.abs(e @ rho - 1).max() > 1e-7:
            return first, last
        full = np.zeros(n)
        full[a] = rho
        new = [v[a] for s in (1, -1) if (v := o.solve((), a, 3, (s * full, s + .01))) is not None]
        if not new:
            return first, None
        row.append(min(new, key=lambda v: v.sum()))
        last = max(last, int(row[-1].sum()))


# ------------------------------------------------------------------ step 3: integer programs

R6MOD = np.array([6, 2, 3, 2, 2, 3, 3])                                   # R6 with the moduli on


def monomials(fields, on, off, kmax=6, cache={}):                         # noqa: B006
    """All monomials (sorted tuples) with <= kmax vevs of ``on`` that complete ``off``."""
    on = tuple(on)
    v = np.array([s5.Rules.vector(fields[i]) for i in on])
    if cache.get("key") != (id(fields), on):
        cache.clear()
        cache.update(key=(id(fields), on), h={k: defaultdict(list) for k in range(4)})
        for k, h in cache["h"].items():
            for t in itertools.combinations_with_replacement(range(len(on)), k):
                h[tuple(int(z) for z in v[list(t), :14].sum(0))].append(t)
    h, base = cache["h"], np.sum([np.zeros(23)] + [s5.Rules.vector(x) for x in off], 0)
    out, n3 = set(), 3 - len(off)
    for k in range(max(0, 2 - len(off)), kmax + 1):
        one = (k + 1) // 2
        for c, l1 in h[one].items():
            for y in h[k - one].get(tuple(int(z) for z in -base[:14] - np.array(c)), ()):
                for x in l1:
                    t = sorted(x + y)
                    key = tuple(on[i] for i in t)
                    if key in out:
                        continue
                    tot = base + v[t].sum(0)
                    s = -1 - tot[14:16] / 6
                    kinds = {fields[i].a for i in key} | {x.a for x in off}
                    if (s.min() > -1e-9 and np.abs(s - np.round(s)).max() < 1e-9
                            and not ((tot[16:] - [0, 0, 0, 0, 0, 1, 1]) % R6MOD).any()
                            and (1 in kinds or (kinds & {2, 4} and 3 in kinds))
                            or k == n3 and s5.any_cubic([*off, *(fields[i] for i in key)])):
                        out.add(key)
    return out


def least(sets):
    keep = []
    for t in sorted({frozenset(t) for t in sets}, key=lambda t: (len(t), sorted(t))):
        if not any(z <= t for z in keep):
            keep.append(t)
    return keep


def supports(fields, on, off, kmax=6):
    return least(monomials(fields, on, off, kmax))


class Program:
    """Binary x_i (vev on), n_i (D-terms) with sum n q = -c Tr q, c > 0; more rows are added."""

    def __init__(self, model, on, kmax=6):
        self.f, self.m, self.model, self.kmax = model.n, model.m, model, kmax
        self.on = [i for i in sorted(on) if not self.f[i].zero]
        n = self.size = len(self.on)
        self.x = {i: k for k, i in enumerate(self.on)}
        self.lb, self.ub = [0.] * (2 * n) + [1.], [1.] * n + [1000.] * (n + 1)
        self.kind = [1] * n + [0] * (n + 1)
        self.rows, self.cols, self.vals, self.lo, self.hi = [], [], [], [], []
        self.made, self.terms, q = {}, {}, model.q[self.on]
        for i in range(n):
            self.add([(n + i, 1), (i, -1000)], -np.inf, 0)
            self.add([(n + i, 1), (i, -.01)], 0, np.inf)
        for k in range(14):
            self.add([(n + i, q[i][k]) for i in range(n)] + [(2 * n, model.p.T[k] / 6)], 0, 0)

    def add(self, terms, low, high):
        for i, v in terms:
            if v:
                self.rows.append(len(self.lo))
                self.cols.append(i)
                self.vals.append(float(v))
        self.lo.append(low)
        self.hi.append(high)

    def new(self, integer, low=0., high=1.):
        self.lb.append(low)
        self.ub.append(high)
        self.kind.append(integer)
        return len(self.ub) - 1

    def present(self, t):
        """Variable <= every vev of the monomial t."""
        if t not in self.made:
            self.made[t] = self.new(0)
            for i in t:
                self.add([(self.made[t], 1), (self.x[i], -1)], -np.inf, 0)
        return self.made[t]

    def absent(self, t, *relax):
        """Not all the vevs of t are on, unless one of the binaries ``relax`` is on."""
        self.add([(self.x[i], 1) for i in t] + [(j, -1) for j in relax], -np.inf, len(t) - 1)

    def supports(self, off):
        key = tuple(sorted(str(t.key) for t in off))
        if key not in self.terms:
            self.terms[key] = supports(self.f, self.on, off, self.kmax)
        return self.terms[key]

    def assign(self, z, number):
        """z = {(row, column): binary}: a matching with ``number`` entries."""
        for side in (0, 1):
            for a in {k[side] for k in z}:
                self.add([(j, 1) for k, j in z.items() if k[side] == a], 0, 1)
        self.add([(j, 1) for j in z.values()], number, np.inf)

    def match(self, xs, ys, number, *more):
        z = {}
        for (a, x), (b, y) in itertools.product(enumerate(xs), enumerate(ys)):
            if s := self.supports((x, y, *more)):
                j = z[a, b] = self.new(1)
                self.add([(j, 1)] + [(self.present(t), -1) for t in s], -np.inf, 0)
        self.assign(z, number)

    def pairs(self):
        """Every extra pair except the special Higgs pair is heavy (neutral ones are not asked)."""
        r, c = special_rows(self.model)
        for (a, _), ys in self.model.flip.items():
            if a not in ("X", "O", "T"):
                xs = self.m[a] if a != "H" else [h for i, h in enumerate(self.m["H"]) if i not in r]
                ys = ys if a != "H" else [y for j, y in enumerate(ys) if j not in c]
                self.match(xs, ys, len(xs))

    def run(self, seconds):
        """"infeasible", "open" or the set of vevs (as many as possible)."""
        cost = np.zeros(len(self.ub))
        cost[:self.size] = -1
        a = ssp.csr_matrix((self.vals, (self.rows, self.cols)), (len(self.lo), len(self.ub)))
        z = milp(cost, constraints=LinearConstraint(a, self.lo, self.hi), integrality=self.kind,
                 bounds=Bounds(self.lb, self.ub),
                 options={"time_limit": seconds, "mip_rel_gap": .5})
        if z.x is None:
            return "infeasible" if z.status == 2 else "open"
        return frozenset(i for i in self.on if z.x[self.x[i]] > .5)


def top_pairs(model, a):
    """Pairs of vevs of the order-2 couplings Q u H_u with the special H_u."""
    h = model.lower[min(special_rows(model)[0])]
    return sorted({t for x in model.m["Q"] for y in model.m["u"]
                   for t in monomials(model.n, sorted(a), (x, y, h), 2) if len(t) == 2})


def vev_bound(model, a, i):
    """Largest alpha' |s_i|^2 allowed by the D-terms with the vevs a, or inf (None: not D-flat).
    sum q |s|^2 = -Tr q / (48 pi^2 alpha'): g^2 M_P^2 Tr q / (192 pi^2), M_P^2 = 4 / (g^2 alpha').
    """
    a = sorted(a)
    z = linprog(-np.eye(len(a))[a.index(i)], A_eq=model.q[a].T, bounds=[(0, None)] * len(a),
                b_eq=-np.array(model.p.T, float) / (48 * np.pi ** 2))
    return None if z.status == 2 else np.inf if z.status in (3, 4) else -z.fun


def flat_set(model, on, up, kw=6, flat=5, triples=(), light=True, seconds=300, kmax=6,
             rounds=60, free=False):
    """No W monomial up to order kw; not more F-term equations up to order ``flat`` from the
    fields that are off than free directions (None: not asked); every extra pair heavy;
    light: one Higgs pair without mass up to order kw; triples: exact cubics (Qbar, Q, vev) of
    the pairs that the moduli would lift, at the rational point. Sets whose F-terms have no
    generic solution with all the vevs nonzero are cut one by one (``rounds``). free: the two
    vevs of one order-2 up coupling can grow together along a D-flat direction."""
    g = Program(model, on, kmax)
    f, m = g.f, g.m
    for t in least(monomials(f, g.on, (), kw)):
        g.absent(t)
    if flat:
        eq = []
        for i in range(len(f)):
            if s := least(monomials(f, g.on, (f[i],), flat)):
                eq.append(g.new(1))
                for t in s:
                    if i not in t:
                        g.absent(t, eq[-1], *([g.x[i]] if i in g.x else []))
        g.add([(j, 1) for j in eq] + [(k, -1) for k in range(g.size)], -np.inf, -model.need)
    g.pairs()
    hs, ls = m["H"], model.flip["H", "L"]
    if light:
        a, b = [g.new(1) for _ in hs], [g.new(1) for _ in ls]
        g.add([(j, 1) for j in a + b], 0, len(hs) - 1)
        for (i, x), (j, y) in itertools.product(enumerate(hs), enumerate(ls)):
            for t in least(monomials(f, g.on, (x, y), kw)):
                g.absent(t, a[i], b[j])
    if up:
        g.match(m["Q"], m["u"], up, model.lower[min(special_rows(model)[0])])
    if triples:
        z = defaultdict(list)
        for i, j, k in triples:
            if k in g.x:
                z[i, j].append(k)
        y = {k: g.new(1) for k in z}
        for k, j in y.items():
            g.add([(j, 1)] + [(g.x[i], -1) for i in z[k]], -np.inf, 0)
        g.assign(y, len({i for i, _, _ in triples}))
    if free:
        k = [g.new(0, 0, 1000) for _ in g.on]
        for i, j in enumerate(k):
            g.add([(j, 1), (i, -1000)], -np.inf, 0)
        for c in range(14):
            g.add([(j, model.q[i][c]) for i, j in zip(g.on, k, strict=True)], 0, 0)
        y = []
        for t in top_pairs(model, g.on):
            y.append(g.new(1))
            for i in t:
                g.add([(k[g.x[i]], 1), (y[-1], -1)], 0, np.inf)
        g.add([(j, 1) for j in y], 1, np.inf)
    everything = {}
    for _ in range(rounds):
        a = g.run(seconds)
        if isinstance(a, str) or not flat:
            return a
        bad = solvable(model, a, flat)[2]
        if not bad:
            return a
        for i in range(len(f)):
            if i not in everything:
                everything[i] = monomials(f, g.on, (f[i],), flat)
        single = [[i] for i, s in everything.items()
                  if i not in a and sum(set(t) <= a for t in s) == 1]
        for js in single or [bad]:                     # these equations need another monomial
            used, other = set(), set()
            for i in js:
                for t in everything[i]:
                    if set(t) <= a:
                        used |= set(t)
                    elif i not in t:
                        other.add(frozenset(t))
            g.add([(g.x[i], -1) for i in used] + [(g.present(t), 1) for t in other]
                  + [(g.x[i], 1) for i in js if i in g.x], 1 - len(used), np.inf)
    return "open"


def solvable(model, a, flat):
    """(F-term equations up to order ``flat``, rank of their Newton polytopes, a smallest set of
    equations with more members than dimensions). With generic coefficients there is a solution
    with all the vevs nonzero iff no such set exists (Bernstein)."""
    a, rng, eq = sorted(a), np.random.default_rng(0), {}
    for i in set(range(len(model.n))) - set(a):
        s = sorted(monomials(model.n, a, (model.n[i],), flat))
        if s:
            e = np.array([[t.count(j) for j in a] for t in s], float)
            eq[i] = rng.normal(size=len(s) - 1) @ (e[1:] - e[0]) if len(s) > 1 else 0 * e[0]

    def r(js):
        return int(np.linalg.matrix_rank(np.array([eq[j] for j in js]))) if js else 0
    bad = sorted(eq)
    full = r(bad)
    if full == len(bad):
        return len(eq), full, []
    for j in sorted(eq):                               # shrink to a circuit
        if r([i for i in bad if i != j]) < len(bad) - 1:
            bad.remove(j)
    return len(eq), full, bad


# ------------------------------------------------------------------ tables

def table(model, o, on, x, info):
    """Lowest orders and ranks on a D-flat support that keeps the parity x."""
    p, m, a = model.p, model.m, frozenset(on)
    first, r_break = breaking(o, on)

    def par(y):
        return int(np.array(model.g.cls(int_vec(y)), dtype=np.int64) @ np.array(x) % 2)

    def short(z):
        return {"rank": rank(z), "of": len(z), "rank up to each order": ranks(
            [[None if t < 0 else int(t) for t in y] for y in z])}
    r, c = min(model.special)
    out = {"fields on": len(on), "first W monomial": first, "no U(1)_R from order": r_break,
           "mu of the special pair": o.order((m["H"][r], model.flip["H", "L"][c]), a)}
    for (s, t), ys in model.flip.items():
        out[f"{s} {t}"] = short(o.matrix(m[s], ys, a))
    out["up, special H_u"] = short(o.matrix(m["Q"], m["u"], a, model.lower[r]))
    out["up, any H_u"] = [[h.a, short(o.matrix(m["Q"], m["u"], a, h))] for h in {
        y.key: y for y in model.lower}.values()]
    groups, _ = s5.matter(p)
    hd = [y for y in groups["Q d L"][2] if y.a in (2, 4) and par(y) == par(model.flip["H", "L"][c])]
    if hd:
        q, d, _ = groups["Q d L"]
        out["down, special H_d"] = short(o.matrix(q, d, a, hd[0]))
        lp, e, _ = groups["L e L"]
        z = o.matrix(lp, e, a, hd[0])
        out["lepton, special H_d"] = short(z)
    one = {k: v[0] for k, v in info["matter"].items() if len(set(v)) == 1}
    assert len(one) == 5  # the three families have equal parities
    h = info["H_u, H_d"][1]
    want = {k: [one[z] for z in k.split()] for k in ("Q d L", "L e L", "u d d", "Q Q Q L",
                                                     "u u d e")}
    for k, w in want.items():
        t0, best = time.time(), None
        for z in itertools.product(*groups[k]):
            if all(par(y) == b for y, b in zip(z, w, strict=True)):
                v = o.order(z, a)
                best = v if best is None or (v is not None and v < best) else best
            if time.time() - t0 > 60:
                best = f"<= {best}"
                break
        out[k] = best
    return out | {"parity of H_d": h}


DATA = Path(__file__).resolve().parents[1] / "data" / "e6_s5_vacua.json"


def main(orb, fld, locus, mode, case=None):
    out = json.loads(DATA.read_text()) if DATA.exists() else {}
    for name in [case] if case else s5.CASES:
        p = point(orb, fld, locus, name)
        model = Model(p, name)
        res = out.setdefault(name, {})
        if mode == "symmetry":
            for hidden in (True, False):
                mo = model if hidden else Model(p, name, False)
                for n in (2, 3, 4):
                    cnt, good = mo.characters(n)
                    res[f"Z{n}, hidden group {'kept' if hidden else 'free'}"] = cnt | {
                        "supports": sorted(map(len, good))}
                    print(name, hidden, n, cnt, sorted(map(len, good)), flush=True)
            res["Z6"] = order_six(model)
            res["all neutral fields: first W monomial, no U(1)_R from"] = breaking(
                Oracle(model), range(len(model.n)))
        else:
            good = model.characters(2)[1]
            rows = []
            for on, (x, info) in good.items():
                if mode == "table":
                    rows.append(table(model, Oracle(model), on, x, info[0]))
                else:                       # the weakest version: W from order 5, F to order 3
                    z = flat_set(model, on, 3 if name == "S5c" else 0, 4, 3)
                    rows.append({"fields": len(on), "vevs": z if isinstance(z, str) else sorted(z)})
                    if not isinstance(z, str):
                        a = sorted(z)
                        rows[-1] |= table(model, Oracle(model), a, x, info[0]) | {
                            "F-terms, rank": solvable(model, a, 3)[:2],
                            "bounds on alpha' |s|^2 of the top vevs": {
                                str(t): [str(round(float(vev_bound(model, a, i)), 4)) for i in t]
                                for t in top_pairs(model, a)}}
                print(name, json.dumps(s5.plain(rows[-1])), flush=True)
            res[mode] = rows
        DATA.write_text(json.dumps(s5.plain(out)) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
