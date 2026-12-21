"""Do the exotics of the E6 transposition witness decouple? Selection rules only.

Model: heterotic Z6-II asymmetric orbifold on N(E6^4), gauge algebra su(3)_2^3 + u(1)^8, massless
spectrum read from ``strings4d.e6_three_three_one`` (58 left-handed chiral multiplets).

What this script does (everything is a NECESSARY condition; no amplitude is computed):

1. enumerates the superpotential monomials of degree 3..6 allowed by (a) zero abelian charge in
   all 12 components, (b) the point-group rule (twist numbers add to 0 mod 6), (c) H-momentum
   (``h_momentum_ok``) and (d) su(3)^3 invariance. The su(3) invariants of each factor are spanned
   (first fundamental theorem for SL(3)) by products of delta^i_j and epsilons; an adjoint is a
   traceless matrix A^i_j. ALL such contractions are included, so d- and f-type couplings and
   adjoint insertions are covered. Identical fields are handled automatically because every
   contraction is evaluated as a polynomial (antisymmetric ones vanish numerically);
2. gives every (monomial, contraction) an independent random coefficient, switches on random
   values of the Standard-Model-neutral components ("vev fields") and builds the Hessian of W;
3. reads the rank of the blocks of the Hessian that pair Standard Model representations with
   their conjugates, order by order;
4. checks the necessary (Cartan) D-flatness conditions with an exact rational certificate;
5. reads the Yukawa textures of the light states (third derivatives of W).

Arithmetic: integers modulo the prime P = 4093, random values with fixed seeds. A rank modulo P at
a random point is a rigorous LOWER bound of the generic rank and equals it with probability
~ 1 - 1/P per minor; every rank is taken as the maximum over SEEDS.

Run:  PYTHONPATH=src python agents/opus-5.5-high/exotics/exotics.py [--all-shifts] [--deg6]
"""

# ruff: noqa: B905, B023
from __future__ import annotations

import itertools
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np

from strings4d import e6_three_three_one as m

P = 4093
SEEDS = (11, 23, 37)
CANON = str(("2/3", "0", "2/3", "2/3", "2/3", "2/3"))
EPS = np.zeros((3, 3, 3), dtype=np.int64)
for _a, _b, _c in itertools.permutations(range(3)):
    EPS[_a, _b, _c] = round(np.linalg.det(np.eye(3)[[_a, _b, _c]]))
ID3 = np.eye(3, dtype=np.int64)
LETTERS = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"


# ------------------------------------------------------------------ fields

class Field:
    """One chiral multiplet. ``axes`` = list of (factor, 'u' | 'l') tensor indices."""

    def __init__(self, name, sector, rep, q, tw, r):
        self.name, self.sector, self.rep, self.q, self.tw, self.r = name, sector, rep, q, tw, r
        self.axes = []
        for i, x in enumerate(rep):
            if x == 3:
                self.axes.append((i, "u"))
            elif x == -3:
                self.axes.append((i, "l"))
            elif x == 8:
                self.axes += [(i, "u"), (i, "l")]
        self.shape = (3,) * len(self.axes)
        self.dim = 3 ** len(self.axes)
        self.qi = tuple(int(3 * x) for x in q)          # integer key for hashing


def build_fields(t):
    """The 58 chiral multiplets with names, twist numbers and H-momenta."""
    fs = [Field("T3", "theta3", (3, 3, 3), t["theta3_T"], 3, m.R_THETA3)]
    for i, q in enumerate(t["theta3_adjoints"]):
        fs.append(Field(f"A3_{i}", "theta3", tuple(8 if j == i else 1 for j in range(3)), q, 3,
                        m.R_THETA3))
    for a, q in enumerate(t["theta3_singlets"]):
        fs.append(Field(f"S3_{a}", "theta3", (1, 1, 1), q, 3, m.R_THETA3))
    for i, lab in enumerate(t["antitriplets"]):
        for a, q in enumerate(lab):
            fs.append(Field(f"X{i}_{a}", "theta1", tuple(-3 if j == i else 1 for j in range(3)),
                            q, 1, m.R_THETA1))
    fs.append(Field("T1", "plane1", (3, 3, 3), m.ZERO, 0, m.R_PLANE[1]))
    fs.append(Field("Tb", "plane2", (-3, -3, -3), m.ZERO, 0, m.R_PLANE[2]))
    for i in range(3):
        fs.append(Field(f"A0_{i}", "plane3", tuple(8 if j == i else 1 for j in range(3)), m.ZERO,
                        0, m.R_PLANE[3]))
    for a in range(2):
        fs.append(Field(f"M_{a}", "plane3", (1, 1, 1), m.ZERO, 0, m.R_PLANE[3]))
    for k, qs in sorted(t["untwisted_singlets"].items()):
        for a, q in enumerate(qs):
            fs.append(Field(f"U{k}_{a}", f"plane{k}", (1, 1, 1), q, 0, m.R_PLANE[k]))
    assert len(fs) == 58
    return fs


# ------------------------------------------------------------------ monomials

def _neutral_multisets(fs, n):
    """Sorted index tuples of length n with zero total abelian charge (meet in the middle)."""
    idx = range(len(fs))
    nq = len(fs[0].qi)

    def tot(c):
        return tuple(sum(fs[i].qi[k] for i in c) for k in range(nq))

    a = n // 2
    b = n - a
    left = defaultdict(list)
    for c in itertools.combinations_with_replacement(idx, a):
        left[tot(c)].append(c)
    out = []
    for c in itertools.combinations_with_replacement(idx, b):
        key = tuple(-x for x in tot(c))
        for d in left.get(key, ()):
            if d[-1] <= c[0]:
                out.append(d + c)
    return out


def _factor_contractions(ups, lows, own):
    """Spanning set of su(3) invariants of one factor.

    ``ups`` / ``lows``: letters of the upper / lower indices; ``own``: {up letter: low letter} of
    the same adjoint (their delta is a trace and vanishes). Returns a list of
    (delta pairs, eps triples).
    """
    d = len(ups) - len(lows)
    if d % 3:
        return []
    k = abs(d) // 3
    big, small = (ups, lows) if d >= 0 else (lows, ups)

    def triples(rest, kk):
        if kk == 0:
            yield (), rest
            return
        first = rest[0]
        for pair in itertools.combinations(rest[1:], 2):
            tri = (first,) + pair
            left = tuple(x for x in rest if x not in tri)
            for more, rem in triples(left, kk - 1):
                yield (tri,) + more, rem

    out = []
    seen = set()
    for cut in itertools.combinations(big, 3 * k):
        rest_big = tuple(x for x in big if x not in cut)
        for eps, rem in triples(tuple(cut), k):
            assert not rem
            for perm in itertools.permutations(small):
                pairs = tuple(zip(rest_big, perm)) if d >= 0 else tuple(zip(perm, rest_big))
                if any(own.get(u) == lo for u, lo in pairs):
                    continue
                key = (frozenset(pairs), frozenset(eps))
                if key not in seen:
                    seen.add(key)
                    out.append((pairs, eps))
    return out


class Term:
    """A field multiset with one su(3)^3 contraction (a product of deltas and epsilons)."""

    __slots__ = ("slots", "letters", "pairs", "eps", "deg")

    def __init__(self, slots, letters, pairs, eps):
        self.slots, self.letters, self.pairs, self.eps = slots, letters, pairs, eps
        self.deg = len(slots)


def contractions(fs, combo):
    """All Terms of a multiset (empty if no su(3)^3 invariant exists)."""
    letters, ups, lows, own = [], [[], [], []], [[], [], []], {}
    it = iter(LETTERS)
    for s in combo:
        f = fs[s]
        ls = [next(it) for _ in f.axes]
        letters.append("".join(ls))
        prev = None
        for (fac, kind), ch in zip(f.axes, ls):
            (ups if kind == "u" else lows)[fac].append(ch)
            if f.rep[fac] == 8:
                if kind == "u":
                    prev = ch
                else:
                    own[prev] = ch
    per = [_factor_contractions(tuple(ups[i]), tuple(lows[i]), own) for i in range(3)]
    if not all(per):
        return []
    out = []
    for c0, c1, c2 in itertools.product(*per):
        out.append(Term(combo, letters, c0[0] + c1[0] + c2[0], c0[1] + c1[1] + c2[1]))
    return out


def allowed_multisets(fs, n):
    """Multisets of n fields passing abelian charge, point group and H-momentum."""
    out = []
    for combo in _neutral_multisets(fs, n):
        if sum(fs[i].tw for i in combo) % 6:
            continue
        if not m.h_momentum_ok([fs[i].r for i in combo]):
            continue
        out.append(combo)
    return out


def evaluate(term, tensors, open_slots=()):
    """Contract a Term with ``tensors[slot]`` on every slot not in ``open_slots``.

    Returns an int64 array whose axes are the letters of the open slots (in order). No modular
    reduction inside: the caller guarantees small entries.
    """
    ops, subs = [], []
    out = "".join(term.letters[s] for s in open_slots)
    for s in range(term.deg):
        if s in open_slots:
            continue
        ops.append(tensors[s])
        subs.append(term.letters[s])
    for u, lo in term.pairs:
        ops.append(ID3)
        subs.append(u + lo)
    for tri in term.eps:
        ops.append(EPS)
        subs.append("".join(tri))
    return np.einsum(",".join(subs) + "->" + out, *ops, optimize="greedy")


def nonvanishing(fs, term, rng):
    """Is the contraction a nonzero polynomial? (random floats; identical fields share values)"""
    vals = {}
    tens = []
    for s in term.slots:
        if s not in vals:
            vals[s] = rng.standard_normal(fs[s].shape)
        tens.append(vals[s])
    return abs(float(evaluate(term, tens))) > 1e-9



# ------------------------------------------------------------------ the model of one witness

class Model:
    """Fields, Standard Model labels of every component and the allowed terms of one witness."""

    def __init__(self, t, witness, max_deg=5, shared=None):
        self.t = t
        self.c, self.w, self.y = witness
        self.f = 3 - self.c - self.w
        self.fs = build_fields(t)
        self.name = {f.name: i for i, f in enumerate(self.fs)}
        self.off = np.cumsum([0] + [f.dim for f in self.fs])
        self.n = int(self.off[-1])
        self.yab = [m.dot(f.q, self.y) for f in self.fs]
        if shared is not None:              # the terms depend on the shift only
            self.terms, self.counts = shared.terms, shared.counts
        else:
            self.terms = {}                 # degree -> list of nonvanishing Terms
            self.counts = {}
            rng = np.random.default_rng(1)
            for n in range(3, max_deg + 1):
                ms = allowed_multisets(self.fs, n)
                cs = [c for combo in ms for c in contractions(self.fs, combo)]
                good = [c for c in cs if nonvanishing(self.fs, c, rng)]
                self.terms[n] = good
                self.counts[n] = (len(ms), len({c.slots for c in cs}),
                                  len({c.slots for c in good}), len(cs), len(good))
        self._labels()

    # -- component bookkeeping
    def comp(self, name, **idx):
        """Global index of a component; idx by role: c=, w=, f= (and c2/w2/f2 = lower index of
        an adjoint)."""
        i = self.name[name]
        fld = self.fs[i]
        role = {self.c: "c", self.w: "w", self.f: "f"}
        pos, seen = [], set()
        for fac, _kind in fld.axes:
            key = role[fac] + ("2" if fac in seen else "")
            seen.add(fac)
            pos.append(idx[key])
        return int(self.off[i]) + (int(np.ravel_multi_index(pos, fld.shape)) if pos else 0)

    def _labels(self):
        """(colour weight, 2 T3, Y) of every component, for the sanity check of the Hessian."""
        yw = (Fr(1, 6), Fr(1, 6), Fr(-1, 3))
        t3 = (1, -1, 0)
        self.label = []
        for i, fld in enumerate(self.fs):
            for pos in itertools.product(range(3), repeat=len(fld.axes)):
                col, tt, yy = [0, 0, 0], 0, self.yab[i]
                for (fac, kind), p in zip(fld.axes, pos):
                    s = 1 if kind == "u" else -1
                    if fac == self.c:
                        col[p] += s
                    elif fac == self.w:
                        tt += s * t3[p]
                        yy += s * yw[p]
                self.label.append((col[0] - col[1], col[1] - col[2], tt, yy))

    def kinds(self):
        """Field names by role."""
        c, w, f = self.c, self.w, self.f
        k = defaultdict(list)
        for i, fld in enumerate(self.fs):
            nm, ya = fld.name, self.yab[i]
            if fld.rep == (1, 1, 1):
                k["S0" if ya == 0 else ("S+" if ya == 1 else "S-")].append(nm)
                assert ya in (0, 1, -1)
            elif nm.startswith(f"X{c}_"):
                k["C_u" if ya == Fr(-2, 3) else "C_d"].append(nm)
                assert ya in (Fr(-2, 3), Fr(1, 3))
            elif nm.startswith(f"X{w}_"):
                k["W_d" if ya == Fr(-1, 3) else "W_u"].append(nm)
                assert ya in (Fr(-1, 3), Fr(2, 3))
            elif nm.startswith(f"X{f}_"):
                k["F"].append(nm)
                assert ya == 0
            elif fld.rep[c] == 8:
                k["A_c"].append(nm)
            elif fld.rep[w] == 8:
                k["A_w"].append(nm)
            elif fld.rep[f] == 8:
                k["A_f"].append(nm)
        return k

    # -- vevs
    def vev_categories(self):
        """Categories of Standard-Model-neutral directions (colour, SU(2) singlets with Y = 0)."""
        k = self.kinds()
        s0 = k["S0"]
        return {
            "S3n": [x for x in s0 if x.startswith("S3") and not any(self.fs[self.name[x]].q)],
            "S3q": [x for x in s0 if x.startswith("S3") and any(self.fs[self.name[x]].q)],
            "M": [x for x in s0 if x.startswith("M_")],
            "U1s": [x for x in s0 if x.startswith("U1")],
            "U2s": [x for x in s0 if x.startswith("U2")],
            "F": k["F"], "W3": k["W_d"], "Aw": k["A_w"], "Af": k["A_f"],
        }

    def vevs(self, on, rng):
        """{field index: int64 tensor} for the field names in ``on`` (random values)."""
        k = self.kinds()
        out = {}
        for nm in sorted(on):
            i = self.name[nm]
            fld = self.fs[i]
            r = lambda *s: rng.integers(1, P, size=s).astype(np.int64)  # noqa: E731
            if fld.rep == (1, 1, 1):
                out[i] = np.array(int(r(1)[0]), dtype=np.int64)
            elif nm in k["F"]:
                out[i] = r(3)
            elif nm in k["W_d"]:
                out[i] = np.array([0, 0, int(r(1)[0])], dtype=np.int64)
            elif nm in k["A_w"]:
                a = int(r(1)[0])
                out[i] = np.diag([a, a, -2 * a]).astype(np.int64)
            elif nm in k["A_f"]:
                a = r(3, 3)
                a[2, 2] = -(a[0, 0] + a[1, 1])
                out[i] = a
            else:
                raise ValueError(f"{nm} cannot take a vev")
        return out

    # -- Hessian
    def hessian(self, vev, coef, degs):
        """Hessian of W (mod P) at the point ``vev``; ``coef[deg]`` = coefficients of the terms."""
        h = np.zeros((self.n, self.n), dtype=np.int64)
        for d in degs:
            for term, cf in zip(self.terms[d], coef[d]):
                dead = [s for s, i in enumerate(term.slots) if i not in vev]
                if len(dead) > 2:
                    continue
                tens = [vev.get(i) for i in term.slots]
                for p, q in itertools.combinations(range(term.deg), 2):
                    if any(s not in (p, q) for s in dead):
                        continue
                    ip, iq = term.slots[p], term.slots[q]
                    val = evaluate(term, tens, (p, q)) % P
                    val = (val.reshape(self.fs[ip].dim, self.fs[iq].dim) * int(cf)) % P
                    a, b = int(self.off[ip]), int(self.off[iq])
                    h[a:a + val.shape[0], b:b + val.shape[1]] += val
                    h[b:b + val.shape[1], a:a + val.shape[0]] += val.T
        return h % P

    def check_sm_invariance(self, h):
        """Every nonzero Hessian entry pairs opposite colour weight, T3 and Y."""
        for a, b in zip(*np.nonzero(h)):
            la, lb = self.label[a], self.label[b]
            if any(x + z != 0 for x, z in zip(la, lb)):
                return False
        return True

    # -- blocks
    def blocks(self):
        """{name: (row components, column components)} of the vector-like Standard Model pairs.

        Rows and columns are single components of opposite weight, so the rank of a block is the
        number of massive vector-like pairs of that representation.
        """
        k = self.kinds()
        cp = self.comp
        ts = ["T3", "T1"]
        aw, ac = k["A_w"], k["A_c"]
        return {
            "Q (3,2,1/6)": ([cp(x, c=0, w=0, f=g) for x in ts for g in range(3)],
                            [cp("Tb", c=0, w=0, f=g) for g in range(3)]),
            "D (3,1,-1/3)": ([cp(x, c=0, w=2, f=g) for x in ts for g in range(3)],
                             [cp("Tb", c=0, w=2, f=g) for g in range(3)]
                             + [cp(x, c=0) for x in k["C_d"]]),
            "L (1,2,-1/2)": ([cp(x, w=0) for x in k["W_d"]] + [cp(x, w=2, w2=0) for x in aw],
                             [cp(x, w=1) for x in k["W_u"]] + [cp(x, w=0, w2=2) for x in aw]),
            "E (1,1,1)": ([cp(x, w=2) for x in k["W_u"]] + [cp(x) for x in k["S+"]],
                          [cp(x) for x in k["S-"]]),
            "octet (8,1,0)": ([cp(x, c=0, c2=1) for x in ac], [cp(x, c=1, c2=0) for x in ac]),
            "triplet (1,3,0)": ([cp(x, w=0, w2=1) for x in aw], [cp(x, w=1, w2=0) for x in aw]),
        }


# ------------------------------------------------------------------ linear algebra mod P

def rank_mod(mat):
    a = np.array(mat, dtype=np.int64) % P
    r = 0
    rows, cols = a.shape
    for c in range(cols):
        piv = next((i for i in range(r, rows) if a[i, c]), None)
        if piv is None:
            continue
        a[[r, piv]] = a[[piv, r]]
        a[r] = (a[r] * pow(int(a[r, c]), -1, P)) % P
        for i in range(rows):
            if i != r and a[i, c]:
                a[i] = (a[i] - a[i, c] * a[r]) % P
        r += 1
        if r == rows:
            break
    return r


def null_right(mat):
    """Basis (rows) of {v : mat v = 0} mod P."""
    a = np.array(mat, dtype=np.int64) % P
    rows, cols = a.shape
    piv_cols, r = [], 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if a[i, c]), None)
        if piv is None:
            continue
        a[[r, piv]] = a[[piv, r]]
        a[r] = (a[r] * pow(int(a[r, c]), -1, P)) % P
        for i in range(rows):
            if i != r and a[i, c]:
                a[i] = (a[i] - a[i, c] * a[r]) % P
        piv_cols.append(c)
        r += 1
    free = [c for c in range(cols) if c not in piv_cols]
    out = np.zeros((len(free), cols), dtype=np.int64)
    for n, c in enumerate(free):
        out[n, c] = 1
        for i, pc in enumerate(piv_cols):
            out[n, pc] = (-a[i, c]) % P
    return out


# ------------------------------------------------------------------ analyses

def coefficients(model, seed):
    rng = np.random.default_rng(seed)
    return {d: rng.integers(1, P, size=len(ts)) for d, ts in model.terms.items()}


def ranks(model, on, degs_list, seeds=SEEDS, check=False):
    """{block: [rank up to each degree in degs_list]} (max over seeds)."""
    bl = model.blocks()
    out = {k: [0] * len(degs_list) for k in bl}
    for seed in seeds:
        coef = coefficients(model, seed)
        vev = model.vevs(on, np.random.default_rng(1000 + seed))
        h = np.zeros((model.n, model.n), dtype=np.int64)
        for n, d in enumerate(degs_list):
            h = (h + model.hessian(vev, coef, d if isinstance(d, tuple) else (d,))) % P
            if check:
                assert model.check_sm_invariance(h), "Hessian breaks SU(3)xSU(2)xU(1)_Y"
            for k, (rows, cols) in bl.items():
                out[k][n] = max(out[k][n], rank_mod(h[np.ix_(rows, cols)]))
    return out


# ------------------------------------------------------------------ D-flatness (necessary)

def dflat_variables(model):
    """[(label, category, weight vector)]: one variable |vev|^2 per switched-on component.

    Weight = 12 abelian charges + family Cartan (2) + weak Cartan (2). Diagonal adjoint
    directions have weight zero and are left out (they never obstruct this necessary test).
    """
    def cart(p, sign):
        e = [0, 0, 0]
        e[p] = sign
        return [Fr(e[0] - e[1]), Fr(e[1] - e[2])]

    out = []
    for cat, names in model.vev_categories().items():
        for nm in names:
            q = list(model.fs[model.name[nm]].q)
            if cat == "F":
                out += [(f"{nm}[{g}]", cat, q + cart(g, -1) + [Fr(0)] * 2) for g in range(3)]
            elif cat == "W3":
                out.append((f"{nm}[2]", cat, q + [Fr(0)] * 2 + cart(2, -1)))
            elif cat == "Af":
                out += [(f"{nm}[{i}{j}]", cat, q + [Fr(a) - Fr(b) for a, b in
                                                    zip(cart(i, 1), cart(j, 1))] + [Fr(0)] * 2)
                        for i in range(3) for j in range(3) if i != j]
            elif cat != "Aw":
                out.append((nm, cat, q + [Fr(0)] * 4))
    return out


def dflat_support(variables, rows=None):
    """Variables that can be nonzero in a solution of sum_i x_i w_i = 0, x >= 0.

    Float LP (scipy highs) to find the support, then an EXACT rational solution positive on
    the whole support: each LP vertex is rationalised and verified with Fractions.
    Returns (support labels, exact solution {label: Fraction}, all_verified).
    """
    from scipy.optimize import linprog
    w = [v[2] if rows is None else [v[2][r] for r in rows] for v in variables]
    a_eq = np.array([[float(x) for x in col] for col in zip(*w)])
    n = len(variables)
    total = [Fr(0)] * n
    support, ok = [], True
    for i in range(n):
        if total[i] > 0:
            support.append(variables[i][0])
            continue
        c = np.zeros(n)
        c[i] = -1
        res = linprog(c, A_eq=a_eq, b_eq=np.zeros(a_eq.shape[0]), A_ub=np.ones((1, n)),
                      b_ub=[1.0], bounds=[(0, None)] * n, method="highs")
        if res.status != 0 or res.x[i] < 1e-7:
            continue
        x = [Fr(float(v)).limit_denominator(2000) if v > 1e-9 else Fr(0) for v in res.x]
        exact = all(sum((x[j] * w[j][r] for j in range(n)), Fr(0)) == 0
                    for r in range(len(w[0])))
        ok &= exact
        if exact:
            total = [a + b for a, b in zip(total, x)]
        support.append(variables[i][0])
    sol = {variables[i][0]: total[i] for i in range(n) if total[i] > 0}
    return support, sol, ok and set(sol) == set(support)


# ------------------------------------------------------------------ Yukawa textures

def yukawa_ranks(model, on, degs, higgs="all", seeds=SEEDS):
    """Ranks of the Yukawa matrices of the LIGHT states for ONE Higgs direction of each type.

    The neutral component of H_u (Y = +1/2) / H_d (Y = -1/2) is switched on along a random
    combination of the candidate doublets: ``higgs`` = 'all', 'theta1', 'adjoint', or 'single'
    (one theta^1 field). The Yukawa matrix is the corresponding block of the Hessian, projected
    on the null spaces of the mass matrices computed with the same couplings.
    Returns {name: (shape, rank)}.
    """
    k = model.kinds()
    cp = model.comp
    ts = ["T3", "T1"]
    bl = model.blocks()
    out = {}
    for seed in seeds:
        coef = coefficients(model, seed)
        rng = np.random.default_rng(1000 + seed)
        vev = model.vevs(on, rng)
        h0 = model.hessian(vev, coef, degs)

        def with_higgs(kind):
            v = {i: x.copy() for i, x in vev.items()}
            wn = k["W_u"] if kind == "u" else k["W_d"]
            pos_w, pos_a = (0, (1, 2)) if kind == "u" else (1, (2, 1))
            if higgs in ("all", "theta1", "single"):
                for nm in (wn[:1] if higgs == "single" else wn):
                    i = model.name[nm]
                    v.setdefault(i, np.zeros(3, dtype=np.int64))[pos_w] = int(rng.integers(1, P))
            if higgs in ("all", "adjoint"):
                for nm in k["A_w"]:
                    i = model.name[nm]
                    v.setdefault(i, np.zeros((3, 3), dtype=np.int64))[pos_a] = int(
                        rng.integers(1, P))
            return model.hessian(v, coef, degs)

        hu, hd = with_higgs("u"), with_higgs("d")
        # light states = null spaces of the mass blocks
        q_rows_u = [cp(x, c=0, w=0, f=g) for x in ts for g in range(3)]
        q_rows_d = [cp(x, c=0, w=1, f=g) for x in ts for g in range(3)]
        qbar_u = [cp("Tb", c=0, w=0, f=g) for g in range(3)]
        qbar_d = [cp("Tb", c=0, w=1, f=g) for g in range(3)]
        n_qu = null_right(h0[np.ix_(q_rows_u, qbar_u)].T)
        n_qd = null_right(h0[np.ix_(q_rows_d, qbar_d)].T)
        d_rows, d_cols = bl["D (3,1,-1/3)"]
        n_dc = null_right(h0[np.ix_(d_rows, d_cols)])
        l_rows, l_cols = bl["L (1,2,-1/2)"]
        n_l = null_right(h0[np.ix_(l_rows, l_cols)].T)
        e_rows, e_cols = bl["E (1,1,1)"]
        n_ec = null_right(h0[np.ix_(e_rows, e_cols)].T)
        uc = [cp(x, c=0) for x in k["C_u"]]
        mats = {
            "up    Q u^c H_u": (n_qu @ hu[np.ix_(q_rows_u, uc)]) % P,
            "down  Q d^c H_d": (n_qd @ hd[np.ix_(q_rows_d, d_cols)] @ n_dc.T) % P,
            "lepton L e^c H_d": (n_l @ hd[np.ix_(l_rows, e_rows)] @ n_ec.T) % P,
        }
        for nm, mat in mats.items():
            r = rank_mod(mat) if mat.size else 0
            if nm not in out or r > out[nm][1]:
                out[nm] = (mat.shape, r)
    return out


def light_quark_content(model, on, degs, seed=SEEDS[0]):
    """Which trifundamental the three light quark doublets live in: rank of the T3-Tb and of the
    T1-Tb mass blocks, and whether the light combination has T3 / T1 components."""
    cp = model.comp
    coef = coefficients(model, seed)
    vev = model.vevs(on, np.random.default_rng(1000 + seed))
    h0 = model.hessian(vev, coef, degs)
    rows = {x: [cp(x, c=0, w=0, f=g) for g in range(3)] for x in ("T3", "T1")}
    cols = [cp("Tb", c=0, w=0, f=g) for g in range(3)]
    r3, r1 = (rank_mod(h0[np.ix_(rows[x], cols)]) for x in ("T3", "T1"))
    null = null_right(h0[np.ix_(rows["T3"] + rows["T1"], cols)].T)
    return r3, r1, bool(null[:, :3].any()), bool(null[:, 3:].any()), null.shape[0]


# ------------------------------------------------------------------ report

def _leftover(model, r):
    """Massless Standard Model states implied by the ranks {block: rank}."""
    q, d, ld, e = (r[k] for k in ("Q (3,2,1/6)", "D (3,1,-1/3)", "L (1,2,-1/2)", "E (1,1,1)"))
    return (f"Q {6 - q} + Qbar {3 - q} | D {6 - d} + d^c {9 - d} | u^c 3 | "
            f"(1,2,-1/2) {8 - ld} + (1,2,+1/2) {5 - ld} | e^c {5 - e} + (1,1,-1) {2 - e} | "
            f"octets {2 - r['octet (8,1,0)']} | weak triplets {2 - r['triplet (1,3,0)']}")


def rank_table(model, on, degs, title):
    cum = [tuple(degs[:i + 1]) for i in range(len(degs))]
    # ranks() accumulates the Hessian over the list, so pass single degrees
    r = ranks(model, on, list(degs), check=True)
    bl = model.blocks()
    print(f"\n{title}")
    print(f"  {'block':18s} {'size':>6s}  " + "  ".join(f"deg<={c[-1]}" for c in cum))
    for k, v in r.items():
        size = f"{len(bl[k][0])}x{len(bl[k][1])}"
        print(f"  {k:18s} {size:>6s}  " + "  ".join(f"{x:6d}" for x in v))
    for i, c in enumerate(cum):
        print(f"  left at deg<={c[-1]}: " + _leftover(model, {k: v[i] for k, v in r.items()}))
    return {k: v[-1] for k, v in r.items()}


def minimal_fields(model, on, target, degs):
    """Greedy: drop single vev fields while the ranks stay equal to ``target`` (one seed in the
    search; a rank at a random point is a lower bound, so the result is a valid sufficient set)."""
    keep = list(on)
    for nm in list(on):
        trial = [x for x in keep if x != nm]
        r = ranks(model, trial, [tuple(degs)], seeds=SEEDS[:1])
        if all(r[k][0] == target[k] for k in target):
            keep = trial
    return keep


def term_signature(model, term, role):
    return tuple(sorted(role.get(model.fs[i].name, model.fs[i].name.split("_")[0])
                        for i in term.slots))


def main(argv):
    tables = m.load()
    t = tables[CANON]
    max_deg = 6 if "--deg6" in argv else 5
    degs = list(range(3, max_deg + 1))
    model = Model(t, t["witnesses"][0], max_deg=max_deg)
    k = model.kinds()
    cats = model.vev_categories()
    print(f"shift {CANON}, witness 0: colour = factor {model.c}, weak = factor {model.w}, "
          f"family = factor {model.f}")
    print("\n[1] allowed superpotential monomials (abelian charge + point group + H-momentum)")
    print("  deg  charge/PG/H multisets  with su(3)^3 invariant  nonvanishing  contractions "
          "(nonvanishing)")
    for n, c in model.counts.items():
        print(f"  {n:3d}  {c[0]:21d}  {c[1]:22d}  {c[2]:12d}  {c[3]:6d} ({c[4]})")

    print("\n[2] vev categories (colourless, SU(2) singlet, Y = 0):")
    for c, v in cats.items():
        print(f"  {c:4s} {len(v):2d}  {' '.join(v)}")
    all_on = [n for v in cats.values() for n in v]
    flat_on = [n for c, v in cats.items() if c != "W3" for n in v]
    rank_table(model, all_on, degs, "[3A] ranks, ALL vev fields on (W3 included: NOT D-flat, "
                                    "see [4])")
    rank_table(model, flat_on, degs, "[3B] ranks, D-flat-compatible vev fields only (no W3)")

    d5 = tuple(d for d in degs if d <= 5)
    print("\n[3C] which vev categories matter (ranks at deg<=5: Q D L E octet triplet)")
    for c in cats:
        on = [n for x, v in cats.items() if x != c for n in v]
        r = ranks(model, on, [d5], seeds=SEEDS[:2])
        print(f"  all but {c:4s}: " + " ".join(str(v[0]) for v in r.values()))
    ra5 = {kk: v[0] for kk, v in ranks(model, all_on, [d5]).items()}
    mini = minimal_fields(model, all_on, ra5, d5)
    rm = ranks(model, mini, [d5])
    print(f"  one minimal sufficient set for the [3A] ranks ({len(mini)} fields): "
          + " ".join(mini))
    print("  its ranks (3 seeds): " + " ".join(str(v[0]) for v in rm.values()))

    print("\n[4] D-flatness, necessary Cartan conditions (exact rational arithmetic)")
    var = dflat_variables(model)
    sup, sol, ok = dflat_support(var)
    excl = [v[0] for v in var if v[0] not in sup]
    print(f"  variables {len(var)}; can be nonzero {len(sup)}; exact positive solution on the "
          f"whole support verified: {ok}")
    print(f"  excluded: {' '.join(excl)}")
    supa, _, oka = dflat_support(var, rows=range(12))
    print(f"  abelian rows only: excluded {' '.join(v[0] for v in var if v[0] not in supa)} "
          f"(verified {oka})")
    yv = [(v[0], v[1], m.dot(tuple(v[2][:12]), model.y)) for v in var]
    cert = (all(y == 0 for _, c, y in yv if c != "W3")
            and all(y == Fr(-1, 3) for _, c, y in yv if c == "W3"))
    print(f"  exact certificate: q.y = 0 on every vev variable except W3, where q.y = -1/3: "
          f"{cert}  => D_(q.y) = -(1/3) sum |W3|^2 cannot vanish")
    print("  sample exact solution (|vev|^2): "
          + ", ".join(f"{a}={b}" for a, b in list(sol.items())[:12]) + ", ...")

    print("\n[5] F-flatness is NOT checked. Lowest-order terms that can obstruct it")
    vevset = set(flat_on)
    for n in degs[:3]:
        pure = [tm for tm in model.terms[n]
                if all(model.fs[i].name in vevset for i in tm.slots)]
        one = [tm for tm in model.terms[n]
               if sum(model.fs[i].name not in vevset for i in tm.slots) == 1]
        print(f"  deg {n}: {len(pure)} terms made of vev fields only, {len(one)} with exactly "
              f"one other field")
        if n == 3:
            print("    " + "; ".join(sorted({".".join(model.fs[i].name for i in tm.slots)
                                             for tm in pure})))

    print("\n[6] light families")
    base = [n for c in ("F", "W3", "U2s", "S3q", "U1s") for n in cats[c]]
    for nm, extra in (("S3n on, M/Aw/Af off", cats["S3n"]), ("M on, S3n/Aw/Af off", cats["M"]),
                      ("all vev fields", [n for n in all_on if n not in base])):
        for dd in ((3,), (3, 4), d5):
            r3, r1, in3, in1, nl = light_quark_content(model, base + extra, dd)
            print(f"  {nm:22s} deg<={dd[-1]}: rank(T3-Tb) {r3}, rank(T1-Tb) {r1}; {nl} light Q "
                  f"with T3 part: {in3}, T1 part: {in1}")
    role = {n: c for c, v in k.items() for n in v}
    for n in degs[:3]:
        cnt = Counter(term_signature(model, tm, role) for tm in model.terms[n]
                      if any(model.fs[i].name in ("T3", "T1") for i in tm.slots)
                      and sum(model.fs[i].name[0] == "X" for i in tm.slots) == 3
                      and not any(model.fs[i].name == "Tb" for i in tm.slots))
        print(f"  deg {n} Yukawa-type terms T.C.W.F(.X): "
              + "; ".join(f"{'.'.join(s)} x{c}" for s, c in sorted(cnt.items())))
    print("  Yukawa ranks of the light states, ONE Higgs direction (shape of light block, rank)")
    for nm, on in (("all vevs [3A]", all_on), ("no W3  [3B]", flat_on)):
        for dd in ((3, 4), d5):
            for hg in ("single", "theta1", "adjoint"):
                yr = yukawa_ranks(model, on, dd, hg, seeds=SEEDS[:2])
                print(f"  {nm} deg<={dd[-1]} Higgs={hg:7s}: "
                      + "; ".join(f"{a.split()[0]} {s[0]}x{s[1]} rank {r}"
                                  for a, (s, r) in yr.items()))

    print("\n[7] baryon/lepton-number violating terms allowed by the same rules "
          "(fields beyond those shown are vev fields of [3B])")
    for n in degs[:3]:
        cnt = Counter()
        for tm in model.terms[n]:
            rest = [role.get(model.fs[i].name, model.fs[i].name) for i in tm.slots
                    if model.fs[i].name not in vevset or role.get(model.fs[i].name) == "W3"]
            key = tuple(sorted(rest))
            if key in (("C_d", "C_d", "C_u"), ("W_d", "W_d", "W_u"), ("C_d", "T3", "W_d"),
                       ("C_d", "T1", "W_d"), ("C_u", "T3", "W_u"), ("C_u", "T1", "W_u")):
                cnt[key] += 1
        print(f"  deg {n}: " + "; ".join(f"{'.'.join(s)} x{c}" for s, c in sorted(cnt.items())))

    print("\n[8] all 18 witnesses of the canonical shift, ranks at deg<=5 "
          "(Q D L E octet triplet)")
    sweep(t, model, d5)
    if "--all-shifts" in argv:
        for key, tt in tables.items():
            if key != CANON:
                print(f"\n[9] shift {key}")
                sweep(tt, Model(tt, tt["witnesses"][0], max_deg=5), d5)


def sweep(t, first, degs):
    res_a, res_b = Counter(), Counter()
    for wit in t["witnesses"]:
        mod = Model(t, wit, shared=first)
        cats = mod.vev_categories()
        all_on = [n for v in cats.values() for n in v]
        flat_on = [n for c, v in cats.items() if c != "W3" for n in v]
        ra = ranks(mod, all_on, [tuple(degs)], seeds=SEEDS[:2])
        rb = ranks(mod, flat_on, [tuple(degs)], seeds=SEEDS[:2])
        res_a[tuple(v[0] for v in ra.values())] += 1
        res_b[tuple(v[0] for v in rb.values())] += 1
    print(f"  all vevs : {dict(res_a)}")
    print(f"  no W3    : {dict(res_b)}")


if __name__ == "__main__":
    main(sys.argv[1:])
