# ruff: noqa: E501
r"""Five tests in a fixed order for the three-family a2cubed models (task a2cubed-rank).

1 content; 2 cubic up matrix over all H_u directions; 3 exact D-flat point with the Fayet-
Iliopoulos term;
4 mass terms pair x (vevs)^k, k <= 4, with random hidden-invariant coefficients, and a set of vevs
that keeps the
H_u of the top coupling massless; 5 one-loop forces, copy by copy. Rules: a2cubed_rank_fields.py.
Vevs: one component of each multiplet, so no off-diagonal D-term exists. The unbroken algebra is
then the Cartan
directions orthogonal to the vevs plus the roots that act trivially on all of them (different
roots move a weight
vector to different weights, so no combination can cancel).
Run: python FILE DEFINITIONS.json OUT.jsonl a2cubed_thresholds_scan.json ROW:TORSION[:ORDER] ...
"""

import itertools
import json
import sys
import time
from array import array
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from math import log, pi, sqrt

import a2cubed_check_engine as en
import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import numpy as np
import sm_exchange as sx
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize

NAME = {
    (0, 1, 1, 1): "Q",
    (1, 0, 0, -4): "u",
    (1, 0, 0, 2): "d",
    (0, 0, 1, -3): "L",
    (0, 0, 0, 6): "e",
    (1, 1, 0, 0): "8",
    (0, 0, 2, 0): "W",
}
ONE = (0, 0, 0, 0)


NO_THRESHOLD = np.zeros(3)


def bar(t):
    return (t[1], t[0], t[2], -t[3])


def name(t):
    return NAME.get(t, str(t))


# -------------------------------------------------------------- hidden invariants
class Tensors:
    """Random invariant tensors of the hidden groups, one for each set of multiplets."""

    def __init__(self, f, seed=0):
        self.f, self.rng, self.ker, self.val = f, np.random.default_rng(seed), {}, {}

    def kernel(self, k, labs):
        """Invariants of factor k in the product of the irreps labs: columns over the product basis."""
        if (k, labs) not in self.ker:
            fac = self.f.factors[k]
            reps = [fac.irrep(x) for x in labs]
            dims = [len(w) for w, _ in reps]
            idx = [
                c
                for c in itertools.product(*map(range, dims))
                if not np.any(sum(np.array(reps[i][0][j][0]) for i, j in enumerate(c)))
            ]
            if not idx:
                self.ker[k, labs] = idx, np.zeros((0, 0))
                return self.ker[k, labs]
            rows = []
            for s in range(fac.rank):
                im, m = {}, defaultdict(float)
                for c, t in enumerate(idx):
                    for i, j in enumerate(t):
                        for a in np.flatnonzero(reps[i][1][s][:, j]):
                            u = (*t[:i], int(a), *t[i + 1 :])
                            m[im.setdefault(u, len(im)), c] += reps[i][1][s][a, j]
                x = np.zeros((max(1, len(im)), len(idx)))
                for (a, b), v in m.items():
                    x[a, b] = v
                rows.append(x)
            _, sv, vh = np.linalg.svd(np.vstack(rows))
            self.ker[k, labs] = idx, vh[int((sv > 1e-9).sum()) :].T
        return self.ker[k, labs]

    def __call__(self, ids, comps):
        """Coefficient of the components `comps` (product indices) of the multiplets ids, or 0."""
        if ids not in self.val:
            ms = [self.f.mult[i] for i in ids]
            parts = [
                self.kernel(k, tuple(m["hid"][k] for m in ms)) for k in range(len(self.f.factors))
            ]
            if any(p[1].shape[1] == 0 for p in parts):
                self.val[ids] = None
            else:
                dims = [p[1].shape[1] for p in parts]
                c = self.rng.normal(size=dims) + 1j * self.rng.normal(size=dims)
                if all(d == 1 for d in dims):
                    c = np.full(
                        dims, np.exp(2j * pi * self.rng.random()) * 3 ** self.rng.uniform(-1, 1)
                    )
                self.val[ids] = [({t: i for i, t in enumerate(p[0])}, p[1]) for p in parts], c
        got = self.val[ids]
        if got is None:
            return 0.0
        types = [self.f.mult[i]["types"][c] for i, c in zip(ids, comps, strict=True)]
        if sx.matters([tuple(t[:3]) for t in types]):
            return self.exchanged(got, ids, comps, types)
        if len(set(ids)) < len(ids):  # equal multiplets commute: sum over their orders
            z, n = 0.0, 0
            same = [[j for j, i in enumerate(ids) if i == k] for k in dict.fromkeys(ids)]
            for p in itertools.product(*(itertools.permutations(g) for g in same)):
                c = list(comps)
                for g, h in zip(same, p, strict=True):
                    for j, k in zip(g, h, strict=True):
                        c[j] = comps[k]
                z, n = z + self.one(got, ids, c), n + 1
            return z / n if abs(z) > 1e-9 * n else 0.0
        return self.one(got, ids, comps)

    def exchanged(self, got, ids, comps, types):
        """Two legs with the same colour and weak labels: the orders of equal multiplets move these indices too (sm_exchange.py). The callers sort the fields by
        multiplet, so the order of reference of the legs is that of their types (H before L), then the given one. Several Standard Model invariants: a fixed random
        combination, enough to see whether the term exists."""
        leg = [k for k, t in enumerate(types) if sx.charged(t)]
        ref = sorted(leg, key=lambda k: tuple(-x for x in types[k]))
        lab = tuple(tuple(int(x) for x in types[k][:3]) for k in ref)
        same = [[j for j, i in enumerate(ids) if i == k] for k in dict.fromkeys(ids)]
        z, n = 0.0, 0
        for p in itertools.product(*(itertools.permutations(g) for g in same)):
            at = list(range(len(ids)))  # slot j holds the field at[j]
            for g, h in zip(same, p, strict=True):
                for j, k in zip(g, h, strict=True):
                    at[j] = k
            r = sx.rho(lab, tuple(ref.index(k) for k in at if k in leg))
            if not r.size:
                return 0.0
            if r.size > 1:
                u, w = np.random.default_rng(len(r)).normal(size=(2, len(r)))
                r = u @ r @ w
            z, n = z + float(np.squeeze(r)) * self.one(got, ids, [comps[k] for k in at]), n + 1
        return z / n if abs(z) > 1e-9 * n else 0.0

    def one(self, got, ids, comps):
        parts, c = got
        lab = [self.f.split(i, k) for i, k in zip(ids, comps, strict=True)]
        for n, (at, ker) in enumerate(parts):
            j = at.get(tuple(x[n] for x in lab))
            if j is None:
                return 0.0
            c = np.tensordot(ker[j], c, (0, 0))
        return complex(c)


def split(f, i, c):
    """Product index c of multiplet i as one index for each factor."""
    dims = [len(fac.irrep(x)[0]) for fac, x in zip(f.factors, f.mult[i]["hid"], strict=True)]
    return tuple(int(x) for x in np.unravel_index(c, dims)) if dims else ()


rf.Fields.split = split


# -------------------------------------------------------------- the model
class Study:
    def __init__(self, f, seed=0):
        self.f, self.ten = f, Tensors(f, seed)
        self.by = defaultdict(list)
        for m in f.mult:
            for c, t in enumerate(m["types"]):
                self.by[t].append((m["id"], c))
        self.basis = np.round(6 * f.lat.I).astype(int).astype(object)
        self.gram = f.spec.gram
        self.trace = f.t @ self.gram @ self.basis.T
        self.h = np.random.default_rng(11).integers(-(2**40), 2**40, 22)
        n = len(f.mult)
        self.G = np.array([m["g"] for m in f.mult])
        self.RB = np.array([m["rB"] for m in f.mult])
        self.PR = np.array([m["PR"] for m in f.mult])
        assert n == len(self.G)
        off = 40
        self.off = off
        self.ev = np.zeros((2 * off, 8), bool)
        for a, k in rf.EVEN:
            self.ev[a + off, k] = True
        self.eaten = self.vector_types()
        self.fu = np.zeros((2 * off, 2 * off, 8), bool)
        for a, b, k in rf.FULL:
            self.fu[a + off, b + off, k] = True

    def vector_types(self):
        """{type: number of pairs} of the extra gauge bosons with Standard Model charge. The breaking gives them a mass
        and each pair eats a chiral pair of its own type; only one of the two conjugate types is listed."""
        f, c = self.f, Counter()
        lat, (a, b, w, _) = f.lat, f.fr
        own = {tuple((e * v).tolist()) for v in (*f.sm, f.sm[0] + f.sm[1]) for e in (1, -1)}
        for r in f.roots:
            q = r / en.U
            lab = [round(float(2 * lat.ip(q, v) / lat.ip(v, v))) for v in (a, b, w)]
            t = (*lab, round(6 * float(lat.ip(q, f.y))))
            if min(lab) < 0 or not any(t) or tuple(r.tolist()) in own:
                continue
            t = bar(t) if f.flip else t
            if t in NAME or (bar(t) not in NAME and t >= bar(t)):
                c[t] += 1
        return c

    def comps(self, t):
        return self.by.get(t, [])

    # ---------------------------------------------------------- 1
    def content(self):
        c, out = self.f.content(), {}
        for t in list(c):
            if t == ONE or (
                t != bar(t)
                and (t < bar(t) if t not in NAME and bar(t) not in NAME else t not in NAME)
            ):
                continue
            if t == bar(t):
                out[name(t)] = c[t]
            else:
                a, b = c[t], c[bar(t)]
                fam = 3 if t in NAME else 0
                assert a - b == fam, (t, a, b)
                n = b - (t == (0, 0, 1, -3))
                if n:
                    out[name(t)] = n
        out["singlets"] = c[ONE]
        return out

    # ---------------------------------------------------------- 2
    def triples(self, A, B, C):
        """{(a, b, c): coefficient} cubic couplings among component lists, all rules."""
        f, out = self.f, {}
        tab = defaultdict(list)
        for i, c in C:
            tab[tuple(f.mult[i]["perp"][c].tolist())].append((i, c))
        ok = {}
        for (i, a), (j, b) in itertools.product(A, B):
            s = f.mult[i]["perp"][a] + f.mult[j]["perp"][b]
            for k, c in tab.get(tuple((-s).tolist()), ()):
                t = (i, j, k)
                if t not in ok:
                    ok[t] = f.rule_srp(t)
                if not ok[t] or not self.sm_n(t, (a, b, c)):
                    continue
                o = tuple(sorted(range(3), key=lambda n: t[n]))
                z = self.ten(tuple(t[n] for n in o), tuple((a, b, c)[n] for n in o))
                if z:
                    out[(i, a), (j, b), (k, c)] = z
        return out

    def sm_n(self, ids, comps):
        """Rule N on some choice of Standard Model components of zero total weight."""
        f = self.f
        if any(f.mult[i]["g"][0] % 2 for i in ids):
            return True
        full = []
        for i, c in zip(ids, comps, strict=True):
            m = f.mult[i]
            full.append(
                [m["high"][c] - x * f.sm[0] - y * f.sm[1] - z * f.sm[2] for x, y, z in m["smw"]]
            )
        for q in itertools.product(*full):
            if not np.any(sum(q)) and f.rule_n(ids, q):
                return True
        return False

    def up(self):
        Q, u, H = self.comps((0, 1, 1, 1)), self.comps((1, 0, 0, -4)), self.comps((0, 0, 1, 3))
        tr = self.triples(Q, u, H)
        self.Q, self.u, self.H = Q, u, H
        Y = np.zeros((len(H), len(Q), len(u)), complex)
        for (q, v, h), z in tr.items():
            Y[H.index(h), Q.index(q), u.index(v)] = z
        self.Y = Y
        rk = [int(np.linalg.matrix_rank(y, tol=1e-9)) if y.any() else 0 for y in Y]
        out = {
            "Q, u, H_u": [len(Q), len(u), len(H)],
            "couplings": len(tr),
            "H_u by rank": dict(sorted(Counter(rk).items())),
        }
        act = [i for i, r in enumerate(rk) if r]
        out["least rank on a basis direction"] = min((rk[i] for i in act), default=0)
        best = 1.0
        if act and out["least rank on a basis direction"] > 1:  # whole space of directions
            y = Y[act]
            rng = np.random.default_rng(5)

            def cost(c):
                z = c[: len(act)] + 1j * c[len(act) :]
                s = np.linalg.svd(np.tensordot(z, y, (0, 0)), compute_uv=False)
                return (s[1:] ** 2).sum() / (s**2).sum()

            for _ in range(12):
                r = minimize(
                    cost, rng.normal(size=2 * len(act)), method="BFGS", options={"gtol": 1e-12}
                )
                best = min(best, r.fun)
            out["least (rest / total) over all directions"] = float(f"{best:.1e}")
        self.top = [i for i, r in enumerate(rk) if r == 1]
        out["one heavy family"] = bool(self.top) or best < 1e-8
        if act and not self.top and best >= 1e-8 and (len(Q) > 3 or len(u) > 3):
            self.top = act  # decided later with the light combinations
            out["one heavy family"] = None
        return out

    # ---------------------------------------------------------- 3
    def pick(self, rng):
        """One component of each singlet multiplet of the Standard Model (random in hidden multiplets)."""
        f, v = self.f, []
        for i, g in itertools.groupby(self.by[ONE], key=lambda z: z[0]):
            g = [c for _, c in g if f.mult[i]["high"][c].any()]
            if g:
                v.append((i, g[int(rng.integers(len(g)))]))
        self.set_vevs(v)

    def set_vevs(self, v):
        f = self.f
        self.v = v
        self.vi = np.array([i for i, _ in v])
        self.vq = np.array([f.mult[i]["high"][c] for i, c in v])
        self.A = self.vq.astype(object) @ self.gram @ self.basis.T  # integers
        self.Af = self.A.astype(float) / 2592
        self.b = -self.trace.astype(float) / 2592
        r = f.roots[np.abs(f.lat.ip(f.roots, np.array([*f.sm, *np.zeros((0, 22))]))).max(1) < 1e-3]
        rest = [
            x
            for x in f.roots
            if np.abs(f.lat.ip(x, f.sm)).max() > 1e-3
            and np.abs(f.lat.ip(x, self.vq)).max(initial=0) > 1e-3
        ]
        self.never = len(f.roots) - 8 - len(r) - len(rest)  # must be 0: roots that no vev can break
        r = np.array([*r, *rest]).reshape(-1, 22)
        acts = np.zeros((len(r), len(v)), bool)
        for n, (i, c) in enumerate(v):
            have = {tuple(x) for x in f.mult[i]["high"].tolist()}
            for k, a in enumerate(r):
                q = f.mult[i]["high"][c]
                acts[k, n] = (
                    tuple((q + a).tolist()) in have
                    or tuple((q - a).tolist()) in have
                    or bool(abs(f.lat.ip(q, a)) > 1e-3)
                )
        self.acts = acts

    def flat(self, on):
        """Largest D-flat subset of `on` (indices of vevs) and an interior point, or None."""
        on, x = list(on), np.zeros(len(self.v))
        good, tot = set(), 0
        rest = list(on)
        while rest:  # maximise the number of positive entries: x_i >= s_i, 0 <= s_i <= 1
            n, k = len(on), len(rest)
            c = np.r_[np.zeros(n), -np.ones(k)]
            up = np.zeros((k, n + k))
            for j, i in enumerate(rest):
                up[j, on.index(i)], up[j, n + j] = -1, 1
            eq = np.hstack([self.Af[on].T, np.zeros((self.Af.shape[1], k))])
            r = linprog(
                c,
                A_ub=up,
                b_ub=np.zeros(k),
                A_eq=eq,
                b_eq=self.b,
                bounds=[(0, None)] * n + [(0, 1)] * k,
                method="highs",
            )
            if r.status:
                return None
            x[on] += r.x[:n]
            tot += 1
            new = {i for j, i in enumerate(rest) if r.x[n + j] > 1e-7}
            good |= new
            break
        s = sorted(i for i in on if x[i] > 1e-7)
        return s, x[s] / tot

    def left(self, s):
        """(Cartan directions, hidden roots) that survive the vevs s."""
        rk = np.linalg.matrix_rank(self.Af[s], tol=1e-7)
        return self.f.rank - int(rk), int((~self.acts[:, s].any(1)).sum()) + self.never

    def exact(self, s, x):
        """Rational |v|^2 > 0 with zero D-terms, near the numerical point."""
        a = self.Af[s]
        piv, q = [], np.zeros((0, a.shape[1]))
        for i in np.argsort(-x):  # greedy independent columns, large entries first
            w = a[i] - (q.T @ (q @ a[i]) if len(q) else 0)
            if np.linalg.norm(w) > 1e-7:
                piv.append(int(i))
                q = np.vstack([q, w / np.linalg.norm(w)])
        free = [i for i in range(len(s)) if i not in piv]
        for den in (12, 1000, 10**6):
            val = {i: Fr(float(x[i])).limit_denominator(den) for i in free}
            if any(v <= 0 for v in val.values()):
                continue
            rhs = [
                -Fr(int(t)) - sum(val[i] * int(self.A[s[i]][k]) for i in free)
                for k, t in enumerate(self.trace)
            ]
            sol = solve([[Fr(int(self.A[s[i]][k])) for i in piv] for k in range(len(rhs))], rhs)
            if sol is None:
                return None
            val |= dict(zip(piv, sol, strict=True))
            if min(val.values()) > 0:
                y = [val[i] for i in range(len(s))]
                assert all(
                    sum(v * int(self.A[j][k]) for j, v in zip(s, y, strict=True)) == -int(t)
                    for k, t in enumerate(self.trace)
                )
                return y
        return None

    # ---------------------------------------------------------- 4
    def tables(self):
        n = len(self.v)
        with np.errstate(over="ignore"):
            h = self.vq @ self.h
        i, j = np.triu_indices(n)
        self.S = [
            (np.zeros(1, np.int64), np.zeros((1, 0), int)),
            (h, np.arange(n)[:, None]),
            (h[i] + h[j], np.stack([i, j], 1)),
        ]
        self.O = [np.argsort(s, kind="stable") for s, _ in self.S]

    def monomials(self, base, goal, kmax=4, kmin=0):
        """Vev monomials (index tuples) that complete `base` (multiplet ids); goal = minus its charge."""
        with np.errstate(over="ignore"):
            t = int(np.asarray(goal, np.int64) @ self.h)
        out = []
        for k in range(kmin, kmax + 1):
            (sa, ia), (sb, ib), o = self.S[k // 2], self.S[k - k // 2], self.O[k - k // 2]
            lo = np.searchsorted(sb[o], t - sa)
            hi = np.searchsorted(sb[o], t - sa, "right")
            m = hi - lo
            if not m.any():
                continue
            a = np.repeat(np.arange(len(sa)), m)
            b = o[np.arange(len(a)) - np.repeat(np.cumsum(m) - m, m) + np.repeat(lo, m)]
            x = np.unique(np.sort(np.hstack([ia[a], ib[b]]), 1), axis=0)
            out += [tuple(y) for y in x[self.srp(base, x)].tolist()]
        return out

    def srp(self, base, x):
        """Rules S, R, P for base + rows of x, vectorised (same as Fields.rule_srp)."""
        base = list(base)
        ids = self.vi[x] if x.shape[1] else np.zeros((len(x), 0), int)
        g = self.G[base].sum(0) + self.G[ids].sum(1)
        s = -(self.RB[base].sum(0) + self.RB[ids].sum(1)) - 6
        ok = (g[:, 0] % 6 == 0) & (g[:, 1] % 3 == 0) & ~(s % 6).any(1) & (s.min(1) >= 0)
        k = np.clip(s // 6, 0, 7)
        p = self.PR[base].sum(0) + self.PR[ids].sum(1)
        for i in (0, 1):
            t = p[:, 2 * i] + p[:, 2 * i + 1]
            ok &= t % rf.UR == 0
            ok &= self.ev[np.clip(t // rf.UR, -self.off, self.off - 1) + self.off, k[:, i]]
        q = -p[:, 4:]
        ok &= ~(q % rf.UR).any(1)
        q = np.clip(q // rf.UR, -self.off, self.off - 1) + self.off
        return ok & self.fu[q[:, 0], q[:, 1], k[:, 2]]

    def mass_terms(self, kmax=4):
        """{type: (rows, columns, [(row, column, vevs, coefficient)])}, all vevs of self.v."""
        f, self.terms = self.f, {}
        self.tables()
        for t in list(self.by):
            if t == ONE or t not in self.types():
                continue
            R, C, out, z4 = self.comps(t), self.comps(bar(t)), array("h"), array("f")
            pad = len(self.v)
            for (r, (i, a)), (c, (j, b)) in itertools.product(enumerate(R), enumerate(C)):
                if t == bar(t) and (j, b) < (i, a):
                    continue
                qa, qb = f.mult[i]["high"][a], f.mult[j]["low"][b]
                for m in self.monomials((i, j), -(qa + qb), kmax):
                    ids = (i, j, *(self.v[n][0] for n in m))
                    if not f.rule_n(ids, [qa, qb, *(self.vq[n] for n in m)]):
                        continue
                    o = sorted(range(len(ids)), key=lambda n: ids[n])
                    cc = (a, b, *(self.v[n][1] for n in m))
                    z = self.ten(tuple(ids[n] for n in o), tuple(cc[n] for n in o))
                    if z:
                        mm = (*m, *(pad,) * (4 - len(m)), len(m))
                        for x, y in ((r, c), (c, r)) if t == bar(t) and r != c else ((r, c),):
                            out.extend((x, y, *mm))
                            z4.extend((z.real, z.imag))
            # columns: row, column, four vevs (padded with a dummy), number of vevs; compact, to save memory
            self.terms[t] = (
                R,
                C,
                np.array(out, np.int16).reshape(-1, 7),
                np.array(z4, np.float32).view(np.complex64),
            )
        return self.terms

    def types(self):
        return [
            t for t in self.by if t in NAME or (bar(t) not in NAME and t >= bar(t) and t != ONE)
        ]

    def matrices(self, t, s, x):
        """{k: matrix from the terms with k vevs of the set s}."""
        R, C, tm, z = self.terms[t]
        v = np.zeros(len(self.v) + 1)
        v[s] = 0.3 * np.sqrt(x / x.max())
        v[-1] = 1.0
        w = z.astype(complex) * v[tm[:, 2:6]].prod(1)
        out = [np.zeros((len(R), len(C)), complex) for _ in range(5)]
        for k in range(5):
            on = tm[:, 6] == k
            np.add.at(out[k], (tm[on, 0], tm[on, 1]), w[on])
        return out

    def ranks(self, s, x):
        """{type: (number of pairs, cumulative ranks k = 0..4)} and the matrix of the doublets."""
        out, dbl = {}, None
        for t in self.terms:
            tot, rk = 0, []
            for m in self.matrices(t, s, x):
                tot = tot + m
                rk.append(rank(tot))
            out[name(t)] = min(tot.shape), rk
            if t == (0, 0, 1, -3):
                dbl = tot
        return out, dbl

    def light_higgs(self, tries=200, seed=0):
        """Random search of a flat set that keeps one H_u with a rank-1 top coupling massless."""
        rng, best = np.random.default_rng(seed), None
        self.found = []
        t = (0, 0, 1, -3)
        cols = defaultdict(set)
        tops = {self.H[i] for i in self.top}
        for _, c, *m, k in self.terms[t][2].tolist():
            if self.terms[t][1][c] in tops:
                cols[self.terms[t][1][c]].add(frozenset(m[:k]))
        full = self.flat(range(len(self.v)))
        if full is None:
            return None
        hs = [self.H[i] for i in self.top]
        done, stat = set(), Counter()
        eat = {name(t): n for t, n in self.eaten.items()}
        for n in range(tries):
            h = hs[n % len(hs)]
            on, todo = set(full[0]), [m for m in cols[h]]
            if frozenset() in todo:
                stat["mass without vevs"] += 1
                continue
            while True:
                todo = [m for m in todo if m <= on]
                if not todo:
                    break
                cnt = Counter(i for m in todo for i in m)
                k = list(cnt)
                p = np.array([cnt[i] for i in k], float) ** rng.choice([0.5, 1, 2, 4])
                on.discard(k[rng.choice(len(k), p=p / p.sum())])
            r = self.flat(sorted(on))
            if r is None or not r[0]:
                stat["not flat"] += 1
                continue
            s, x = r
            if tuple(s) in done:
                continue
            done.add(tuple(s))
            if self.left(s) != (4, 0):
                stat["larger group left"] += 1
                continue
            rk, _ = self.ranks(s, x)
            stat["flat, only the Standard Model left"] += 1
            colour = other = 0
            for q, (m, z) in rk.items():
                miss = max(0, m - z[-1] - (q == "L") - eat.get(q, 0))
                if q in ("L", "e", "W"):
                    other += miss
                else:
                    colour += miss
            sv = self.light_top(h, s, x) if colour == 0 else [0]
            score = (
                colour,
                sv[0] < 0.3 or (len(sv) > 1 and sv[1] > 1e-6),
                other,
                sum(sum(m - v for v in z) for m, z in rk.values()),
            )
            if score[:2] == (0, False):
                self.found.append((score, h, s, x, rk))
            if best is None or score < best[0]:
                best = score, h, s, x, rk
        self.stat = dict(stat)
        return best

    def orders(self, rk):
        """{type: [k of each extra pair, None = no mass up to 4]}, without a Higgs pair and the eaten pairs."""
        out = {}
        for t in self.terms:
            n, z = rk[name(t)]
            ks = [k for k in range(5) for _ in range(z[k] - (z[k - 1] if k else 0))]
            n -= (t == (0, 0, 1, -3)) + self.eaten[t]
            ks = ks[:n] + [None] * (n - len(ks))
            if ks:
                out[t] = ks
        return out

    def light_top(self, h, s, x):
        """Singular values of the up matrix between light Q and light u, relative to its largest entry."""
        y = self.Y[self.H.index(h)]
        nq = (
            null(sum(self.matrices((0, 1, 1, 1), s, x)))
            if self.terms[0, 1, 1, 1][1]
            else np.eye(len(self.Q))
        )
        nu = (
            null(sum(self.matrices((1, 0, 0, -4), s, x)))
            if self.terms[1, 0, 0, -4][1]
            else np.eye(len(self.u))
        )
        sv = np.linalg.svd(nq.T @ y @ nu, compute_uv=False) / np.abs(y).max()
        return [round(float(v), 4) for v in sv[:3]]

    # ---------------------------------------------------------- down and tau
    def down_tau(self, kmax=3):
        """Lowest number of vevs of Q_top d^c L and of L L e^c (all singlets allowed), and cubic counts."""
        f, out = self.f, {}
        qs = {
            self.Q[i]
            for h in (self.top or range(len(self.H)))
            for i in np.flatnonzero(self.Y[h].any(1))
        }
        D, L, E = self.comps((1, 0, 0, 2)), self.comps((0, 0, 1, -3)), self.comps((0, 0, 0, 6))
        for lab, A, B, C in (("Q_top d L", sorted(qs), D, L), ("L L e", L, L, E)):
            low = None
            for k in range(kmax + 1):
                n = 0
                for a, b, c in itertools.product(A, B, C):
                    if lab == "L L e" and b <= a:
                        continue
                    p = sum(f.mult[i]["perp"][j] for i, j in (a, b, c))
                    ids = (a[0], b[0], c[0])
                    if lab == "L L e" and ids[0] == ids[1] and k == 0 and sx.OLD:
                        continue
                    if (p % 6).any():
                        continue
                    for m in self.monomials(ids, -(p // 6), k, k):
                        full = (*ids, *(self.v[j][0] for j in m))
                        cc = (a[1], b[1], c[1], *(self.v[j][1] for j in m))
                        o = sorted(range(len(full)), key=lambda j: full[j])
                        if self.ten(tuple(full[j] for j in o), tuple(cc[j] for j in o)):
                            n += 1
                    if n and k:
                        break
                if n:
                    low = k
                    break
            out[lab] = {"lowest number of vevs": low, "terms": n if low == 0 else None}
        return out


def solve(m, rhs):
    """Exact solution of an overdetermined consistent system with independent columns."""
    a = [[*r, b] for r, b in zip(m, rhs, strict=True)]
    n, r = len(m[0]), 0
    for c in range(n):
        p = next((i for i in range(r, len(a)) if a[i][c]), None)
        if p is None:
            return None
        a[r], a[p] = a[p], a[r]
        d = a[r][c]
        a[r] = [v / d for v in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c]:
                k = a[i][c]
                a[i] = [v - k * w for v, w in zip(a[i], a[r], strict=True)]
        r += 1
    if any(row[-1] for row in a[r:]):
        return None
    return [a[i][-1] for i in range(n)]


def rank(m, tol=1e-10):
    if not m.size or not m.any():
        return 0
    s = np.linalg.svd(m, compute_uv=False)
    return int((s > tol * s[0]).sum())


def null(m, tol=1e-10):
    """Light combinations of the rows of m."""
    if not m.any():
        return np.eye(len(m))
    u, s, _ = np.linalg.svd(m)
    return u[:, int((s > tol * s[0]).sum()) :].conj()


# -------------------------------------------------------------- 5
MZ = 91.19
INV = np.array([1 / 0.118, 127.95 * 0.2312, 127.95 * 0.7688])
SM = np.array([-7, -19 / 6, 41 / 6])
SUSY = np.array([4.0, 25 / 6, 25 / 6])  # superpartners and second doublet: (-3, 1, 11) - SM
K = np.array([2, 2, 10 / 3])
T3 = {(0, 0): 0, (1, 0): 0.5, (0, 1): 0.5, (1, 1): 3, (2, 0): 2.5, (0, 2): 2.5}
D3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}


def db(t):
    c, w = t[:2], t[2] + 1
    x = np.array([T3[c] * w, D3[c] * w * (w * w - 1) / 12, D3[c] * w * t[3] ** 2 / 36])
    return x if t == bar(t) else 2 * x


def floor(t, strict):
    if t[0] or t[1]:
        return 1e16 if strict or t in ((1, 0, 0, 2), (1, 0, 0, -4)) else 2.5e3
    return 1e3


def miss(cols, thr=NO_THRESHOLD, x0=12.0):
    """Least largest |miss|. cols(Ms) = [(db, lower, upper, coefficient of log 1/eps in a lower bound or
    None)]; a column with lower = "eps" is the common scale itself. Iterates M_s(x)."""
    for _ in range(4):
        ms = 5.27e17 * sqrt(4 * pi / x0)
        c = cols(ms)
        n = len(c)
        a = np.array([v[0] for v in c]).T / 2 / pi
        r = INV - SM * log(ms / MZ) / 2 / pi - thr
        g = np.c_[a, K, -np.ones(3)], np.c_[-a, -K, -np.ones(3)]
        ub, rhs = [*g[0], *g[1]], [*r, *(-r)]
        e = next((i for i, v in enumerate(c) if v[3] == "eps"), None)
        for i, v in enumerate(c):
            if isinstance(v[3], int):
                row = np.zeros(n + 2)
                row[i], row[e] = -1, v[3]
                ub.append(row)
                rhs.append(0)
        s = linprog(
            np.r_[np.zeros(n + 1), 1],
            np.array(ub),
            np.array(rhs),
            bounds=[*((v[1], v[2]) for v in c), (5, 25), (0, None)],
            method="highs",
        )
        if s.status:
            return 99.0, x0, None
        if abs(s.x[n] - x0) < 0.02:
            break
        x0 = float(s.x[n])
    return float(s.x[-1]), x0, [float(ms * np.exp(-v)) for v in s.x[:n]]


def susy(ms):
    return (SUSY, log(ms / 1e4), log(ms / 1e3), None)


def all_free(pairs, strict=False, thr=NO_THRESHOLD, low=None):
    """Every copy free: the same as one free mass for each type (sums of intervals)."""
    low = low or {}

    def cols(ms):
        return [
            susy(ms),
            *(
                (n * db(t), 0, log(ms / low.get(t, floor(t, strict))), None)
                for t, n in pairs.items()
            ),
        ]

    return miss(cols, thr)


def forces(orders, most=12, strict=False, thr=NO_THRESHOLD, goal=0.5, caps=(0, 1, 2)):
    """orders: {type: [k of each copy, None = no mass up to k = 4]}. Least number of copies with a chosen mass,
    by a mixed integer programme on a grid of 1/alpha_st (M_s fixed inside each step of the grid)."""
    copies = [(t, k) for t, ks in orders.items() for k in ks]
    n = len(copies)
    nt = sum(k is not None for _, k in copies)
    best = {}

    def run(x0, cap):
        """Least miss with at most `cap` tuned copies (cap = None: least number with miss <= goal)."""
        ms = 5.27e17 * sqrt(4 * pi / x0)
        r = INV - SM * log(ms / MZ) / 2 / pi - thr
        # variables: susy, eps, x, miss, L_j, b_j
        nv = 4 + 2 * n
        a = np.zeros((3, nv))
        a[:, 0], a[:, 2] = SUSY / 2 / pi, K
        for j, (t, _) in enumerate(copies):
            a[:, 4 + j] = db(t) / 2 / pi
        up = a.copy()
        up[:, 3] = -1
        dn = a.copy()
        dn[:, 3] = 1
        cons = [LinearConstraint(up, -np.inf, r), LinearConstraint(dn, r, np.inf)]
        rows, hi = [], []
        for j, (_, k) in enumerate(copies):
            v = np.zeros(nv)
            if k is None:
                v[4 + j], v[1] = -1, 5
                rows.append(v)
                hi.append(0)
                continue
            for g in (1, -1):
                v = np.zeros(nv)
                v[4 + j], v[1], v[4 + n + j] = g, -g * k, -45
                rows.append(v)
                hi.append(0)
        for j in range(n - 1):  # equal copies in order
            if copies[j] == copies[j + 1]:
                v = np.zeros(nv)
                v[4 + n + j], v[5 + n + j] = -1, 1
                rows.append(v)
                hi.append(0)
        if rows:
            cons.append(LinearConstraint(np.array(rows), -np.inf, hi))
        lo = np.zeros(nv)
        top = np.ones(nv)
        lo[:3] = log(ms / 1e4), log(2), x0 - 0.5
        top[:4] = log(ms / 1e3), log(20), x0 + 0.5, goal if cap is None else 99
        for j, (t, k) in enumerate(copies):
            top[4 + j] = log(ms / floor(t, strict))
            top[4 + n + j] = k is not None
        c = np.zeros(nv)
        if cap is None:
            c[4 + n :] = 1
            c[3] = 1e-3
        else:
            c[3] = 1
            v = np.zeros(nv)
            v[4 + n :] = 1
            cons.append(LinearConstraint(v[None], 0, cap))
        s = milp(
            c,
            constraints=cons,
            integrality=np.r_[np.zeros(4 + n), np.ones(n)],
            bounds=Bounds(lo, top),
            options={"time_limit": 20},
        )
        return (s, ms) if s.x is not None else None

    def show(s, ms, x0):
        m = ms * np.exp(-s.x[4 : 4 + n])
        b = np.round(s.x[4 + n :])
        return {
            "tuned": {
                f"{name(copies[j][0])} (k = {copies[j][1]}) #{j}": f"{m[j]:.1e}"
                for j in range(n)
                if b[j]
            },
            "light": {
                f"{name(copies[j][0])} #{j}": f"{m[j]:.1e}"
                for j in range(n)
                if copies[j][1] is None
            },
            "1/alpha_st": round(float(s.x[2]), 2),
            "susy": f"{ms * np.exp(-s.x[0]):.1e}",
            "eps": round(float(np.exp(-s.x[1])), 3),
            "miss": round(float(s.x[3]), 3),
        }

    grid = np.arange(5.5, 20, 1.0)
    for cap in caps:
        got = [(r[0].x[3], x, r) for x in grid if (r := run(x, cap))]
        if got:
            v, x, r = min(got, key=lambda g: g[0])
            best[f"at most {cap}"] = show(*r, x)
    got = [(round(r[0].x[4 + n :].sum()), r[0].x[3], x, r) for x in grid if (r := run(x, None))]
    if not got:
        return None, best
    v, _, x, r = min(got, key=lambda g: g[:2])
    best["least number"] = show(*r, x) | {
        "windows of 1/alpha_st with that number": [g[2] for g in got if g[0] == v]
    }
    return (v if v <= most else None), best | {"least": v, "copies": nt}


# -------------------------------------------------------------- one model
def study(f, tries=200, picks=3, thr=None):
    st = Study(f)
    out = {
        "model": f.name,
        "hidden": [[fac.rank, fac.level] for fac in f.factors],
        "rank": f.rank,
        "extra vectors": f.extra_vectors,
        "d": f.mod.d,
    }
    c = out["content"] = st.content()
    pairs = {t: c[name(t)] - st.eaten[t] for t in st.types() if name(t) in c}
    out["eaten by the extra vectors"] = {name(t): n for t, n in st.eaten.items()}
    assert min(pairs.values()) >= 0
    p = out["P"] = sum(pairs.values())
    out["pass 1"] = f.extra_vectors == 0 and p <= 26
    r = all_free(pairs)
    out["miss, every copy free"] = [round(r[0], 2), round(r[1], 2)]
    r = all_free(pairs, True)
    out["miss, every copy free, all colour >= 1e16"] = [round(r[0], 2), round(r[1], 2)]
    out["up"] = st.up()
    if out["up"]["least rank on a basis direction"] > 1 and (len(st.Q) > 3 or len(st.u) > 3):
        out["up"]["note"] = "extra Q or u: light combinations not projected"
    out["pass 2"] = out["up"]["one heavy family"]
    best = None
    for n in range(picks if len({i for i, _ in st.by[ONE]}) < len(st.by[ONE]) else 1):
        rng = np.random.default_rng(n)
        st.pick(rng)
        full = st.flat(range(len(st.v)))
        if full is None:
            import a2cubed_check_flat as cf  # brings sympy (30 MB): only when needed

            y = cf.farkas(st.A, st.trace, range(len(st.v)))
            out["D"] = {"flat": False, "Farkas (this choice of components)": y}
            continue
        s, x = full
        ex = st.exact(s, x)
        d = {
            "flat": True,
            "exact": ex is not None,
            "vevs": len(s),
            "of": len(st.v),
            "left (Cartan, roots)": st.left(s),
        }
        if (
            "D" not in out
            or not out["D"]["flat"]
            or tuple(out["D"]["left (Cartan, roots)"]) > d["left (Cartan, roots)"]
        ):
            out["D"] = d
        if n == 0 and st.top:
            st.tables()
            out["down, tau"] = st.down_tau()
        st.mass_terms()
        rk, _ = st.ranks(s, x)
        z = {k: [m, *v] for k, (m, v) in rk.items()}
        full_miss = sum(
            max(0, m - v[-1] - sum(n for t, n in st.eaten.items() if name(t) == k))
            for k, (m, v) in rk.items()
        )
        if "masses, all vevs" not in out or full_miss < out["missing, all vevs"]:
            out["masses, all vevs"], out["missing, all vevs"] = z, full_miss
        if st.top:
            b = st.light_higgs(tries // (picks if n or picks == 1 else 1), n)
            out.setdefault("search", []).append(st.stat)
            if b and (best is None or b[0] < best[0][0]):
                best = b, st.v, st.vq, st.A, st.Af, st.acts, st.terms
    if "D" in out and out["D"]["flat"]:
        out["pass 3"] = out["D"]["exact"] and tuple(out["D"]["left (Cartan, roots)"]) == (4, 0)
    else:
        out["pass 3"] = False
    out["pass 4"] = False
    if best:
        b, st.v, st.vq, st.A, st.Af, st.acts, st.terms = best
        score, h, s, x, rk = b
        ex = st.exact(s, x)
        m = f.mult[h[0]]
        orders = st.orders(rk)
        out["set"] = {
            "colour pairs without mass": score[0],
            "other pairs without mass": score[2],
            "vevs": len(s),
            "exact": ex is not None,
            "H_u": {"sector": m["g"], "id": h[0], "component": h[1]},
            "ranks [pairs, k = 0..4]": {k: [n, *z] for k, (n, z) in rk.items()},
            "light up matrix (relative)": st.light_top(h, s, x),
            "|v|^2": {
                f"{st.v[i][0]}.{st.v[i][1]}": str(v) for i, v in zip(s, ex or [], strict=bool(ex))
            },
        }
        sv = out["set"]["light up matrix (relative)"]
        out["pass 4"] = score[0] == 0 and ex is not None and sv[0] >= 0.3
        if out["pass 2"] is None:
            out["pass 2"] = sv[0] >= 0.3 and sv[1] < 1e-6
        k, res = forces(orders)
        out["forces"] = {"tuned copies": k, "by number": res}
        out["pass 5"] = k is not None and k <= 4
        k, res = forces(orders, strict=True)
        out["forces, all colour >= 1e16"] = {"tuned copies": k, "by number": res}
        if thr is not None:
            k, res = forces(orders, thr=thr)
            out["forces, string thresholds"] = {"tuned copies": k, "by number": res}
    return out, st


def main(defs, out, thresholds, *models):
    with open(thresholds, encoding="utf8") as fo:
        dk = {
            (r["content row"], *r["(order, torsion, lift)"][:2]): r["Delta/k"]
            for r in json.load(fo)
        }
    for m in models:
        row, tor, *o = map(int, m.split(":"))
        t0 = time.time()
        f = rf.load(defs, row, o[0] if o else 0, tor)
        th = dk.get((row, o[0] if o else 0, tor))
        r, _ = study(f, thr=None if th is None else np.array(th[:3]) * K / 4 / pi)
        r["seconds"], r["peak MB"] = round(time.time() - t0, 1), round(cm.memory())
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(r, default=lambda v: v.item()) + "\n")
        s = r.get("set", {})
        print(
            m,
            "hid",
            r["hidden"],
            "P",
            r["P"],
            {k: v for k, v in r["content"].items()},
            "| free",
            r["miss, every copy free"][0],
            "| up",
            r["up"]["couplings"],
            r["up"]["H_u by rank"],
            r.get("down, tau") and [v["lowest number of vevs"] for v in r["down, tau"].values()],
            "| D",
            r["D"].get("left (Cartan, roots)"),
            r["D"].get("vevs"),
            "| all vevs",
            r.get("missing, all vevs"),
            "| light",
            s.get("colour pairs without mass"),
            s.get("other pairs without mass"),
            s.get("vevs"),
            s.get("light up matrix (relative)"),
            "| tuned",
            [
                r.get(k, {}).get("tuned copies")
                for k in ("forces", "forces, all colour >= 1e16", "forces, string thresholds")
            ],
            [
                v["miss"]
                for v in r.get("forces", {}).get("by number", {}).values()
                if isinstance(v, dict)
            ],
            "| pass",
            [int(bool(r.get(f"pass {i}"))) for i in range(1, 6)],
            r["seconds"],
            "s",
            r["peak MB"],
            "MB",
            flush=True,
        )
    assert en.U == 432


if __name__ == "__main__":
    main(*sys.argv[1:])
