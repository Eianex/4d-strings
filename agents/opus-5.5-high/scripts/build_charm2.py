# ruff: noqa: E501, E741
"""build-charm2: can three values that give a light up quark of S2 its mass be on together, with D = 0 and F = 0?

Conditions on the set O of fields that are switched on:
  D (Cartan)   sum X_i P_i = -(sum of all P)/12, X_i >= 0
  D (rest)     no two fields of O joined by a root of the gauge group with the same right state
  F            no non-zero coupling with all its fields in O, or all but one (one by one: no cancellation used)
"""

import itertools
import pickle
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import build_ladder as bl
import build_tower as bt
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

G0 = bl.G0


class Case:
    def __init__(self, name="S2"):
        self.s = s = bl.load(name)
        self.F, self.ty = bl.Five(s, 0).prepare(), bt.types(s)
        self.S = bl.neutrals(s)
        self.q, self.u, self.h, t = s.yukawa("u")
        self.top = [i for n, i in enumerate(self.q) if t[n].any()]
        self.low = [i for i in self.q if i not in self.top]
        self.toph = sorted({self.h[k] for _, _, k in zip(*np.nonzero(t), strict=True)})
        v, _ = bl.values(self.F, {4: bl.find(s, self.low, self.u, self.h, self.S)[4], 5: []})
        self.bad = sorted({f[3] for f in v[4]})
        self.K = [i for i in self.S if i not in self.bad]
        self.w = np.random.default_rng(0).normal(size=s.P.shape[1])
        self.G = s.P @ s.P.T

    def closes(self, f):
        s, f = self.s, list(f)
        d = s.H[f].sum(0) - 1
        return d.min() > -1e-6 and np.abs(d - d.round()).max() < 1e-5 and abs(d.sum() - len(f) + 3) < 1e-6 and np.abs(s.P[f].sum(0)).max() < 1e-6

    def rule(self, f):
        return bt.rule([self.ty[i] for i in f], self.G[np.ix_(f, f)])

    def three(self):
        """[(Q, u, h, a, b, c)]: masses of light up quarks with three values of K and a right-moving function that is not zero."""
        K, pw = self.K, self.s.P @ self.w
        two = np.array(list(itertools.combinations_with_replacement(K, 2)))
        two = two[np.argsort(pw[two].sum(1))]
        srt, out = pw[two].sum(1), set()
        for f in itertools.product(self.low, self.u, self.h):
            for a in K:
                need = -pw[list(f)].sum() - pw[a]
                for b in range(np.searchsorted(srt, need - 1e-7), np.searchsorted(srt, need + 1e-7)):
                    out.add((*f, *sorted([a, *two[b].tolist()])))
        return [f for f in sorted(out) if self.closes(f) and not self.rule(list(f)) and bt.nonzero(self.F, list(f))]

    def cubic(self):
        """{pair of neutral fields: [third fields]}."""
        N, out = set(self.S), defaultdict(list)
        for t in self.s.triples:
            if set(t) <= N:
                for a in range(3):
                    out[tuple(sorted(t[b] for b in range(3) if b != a))].append(t[a])
        return out

    def rooted(self):
        s = self.s
        key = {(*bl.key(s.P[i]), int(s.k[i]), *bl.key(s.q[i]), *bl.key(s.H[i])): i for i in self.S}
        out = set()
        for i in self.S:
            for r in s.gauge:
                j = key.get((*bl.key(s.P[i] + r), int(s.k[i]), *bl.key(s.q[i]), *bl.key(s.H[i])))
                if j is not None:
                    out.add(tuple(sorted((i, j))))
        return out


def case():
    p = Path(sys.argv[0]).parents[3] / "local" / "charm2.pkl"
    if p.exists():
        return pickle.loads(p.read_bytes())
    c = Case()
    c.terms3 = c.three()
    p.parent.mkdir(exist_ok=True)
    p.write_bytes(pickle.dumps(c))
    return c


def solve(c, trip, cuts=(), pairs=(), allowed=None, low=.1, limit=40, weight=None, gap=.25):
    """Smallest number of fields on, with one of the triples inside and D = 0. Returns (status, {field: X})."""
    s = c.s
    f = list(allowed or c.K)
    n, m, ix = len(f), len(trip), {x: a for a, x in enumerate(f)}
    M, eps = 12.0, 1e-3
    A, lo, hi = [], [], []

    def add(d, a, b):
        r = np.zeros(2 * n + m)
        for k, v in d.items():
            r[k] += v
        A.append(r)
        lo.append(a)
        hi.append(b)
    rhs = -s.P.sum(0) / 12
    for d in range(s.P.shape[1]):
        add({a: s.P[f[a], d] for a in range(n)}, rhs[d], rhs[d])
    for a in range(n):
        add({a: 1, n + a: -M}, -np.inf, 0)
        add({a: 1, n + a: -eps}, 0, np.inf)
    for t, T in enumerate(trip):
        for x in T:
            add({n + ix[x]: 1, 2 * n + t: -1}, 0, np.inf)
            add({ix[x]: 1, 2 * n + t: -low}, 0, np.inf)
    add({2 * n + t: 1 for t in range(m)}, 1, np.inf)
    for p in pairs:
        if set(p) <= set(f):
            if len(set(p)) == 1:
                add({n + ix[p[0]]: 1}, 0, 0)
            else:
                add({n + ix[p[0]]: 1, n + ix[p[1]]: 1}, 0, 1)
    for C in cuts:
        if set(C) <= set(f):
            add({n + ix[x]: 1 for x in set(C)}, 0, len(set(C)) - 1)
    cost = np.r_[np.zeros(n), np.ones(n), np.zeros(m)] if weight is None else weight(n, m, f)
    r = milp(cost, constraints=LinearConstraint(np.array(A), lo, hi), integrality=np.r_[np.zeros(n), np.ones(n + m)], bounds=Bounds(0, np.r_[np.full(n, M), np.ones(n + m)]), options={"time_limit": limit, "mip_rel_gap": gap})
    if r.x is None:
        return r.status, None
    return r.status, {f[a]: float(r.x[a]) for a in range(n) if r.x[n + a] > .5}


def fterms(c, on, top=9, neutral=None):
    """F conditions of the set on: {number of fields: [(on fields..., j)]} allowed by charges and by the rule; exact zeros removed up to six fields."""
    s = c.s
    h, S = s.P @ c.w, np.array(neutral or c.S)
    out = {}
    for n in range(3, top + 1):
        A = np.array(list(itertools.combinations_with_replacement(sorted(on), n - 1)))
        x = -h[A].sum(1)
        o = np.argsort(h[S])
        lo, hi = np.searchsorted(h[S][o], x - 1e-7), np.searchsorted(h[S][o], x + 1e-7)
        for k in np.flatnonzero(hi > lo):
            for j in S[o[lo[k]:hi[k]]]:
                f = [*A[k].tolist(), int(j)]
                if c.closes(f) and not c.rule(f) and real(c, f):
                    out.setdefault(n, []).append(tuple(f))
    return out


def real(c, f):
    """Is the coupling different from zero? Exact for three to five fields, right-moving function for six, True (not computed) above."""
    n = len(f)
    if n == 3:
        return True
    if n > 6:
        return True
    if n == 6:
        return bt.nonzero(c.F, f)
    for pm in itertools.permutations(f):                                 # copies in a pair: any order with a term gives the same number
        v = (c.F.lam4 if n == 4 else c.F.lam5)(*pm)[0]
        return abs(v) > 1e-6


def entries(c, R, C, on, top=5, H=(None,)):
    """{(r, c, h): [(on fields...)]} terms with up to top values of the set on, not zero as far as computed; only the lowest number of values is kept."""
    s = c.s
    h, out = s.P @ c.w, {}
    base = [tuple(x for x in f if x is not None) for f in itertools.product(R, C, H)]
    x = np.array([-h[list(f)].sum() for f in base])
    o = np.argsort(x)
    for n in range(top + 1):
        A = np.array(list(itertools.combinations_with_replacement(sorted(on), n)), int).reshape(-1, n) if n else np.zeros((1, 0), int)
        y = h[A].sum(1) if n else np.zeros(1)
        lo, hi = np.searchsorted(x[o], y - 1e-7), np.searchsorted(x[o], y + 1e-7)
        for k in np.flatnonzero(hi > lo):
            for b in o[lo[k]:hi[k]]:
                f = [*base[b], *A[k].tolist()]
                if len(f) < 3 or (base[b] in out and len(out[base[b]][0]) < n):
                    continue
                if c.closes(f) and not c.rule(f) and real(c, f):
                    out.setdefault(base[b], []).append(tuple(A[k].tolist()))
    return out


def show(c, on, top=5):
    """Mass matrices of the point: up quarks, Higgs pairs, triplets, by the number of values."""
    s = c.s
    hd = s.yukawa("d")[2]
    up = entries(c, c.q, c.u, on, 4, c.h)
    print("  up:", {k: v[0] for k, v in up.items()})
    mu = entries(c, c.h, hd, on, top)
    print("  Higgs up", len(c.h), "down", len(hd), "masses:", {k: v[0] for k, v in mu.items()})
    return up, mu


def look(*on):
    c = case()
    on = [int(x) for x in on]
    print("F", {k: len(v) for k, v in fterms(c, on, 13).items()})
    print("rank of charges", np.linalg.matrix_rank(c.s.P[on]), "fields", len(on))
    show(c, on)


def bridges(c):
    """{h: [(H_d, values that join it to h, values that join it to a top Higgs)]} with one or two values each."""
    hd = c.s.yukawa("d")[2]
    m = {n: entries(c, c.h, hd, c.S, n) for n in (1, 2)}
    con = defaultdict(set)
    for n in (1, 2):
        for (h, d), v in m[n].items():
            con[h, d] |= {tuple(sorted(set(x))) for x in v}
    out = defaultdict(list)
    for h in sorted({f[2] for f in c.terms3}):
        for d in hd:
            for t in c.toph:
                for a in con.get((h, d), ()):
                    for b in con.get((t, d), ()):
                        out[h].append((d, a, b))
    return out


def label(c, x):
    """Class of a set of fields: right states, charge along the anomaly and all products; the same for sets related by the hidden groups."""
    a = np.round(c.s.P[list(x)] @ c.s.P.sum(0), 2)
    G = np.round(c.G[np.ix_(x, x)], 2) + 0.0
    k = [(c.ty[i], float(a[n]), tuple(sorted(G[n].tolist()))) for n, i in enumerate(x)]
    o = sorted(range(len(x)), key=lambda n: k[n])
    g = [range(len(x))]
    g = [list(v) for _, v in itertools.groupby(o, key=lambda n: k[n])]
    best = min(tuple(G[np.ix_(p, p)].ravel().tolist()) for q in itertools.product(*[itertools.permutations(v) for v in g]) for p in [[i for v in q for i in v]])
    return tuple(k[n] for n in o), best


def targets(c, one=True):
    """One set per class: {class: (H_d, values that join the Higgses, triple, light entries)}; one: a single u column, so one light quark only."""
    bad, out = {*c.cubic(), *c.rooted()}, {}
    ent = defaultdict(set)
    for f in c.terms3:
        ent[f[2], f[3:]].add(f[:2])
    B = bridges(c)
    for h in (314, 120):                                                 # 120, 122, 124, 126 and 128 are one multiplet of a hidden group
        for (g, t), e in ent.items():
            if g != h or (one and len({x[1] for x in e}) > 1):
                continue
            for d, a, b in B[h]:
                x = tuple(sorted({*a, *b, *t}))
                if set(x) <= set(c.K) and not any(p in bad for p in itertools.combinations(x, 2)):
                    out.setdefault((h, label(c, x)), (d, a, b, t, sorted(e), x))
    return out


def classes(one=1):
    c = case()
    T = targets(c, bool(int(one)))
    if __name__ == "__main__" and sys.argv[1] == "classes":
        for n, (k, v) in enumerate(T.items()):
            print(n, k[0], v[:3], v[3], [c.ty[i] for i in v[3]], v[4])
    print(len(T), "classes", Counter((k[0], len(v[5])) for k, v in T.items()))
    return c, T


def quartic(c):
    """Every set of three (or fewer) values of K that switches on an F condition through a non-zero four-field coupling."""
    if hasattr(c, "cut4"):
        return c.cut4
    s, K, S, memo, out = c.s, np.array(c.K), np.array(c.S), {}, set()
    h = s.P @ c.w
    o = np.argsort(h[S])
    A = np.array(list(itertools.combinations_with_replacement(K.tolist(), 3)))
    x = -h[A].sum(1)
    lo, hi = np.searchsorted(h[S][o], x - 1e-7), np.searchsorted(h[S][o], x + 1e-7)
    n = 0
    for k in np.flatnonzero(hi > lo):
        for j in S[o[lo[k]:hi[k]]]:
            f = [*A[k].tolist(), int(j)]
            if not c.closes(f) or c.rule(f):
                continue
            n += 1
            m = tuple(sorted(f)) if any(c.ty[i][0] == "D" for i in f) else label(c, sorted(f))
            if m not in memo:
                memo[m] = real(c, f)
            if memo[m]:
                out.add(tuple(sorted(set(f[:-1]))))
    print("four-field terms among the neutral fields with three in K", n, "exclusion sets", len(out), flush=True)
    c.cut4 = sorted(out)
    (Path(sys.argv[0]).parents[3] / "local" / "charm2.pkl").write_bytes(pickle.dumps(c))
    return c.cut4


def keep_light(c, us, n=2):
    """Sets of up to n values that pair one of these u with an extra partner and make it heavy."""
    ub = c.s.comp(("3", 1, 4), (1, 0), 0)
    out = set()
    for m in range(1, n + 1):
        for u in us:
            for v in entries(c, [u], ub, c.K, m).values():
                out |= {tuple(sorted(set(x))) for x in v}
        if m == 1:
            one = {x[0] for x in out}
    # two-value sets that contain no one-value field
    return sorted(x for x in out if len(x) == 1 or not set(x) & one)


def search(first=0, last=99, secs=100, one=1, tries=12, light=0):
    """One bounded list: every class of (triple + bridge), D = 0 and F = 0 to nine fields."""
    c, T = classes(one)
    q, r, t0 = c.cubic(), c.rooted(), time.time()
    cuts = sorted({*quartic(c), *getattr(c, "more", ())})
    for n, ((h, _), (d, a, b, t, e, x)) in enumerate(T.items()):
        if not int(first) <= n < int(last) or time.time() - t0 > float(secs):
            continue
        print(n, "Higgs", h, "H_d", d, "bridge", a, b, "triple", t, [c.ty[i] for i in t], "entries", e, flush=True)
        extra = keep_light(c, sorted({400, *[i[1] for i in e]}), int(light)) if int(light) else []
        if extra:
            print("    values that would make the charm or top u heavy", len(extra), Counter(map(len, extra)))
        for k in range(int(tries)):
            st, z = solve(c, [x], cuts + extra, [*q, *r], limit=25)
            if z is None:
                print("   ", k, "status", st, "(2 impossible, 1 time)", flush=True)
                break
            fs = fterms(c, z, 6) or fterms(c, z, 9)
            if not fs:
                print("   ", k, "FLAT to nine fields", {i: round(v, 3) for i, v in z.items()}, flush=True)
                show(c, list(z), 4)
                break
            cuts += [tuple(sorted(set(f[:-1]))) for v in fs.values() for f in v]
            print("   ", k, len(z), "on; F left", {m: len(v) for m, v in fs.items()}, flush=True)
            if time.time() - t0 > float(secs):
                break
    c.more = cuts
    (Path(sys.argv[0]).parents[3] / "local" / "charm2.pkl").write_bytes(pickle.dumps(c))


POINT = {24: 1.433, 31: 1.767, 89: .433, 170: 2.767, 189: .1, 208: 1.0, 212: 1.0, 268: .233, 270: 3.2, 341: 4.867, 351: 2.433, 355: 2.433, 393: 1.333, 407: 1.767}


def freedom(on=None):
    """How many sizes X are left free by D = 0, and the range of each one."""
    from scipy.optimize import linprog
    c = case()
    on = sorted(on or POINT)
    P, rhs = c.s.P[on].T, -c.s.P.sum(0) / 12
    k = np.linalg.matrix_rank(P, tol=1e-8)
    print(len(on), "fields on, rank of their charges", k, "of 22 (unbroken U(1)s of colour, weak and Y are 4), free sizes", len(on) - k)
    for n, i in enumerate(on):
        r = []
        for sg in (1, -1):
            e = np.zeros(len(on))
            e[n] = sg
            z = linprog(e, A_eq=P, b_eq=rhs, bounds=(0, None), method="highs-ds")
            r.append(None if z.status == 3 else round(sg * z.fun, 4))
        print("   X of", i, c.ty[i], "from", r[0], "to", "no bound" if r[1] is None else r[1])


def matrices():
    """Up quark sizes at the two ends of the free size: light Higgs = vectors with no mass; numbers N exact for one and two values, by Monte Carlo for three."""
    from scipy.optimize import linprog
    c = case()
    F, on = c.F, sorted(POINT)
    print("F to 14 fields", {k: len(v) for k, v in fterms(c, on, 14).items()})
    hd = c.s.yukawa("d")[2]
    mu = entries(c, c.h, hd, on, 4)
    up = entries(c, c.q, c.u, on, 4, c.h)
    N = {}
    for d in (mu, up):
        for b, v in d.items():
            for a in v:
                f = (*b, *a)
                if len(f) == 3:
                    N[f] = F.lam3(*f)
                elif len(f) == 4:
                    N[f] = F.lam4(*f)[0] / np.pi
                elif len(f) == 5:
                    N[f] = F.lam5(*f)[0] / np.pi**2
                elif len(f) == 6:
                    T = max(((min(bt.margin(t[1] + t[2]) for t in T), -len(T), k, T) for k, pm in enumerate(itertools.permutations(f)) if pm[0] < pm[1] and pm[3] < pm[4] < pm[5] and (T := [t for t in bt.terms(F, list(pm)) if abs(t[0]) > 1e-9])))
                    N[f] = bt.plane_mc(T[3], 200000, 6)[0] / np.pi**3
                print("  ", f, [c.ty[i] for i in f], "N", round(abs(N[f]), 3) if f in N else "not computed")
    P, rhs = c.s.P[on].T, -c.s.P.sum(0) / 12
    e = np.eye(len(on))[on.index(89)]
    ends = [linprog(z * e, A_eq=P, b_eq=rhs, bounds=(0, None), method="highs-ds").x for z in (1, -1)]
    for w in (0, .1, .3, .5, .7, .9, 1):
        X = dict(zip(on, (1 - w) * ends[0] + w * ends[1], strict=True))
        size = {i: G0 * max(x, 0)**.5 / 4 / np.pi for i, x in X.items()}

        def val(f, base, size=size):
            return N.get(f, 0) * np.prod([size[i] for i in f[base:]])
        M = np.zeros((len(c.h), len(hd)), complex)
        for b, v in mu.items():
            M[c.h.index(b[0]), hd.index(b[1])] = sum(val((*b, *a), 2) for a in v)
        Y = np.zeros((len(c.h), len(c.q), len(c.u)), complex)
        for b, v in up.items():
            Y[c.h.index(b[2]), c.q.index(b[0]), c.u.index(b[1])] = sum(val((*b, *a), 3) for a in v)
        U, sv, _ = np.linalg.svd(M)
        L = U[:, (sv > 1e-9).sum():].conj()                              # light up-type Higgs fields
        k = c.h.index(413)
        v = L @ L[k].conj()                                              # the light combination with most of the top's Higgs 413
        part = np.linalg.norm(v)
        v = v / part if part > 1e-9 else v
        y = np.linalg.svd(G0 * np.tensordot(v, Y, 1), compute_uv=False)
        print(f"  X89 = {X[89]:.3f}: light up-type Higgses {L.shape[1]}, weight of 413 {part:.4f}, up singular values", [f"{a:.2e}" for a in y], "sizes S", {i: round(z, 3) for i, z in size.items()} if w in (0, 1) else "")


def ranks(top=5, on=None):
    """Extra pairs: rank of the mass matrices with up to top values (random numbers for the coefficients: an upper bound)."""
    c = case()
    s, on, rng = c.s, sorted(on or POINT), np.random.default_rng(4)
    one = ((1, 0), (-1, 0))
    L = {
        "Q": (s.comp(("3", 2, 1), one[0], 1), s.comp(("3b", 2, -1), one[1], -1)),
        "u": (s.comp(("3b", 1, -4), one[1], 0), s.comp(("3", 1, 4), one[0], 0)),
        "d": (s.comp(("3b", 1, 2), one[1], 0), s.comp(("3", 1, -2), one[0], 0)),
        "L/Hd - Hu": (s.comp(("1", 2, -3), (0, 0), 1), s.comp(("1", 2, 3), (0, 0), -1)),
        "e": (s.comp(("1", 1, 6), (0, 0), 0), s.comp(("1", 1, -6), (0, 0), 0)),
    }
    out = {}
    for nm, (R, C) in L.items():
        for t in range(1, int(top) + 1):
            m = entries(c, R, C, on, t)
            M = np.zeros((len(R), len(C)))
            for (a, b), _ in m.items():
                M[R.index(a), C.index(b)] = rng.normal()
            k = np.linalg.matrix_rank(M)
            if t == int(top):
                print(f"  {nm}: {len(R)} against {len(C)}, rank {k} with up to {t} values, extra pairs left {min(len(R), len(C)) - k}", {x: v[0] for x, v in list(m.items())[:40]} if nm in "Qu" or "H" in nm else "")
        out[nm] = m
    return out


def line(n1=2.8284, n2=2.8047, n3=(61.6, 49.0)):
    """The free size of the point, written with x = X of 189 between 0 and 1/3: top, charm and their ratio."""
    u = G0 / 4 / np.pi
    for x in (1e-4, 3e-4, 1e-3, 3e-3, .01, .011, .03, .1, .2, .3, .33):
        X = {189: x, 208: 1, 212: 1, 268: 1 / 3 - x, 89: 1 / 3 + x, 24: 4 / 3 + x, 341: 14 / 3 + 2 * x}
        S = {i: u * v**.5 for i, v in X.items()}
        a, b, d = S[189], n1 * S[208] * S[268], n2 * S[212] * S[268]
        # one H_d takes the combination a 413 + b 122 + d 120; the light one nearest to 413:
        c = np.hypot(b, d)
        top = G0 * c / np.hypot(a, c)
        ch = G0 * a / np.hypot(a, c) * np.hypot(*n3) * S[24] * S[89] * S[341]
        print(f"  X189 {x:<7} S189/M_P {a:.5f}  top {top:.3f}  charm {ch:.2e}  charm/top {ch / top:.4f}")


def checks():
    c = case()
    s, on = c.s, sorted(POINT)
    _, T = classes(1)
    (_, v) = next(iter(T.items()))
    q, r = c.cubic(), c.rooted()
    cuts = sorted({*quartic(c), *getattr(c, "more", ())})
    for low in (.1, 1e-3):
        st, z = solve(c, [v[5]], cuts, [*q, *r], limit=40, low=low)
        print("one-value bridge", v[:4], "least X", low, "cuts", len(cuts), "status", st, "(2 impossible)", None if z is None else len(z))
    U = s.comp(("3b", 1, -4), (-1, 0), 0)
    D1, D2 = s.comp(("3b", 1, 2), (1, -1), 0), s.comp(("3b", 1, 2), (0, 1), 0)
    for n in (0, 1, 2, 3):
        e = entries(c, U, D1, on, n, D2)
        print("u d d with up to", n, "values:", len(e), list(e.items())[:3])
    a, b, h, _ = s.yukawa("d")
    for n in (0, 1, 2, 3):
        e = entries(c, a, b, on, n, h)
        print("Q d (L or H_d) with up to", n, "values:", len(e), "different third fields", sorted({x[2] for x in e}))


def flat():
    """A bounded list: solutions with one triple on, D = 0, no cubic F; then the higher F conditions, each failure added as a cut."""
    c = case()
    T = sorted({f[3:] for f in c.terms3})
    by = defaultdict(set)
    for f in c.terms3:
        by[f[2]].add(f[3:])
    print("triples per Higgs", {h: len(x) for h, x in by.items()}, "top Higgs", c.toph)
    pr, cuts = [*c.cubic(), *c.rooted()], []
    for n in range(4):
        st, x = solve(c, T, cuts, pr, limit=20)
        if x is None:
            print("none", st)
            break
        fs = fterms(c, x)
        print(n, {i: round(v, 3) for i, v in x.items()}, [c.ty[i] for i in x], "F conditions left", {k: (len(v), v[:3]) for k, v in fs.items()}, flush=True)
        if not fs:
            break
        cuts += [tuple(sorted(set(f[:-1]))) for v in fs.values() for f in v]


def data():
    c = case()
    q, r = c.cubic(), c.rooted()
    T = sorted({f[3:] for f in c.terms3})
    print("heavy rows", c.top, "top Higgs", c.toph, "light rows", c.low, "neutral", len(c.S), "step-two fields", c.bad)
    print("three-value terms not zero", len(c.terms3), "distinct triples", len(T), "fields in them", len({x for t in T for x in t}))
    bad3 = [t for t in T if any(p in q for p in itertools.combinations(t, 2))]
    badr = [t for t in T if any(p in r for p in itertools.combinations(t, 2))]
    print("pairs of neutral fields with a cubic coupling", len(q), "root pairs", len(r), "; triples with a cubic pair", len(bad3), "with a root pair", len(badr))
    good = [t for t in T if t not in set(bad3) and t not in set(badr)]
    print("triples left", len(good), good[:5])
    for nm, tr, pr in (("D only", T, []), ("D + rest of D", T, list(r)), ("D + cubic F", T, [*q, *r])):
        t0 = time.time()
        st, x = solve(c, tr, pairs=pr, limit=30)
        print(nm, "status", st, "(0 done, 1 time, 2 impossible)", None if x is None else {i: round(v, 3) for i, v in x.items()}, round(time.time() - t0, 1), "s", flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
