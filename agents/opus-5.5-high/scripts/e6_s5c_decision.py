"""Decision on S5c: is there a vacuum with all the extra pairs heavy, a matter parity that the
hidden 3 3bar respects, a top at order 2, two families and only hypercharge left?

`parities`  every Z2 with odd Q, u^c, e^c that lets the D-d^c and H_u-L pairs weigh: vevs it
            allows, their D-flat rank, parity of the hidden 3 3bar. Only the 24 fields E24 (and
            their mirror image) pass all three.
`exact`     all the maximal subsets of E24 without a term of W at ANY order. Loop: maximal subsets
            free of the known monomials (table of 2^24 bits), integer program on each one, add the
            monomial that it finds. It ends when every program is infeasible. Then the pairs that
            each one can make heavy at any order.
`census`    all the 2^24 subsets: no term of W to order 12, top at order 2, generic ranks of the
            pairs (order <= 8) and of the Yukawas (order <= 6), D-flat, F equations of <= order 9.
`Model`     F = D = 0 with numbers for one support. Quartics are exact (R6147); the six couplings
            of each kind of order 5 have equal size, their relative sign KAPPA = +-1 is not known.
`forces`    three forces at two loops on the plane (-0.4x, -x) with the thresholds of R6139, the
            heavy pairs of the vacuum and the gravitino of the hidden SU(3) without flavours.
Fields: 0-51 of `singlets` for the vevs, indices of `fields` for the rest.
`one pair, ...`  the same with W = 0 at every order and one pair D-d^c plus H_u-L left light.
Run: python FILE parities|exact|census|star|forces|"one pair, census"|...|all [--save]  (15 min)
"""

import itertools
import json
import math
import sys
from collections import Counter

import numpy as np
from e6_s5_vacua_extra import roles
from e6_v18_family import low
from e6_v21 import MOD, ROOT, V21, Residual, Table, Vevs, mirror, vector
from scipy.optimize import Bounds, LinearConstraint, least_squares, linprog, milp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

OUT = ROOT / "e6_s5c_decision.json"
T = Table()
S = np.array(T.sing)
INV = {int(x): i for i, x in enumerate(S)}
ROLE = {a: list(dict.fromkeys(b)) for a, b in roles(T, [S[i] for i in V21]).items()}
PART, TURN, _ = mirror(T)
E24 = [3, 5, 6, 7, 8, 9, 10, 11, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 31, 33, 35, 38, 39, 40]
ONE = (3, 5, 7, 8, 9, 11, 21, 24, 26, 28, 29, 31, 35, 40)
STAR = (8, 10, 11, 20, 21, 22, 25, 26, 27, 29, 31, 33, 35, 38, 40)
BIT = {i: 1 << a for a, i in enumerate(E24)}
QE, XI = T.q[S[E24]].astype(float), T.trace / (48 * np.pi**2)
W_VEC = np.array(Residual(T, []).w, float)
HU, HU_BAR, MESON = 104, 107, (4, 138)                  # H_u (both weights) and one 3 3bar
BLOCKS = {"D even": ((20, 22, 61), (66, 69, 72)),
          "D odd": ((134, 150, 152, 174), (49, 52, 55, 80, 88, 91, 171)),
          "H even": ((47, 83, 85), (40, 42, 44, 204)),
          "H odd": ((140, 142, 203, 167), (16, 24, 26, 29, 31, 33, 118))}
HD = BLOCKS["H even"][1]


def subset(b):
    return [i for i in E24 if int(b) & BIT[i]]


def flat(on):
    """Largest set of vevs of ``on`` that a D-flat direction can turn on."""
    on, n = np.asarray(on), len(on)
    if not n:
        return []
    s = linprog(np.r_[np.zeros(n), -np.ones(n), 0], A_ub=np.c_[-np.eye(n), np.eye(n), np.zeros(n)],
                b_ub=np.zeros(n), A_eq=np.c_[T.q[S[on]].T, np.zeros((14, n)), T.trace],
                b_eq=np.zeros(14), bounds=[(0, None)] * n + [(0, 1)] * n + [(1, None)])
    return [] if s.status else on[s.x[n:2 * n] > .5].tolist()


def rank(on):
    return int(np.linalg.matrix_rank(T.q[S[on]])) if len(on) else 0


def parities():
    r = Residual(T, [])
    c = np.array([r.cls(vector(T, i)) for i in range(len(T.q))], int)
    out = {}
    for z in itertools.product(range(2), repeat=len(r.type)):
        p = c @ np.array(z) % 2
        n = {k: Counter(p[ROLE[k]].tolist()) for k in ("D", "d", "H", "L")}
        if (p[ROLE["Q"] + ROLE["u"] + ROLE["e"]] == 1).all() and all(
                n[b][0] == n[a][0] and n[b][1] == n[a][1] + 3 for a, b in (("D", "d"), ("H", "L"))):
            even = np.flatnonzero(p[S] == 0)
            out[tuple(even.tolist())] = [rank(flat(even)), "even" if p[MESON[0]] == p[MESON[1]]
                                         else "odd"]
    return [[list(k), *v] for k, v in sorted(out.items(), key=lambda x: -x[1][0])]


def vanishes(full):
    """The mirror P maps the product to minus itself."""
    full = sorted(full)
    return sorted(int(PART[i]) for i in full) == full and round(
        sum(TURN[i] for i in full) - 1 / 3) % 2 == 1


def minimal(v, off, top, start=0):
    """[(bits of the vevs, order)] of the smallest supports that complete ``off``."""
    out = []
    for d in range(start, top + 1):
        for mon in v.terms(off, d):
            b = 0
            for k in mon:
                b |= BIT[INV[k]]
            if not any(k & b == k for k, _ in out) and not vanishes((*off, *mon)):
                out.append((b, d))
    return out


def above(ms):
    """Table over the 2^24 subsets: contains one of the supports ms."""
    f = np.zeros(1 << 24, bool)
    f[np.array(ms)] = True
    for i in range(24):
        g = f.reshape(-1, 2, 1 << i)
        g[:, 1] |= g[:, 0]
    return f


def monomial(on):
    """(bits, order) of a monomial of W with the fewest fields of ``on``; None at any order."""
    k, eye = len(on), np.eye(len(on))
    a = np.zeros((23, 2 * k + 10))
    a[:, :k] = np.array([vector(T, S[i]) for i in on], float).T
    a[14, k] = a[15, k + 1] = 6
    a[22, k + 9] = 3
    for i, x in enumerate(MOD):
        a[16 + i, k + 2 + i] = -x
    lo, hi = np.zeros(2 * k + 10), np.r_[np.full(k, 200.), np.full(9, 999.), np.ones(k + 1)]
    lo[k + 2:k + 9] = -999
    z = milp(np.r_[np.full(k, .001), np.zeros(10), np.ones(k)], integrality=np.ones(2 * k + 10),
             bounds=Bounds(lo, hi), constraints=[
                 LinearConstraint(a, W_VEC, W_VEC),
                 LinearConstraint(np.c_[eye, np.zeros((k, 10)), -200 * eye], -np.inf, 0)])
    assert z.status in (0, 2), z.message
    if z.x is None:
        return None
    n = np.round(z.x[:k]).astype(int)
    return sum(BIT[i] for i, x in zip(on, n, strict=True) if x), int(n.sum())


def exact():
    known, free = dict(minimal(Vevs(T, S[E24], 6), (), 12, 3)), set()
    while True:
        bad = above(list(known))
        top = ~bad
        for i in range(24):
            top.reshape(-1, 2, 1 << i)[:, 0] &= bad.reshape(-1, 2, 1 << i)[:, 1]
        found = {}
        for b in np.flatnonzero(top).tolist():
            if b not in free and len(found) < 40:
                if z := monomial(subset(b)):
                    found[z[0]] = z[1]
                else:
                    free.add(b)
        if not found:
            break
        known |= found
    sets, out = np.flatnonzero(top).tolist(), Counter()
    assert set(sets) <= free
    for b in sets:
        on = flat(subset(b))
        if (r := rank(on)) < 8:
            out[f"D-flat rank {r}"] += 1
            continue
        top2 = 40 in on and any(i in on for i in (5, 6, 20))
        heavy = [int((maximum_bipartite_matching(csr_matrix(np.array([[
            low((x, y), on) is not None for y in c] for x in a], int))) >= 0).sum())
            for a, c in BLOCKS.values()]
        out[f"rank 8, top at order 2: {top2}, heavy pairs of {'+'.join(map(str, (3, 4, 3, 4)))}: "
            f"{'+'.join(map(str, heavy))}"] += 1
    return {"all": sorted(known), "minimal monomials of W, by order": dict(sorted(Counter(
        known.values()).items())),
            "maximal subsets without W": len(sets), "they give": dict(out)}


def generic(rows, cols, tab, idx, rng):
    a = np.zeros((len(idx), len(rows), len(cols)))
    for (i, x), (j, y) in itertools.product(enumerate(rows), enumerate(cols)):
        for b, _ in tab.get((x, y), ()):
            a[:, i, j] += rng.normal() * (idx & b == b)
    return a


def census(ms=None):
    """With ms (the monomials of ``exact``): no W at any order and one light D-d^c + H_u-L pair."""
    v, rng, steps = Vevs(T, S[E24], 6), np.random.default_rng(1), []
    idx = np.flatnonzero(~above(ms or [b for b, _ in minimal(v, (), 12, 3)]))
    steps.append(["no W at any order" if ms else "no W to order 12", len(idx)])
    idx = idx[(idx & BIT[40] > 0) & (idx & (BIT[5] | BIT[6] | BIT[20]) > 0)]
    steps.append(["top at order 2", len(idx)])
    tab = {(x, y): minimal(v, (x, y), 8) for a, c in BLOCKS.values() for x in a for y in c}
    count = {name: len(a) - bool(ms and "odd" in name) for name, (a, c) in BLOCKS.items()}
    for name, (a, c) in BLOCKS.items():
        idx = idx[np.linalg.matrix_rank(generic(a, c, tab, idx, rng), tol=1e-9) == count[name]]
        steps.append([f"{name} heavy", len(idx)])

    def null(name):
        a, c = BLOCKS[name]
        return np.linalg.svd(generic(a, c, tab, idx, rng))[2][:, count[name]:]
    hd, ranks = null("H even")[:, 0], []
    for rows, name, up in ((ROLE["Q"], "D odd", 0), (ROLE["e"], "H odd", 1)):
        y = sum(hd[:, k, None, None] * generic(rows, BLOCKS[name][1], {
            (a, c): minimal(v, (a, c + up, h), 6) for a in rows for c in BLOCKS[name][1]}, idx, rng)
            for k, h in enumerate(HD))
        ranks.append(np.linalg.matrix_rank(y @ null(name).transpose(0, 2, 1), tol=1e-9))
    ranks = np.array(ranks).T
    keep = (ranks >= 2).all(1)
    steps.append(["two families of down quarks and leptons", int(keep.sum())])
    f = {i: [(sum(BIT[INV[k]] for k in set(mon)), kind) for d in range(1, 10) for mon, kind in
             v.terms((int(S[i]),), d).items() if not vanishes((int(S[i]), *mon))] for i in E24}
    out = []
    for b, r in zip(idx[keep].tolist(), ranks[keep].tolist(), strict=True):
        eq = {i: [m for k, m in f[i] if k & b == k] for i in E24}
        if [1] in eq.values() or rank(on := subset(b)) < 8 or flat(on) != on:
            continue
        lone = sum(m == [2] for m in eq.values())        # a single term that the moduli can kill
        out.append([on, r, [i for i in E24 if eq[i]], low((), on), lone, low(MESON, on)])
    steps.append(["no F equation that needs a vev at zero, D-flat, only hypercharge", len(out)])
    if not ms:
        out = [x for x in out if not x[4]]
        steps.append(["the same with no condition l.z = 0 on the moduli", len(out)])
    return {"steps": steps, "conditions l.z = 0, order of the hidden 3 3bar": {
        str(k): n for k, n in Counter((x[4], x[5]) for x in out).items()},
            "first order of W": dict(Counter(x[3] for x in out)),
            "ranks of down, lepton": {str(k): n for k, n in Counter(
                tuple(x[1]) for x in out).items()},
            "fields whose F is an equation": [list(k) for k in dict.fromkeys(
                tuple(x[2]) for x in out)], "supports": [x[0] for x in out]}


# ------------------------------------------------------------------ one support, with numbers
TRIPLE = {i: (a, b) for a, z in enumerate(((7, 8, 9), (21, 23, 25), (22, 24, 26), (27, 28, 29)))
          for b, i in enumerate(z)}


class Model:
    def __init__(self, on, seed, kappa, line=0.):
        """line: modulus |z| on the line where the quartics 5 11 27 40, 5 11 28 39 and 5 11 29 38
        vanish; there the couplings of order 5 keep equal sizes (assumed: the line goes to itself
        under the permutations of the three)."""
        self.on, self.seed, self.kappa, self.line, self.c = list(on), seed, kappa, line, {}
        self.v = Vevs(T, S[self.on], 5)
        self.at = {int(S[i]): a for a, i in enumerate(self.on)}
        self.quartic = {tuple(sorted(x["fields"])): x for x in json.loads(
            (ROOT / "e6_v21.json").read_text())["quartics"]}

    def coef(self, full, kind):
        """(value at the rational point, slopes in the four moduli) of one monomial."""
        key = tuple(sorted(full))
        if key in self.c:
            return self.c[key]
        rng, v = np.random.default_rng([self.seed, *key]), np.zeros(5, complex)
        name = tuple(sorted(INV.get(i, -1) for i in key))
        turn = rng.normal(size=4) + 1j * rng.normal(size=4)
        turn, size = turn / np.linalg.norm(turn), 1.3**(len(key) - 3)
        if name in self.quartic:
            x = self.quartic[name]
            z = np.array([complex(*y) for y in x["value"]]) / 7.882
            v[:1 if x["kind"] == "J" else 5][-len(z):] = z
        elif len(p := sorted(TRIPLE[i] for i in name if i in TRIPLE)) == 3 and len(
                name) == 5 and name[0] >= 0:
            a, b, c = (x[1] for x in p)
            r = np.random.default_rng([self.seed, *(i for i in name if i not in TRIPLE)])
            odd = (a - b) * (b - c) * (a - c) > 0
            v[0] = size * r.uniform(.6, 1.4) * (self.kappa if odd else 1)
            v[1:] = 0 if self.line else 4 * v[0] * turn
        else:
            x = size * rng.uniform(.6, 1.4) * np.exp(2j * np.pi * rng.random())
            v[0], v[1:] = (x, 2 * x * turn) if kind == 1 else (0, 4 * x * turn)
        self.c[key] = v
        return v

    def terms(self, off, top):
        out = []
        for d in range(top + 1):
            for mon, kind in self.v.terms(off, d).items():
                full, mult = [*off, *mon], 1
                if not vanishes(full):
                    c = self.coef(full, kind)
                    for i in off:
                        mult *= full.count(i)
                        full.remove(i)
                    out.append(([self.at[k] for k in mon], mult * c))
        return out

    @staticmethod
    def value(terms, f, z):
        return sum((c[0] + c[1:] @ z) * f[m].prod() for m, c in terms) if terms else 0j

    def matrix(self, rows, cols, extra=(), top=6):
        return np.array([[self.value(self.terms((x, y, *extra), top), self.f, self.z)
                          for y in cols] for x in rows])

    def solve_line(self, tries=6):
        a = [[complex(*y) for y in self.quartic[k]["value"]] for k in (
            (5, 11, 27, 40), (5, 11, 28, 39), (5, 11, 29, 38))]
        self.z = self.line * np.linalg.svd(np.array(a))[2][3].conj()
        n, q = len(self.on), T.q[S[self.on]].astype(float)
        eq = [e for e in (self.terms((int(S[i]),), 5) for i in E24) if e]

        def res(x):
            f = np.exp(x[:n] + 1j * x[n:])
            r = np.array([self.value(e, f, self.z) for e in eq])
            return np.r_[30 * r.real, 30 * r.imag, (q.T @ abs(f)**2 + XI) / 6]
        for k in range(tries):
            rng = np.random.default_rng([self.seed, k])
            s = least_squares(res, np.r_[np.log(rng.uniform(.05, .2, n)), 2 * np.pi * rng.random(
                n)], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
            self.f = np.exp(s.x[:n] + 1j * s.x[n:])
            if s.cost < 1e-24 and abs(self.f).min() > .01:
                self.independent = None
                return True
        return False

    def solve(self, tries=4, low=.002, high=.16):
        if self.line:
            return self.solve_line()
        n, q = len(self.on), T.q[S[self.on]].astype(float)
        eq = [e for e in (self.terms((int(S[i]),), 5) for i in E24) if e]

        def split(x):
            return x[:n] + 1j * x[n:2 * n], x[2 * n:2 * n + 4] + 1j * x[2 * n + 4:]

        def res(x):
            f, z = split(x)
            r = np.array([self.value(e, f, z) for e in eq])
            return np.r_[30 * r.real, 30 * r.imag, (q.T @ abs(f)**2 + XI) / 6]
        best = None
        for k in range(tries):
            rng = np.random.default_rng([self.seed, k])
            ends = [linprog(-c, A_eq=q.T, b_eq=-XI, bounds=[(low, high)] * n).x
                    for c in rng.exponential(size=(2, n)) * [[1], [-1]]]
            f = np.sqrt(rng.dirichlet([1, 1]) @ ends) * np.exp(2j * np.pi * rng.random(n))
            s = least_squares(res, np.r_[f.real, f.imag, .2 * rng.normal(size=8)], xtol=1e-15,
                              ftol=1e-15, gtol=1e-15, max_nfev=300)
            f, z = split(s.x)
            if s.cost < 1e-24 and abs(f).min() > .01 and (
                    best is None or np.linalg.norm(z) < np.linalg.norm(best[1])):
                best = f, z, s.x
        if best is None:
            return False
        self.f, self.z, x = best
        j = np.array([(res(x + 1e-6 * e) - res(x - 1e-6 * e))[:2 * len(eq)] / 2e-6
                      for e in np.eye(len(x))])
        self.independent = [int(np.linalg.matrix_rank(j, tol=1e-5)), 2 * len(eq)]
        return True


def sv(m):
    return [float(f"{x:.2g}") if x > 1e-12 else 0. for x in np.linalg.svd(m)[1]]


def null(m):
    _, x, v = np.linalg.svd(m)
    return v[int((x > 1e-12).sum()):].conj()


def orders(on):
    """Lowest orders of W at any order for the terms that matter."""
    one = {k: {f"{x} {y}": low((x, y), on) for x in a for y in c} for k, (a, c) in BLOCKS.items()}
    y = T.q @ np.array(T.hyper([S[i] for i in V21])[0], float)
    y = np.round(y / y[ROLE["Q"][0]]).astype(int)
    see, col = ~T.hid.any(1), [tuple(c) for c in T.col.tolist()]
    bar = sorted({col[i] for i in ROLE["u"]} | {c for i, c in enumerate(col) if y[i] == -4
                                                and see[i] and T.t3[i] == 0})

    def pick(q, c, s):
        return [i for i in range(len(y)) if see[i] and y[i] == q and col[i] == c and T.t3[i] == s]
    neg, zero = [tuple(-x for x in c) for c in bar], (0, 0)
    lepton = BLOCKS["H odd"][1]
    qqql = {l_: min((z for x in itertools.product(pick(1, neg[0], 1), pick(1, neg[1], -1), pick(
        1, neg[2], 1)) if (z := low((*x, l_), on)) is not None), default=None) for l_ in lepton}
    uude = min((z for x in itertools.product(pick(-4, bar[0], 0), pick(-4, bar[1], 0), pick(
        2, bar[2], 0), pick(6, zero, 0)) if (z := low(x, on)) is not None), default=None)
    right = [i for i in range(52) if i not in E24]
    return {"W": low((), on), "hidden 3 3bar": low(MESON, on), "pairs": one,
            "H_u with each H_d": {h: low((HU, h), on) for h in HD},
            "up": {f"{a} {b}": low((a, b, HU_BAR), on) for a in ROLE["Q"] for b in ROLE["u"]},
            "QQQL by L": qqql, "uude": uude, "N N": {i: low((int(S[i]),) * 2, on) for i in right},
            "L H_u N": {f"{a} {i}": z for a in lepton for i in right
                        if (z := low((a, HU, int(S[i])), on)) is not None and z < 5},
            "first F": {i: low((int(S[i]),), on) for i in E24}, "group left": Residual(
                T, [int(S[i]) for i in on]).type}


def star(on=STAR, seeds=range(1, 13), line=0.):
    on = list(on)
    out = {"vevs": on, "orders": orders(on), "solutions": []}
    top = Vevs(T, S[on], 9).terms((), 18)
    p = np.array([[m.count(int(S[i])) for i in on] for m in top], int).reshape(-1, len(on))
    for seed, kappa in itertools.product(seeds, (-1, 1)):
        m = Model(on, seed, kappa, line)
        if not m.solve():
            continue
        mass = {k: m.matrix(*x, top=7) for k, x in BLOCKS.items()}
        hd = null(mass["H even"])[0]
        yd, ye = (sum(hd[k] * m.matrix(rows, [c + up for c in BLOCKS[b][1]], [h], top=4)
                      for k, h in enumerate(HD)) @ null(mass[b]).T
                  for rows, b, up in ((ROLE["Q"], "D odd", 0), (ROLE["e"], "H odd", 1)))
        f = abs(m.f)
        out["solutions"].append({
            "seed, kappa": [seed, kappa], "|vevs|": f.round(3).tolist(), "|z|": float(
                np.linalg.norm(m.z)), "F: independent, real equations": m.independent,
            "masses": {k: sv(x) for k, x in mass.items()}, "hidden 3 3bar": abs(m.value(
                m.terms(MESON, 5), m.f, m.z)), "up": sv(m.matrix(ROLE["Q"], ROLE["u"], [HU_BAR],
                                                                 top=4)),
            "down": sv(yd), "lepton": sv(ye), "alpha' |s s'|": float(f[on.index(40)] * max(
                f[on.index(i)] for i in (5, 6, 20) if i in on)),
            "W of order 18, terms of size 1": float(np.sqrt((f**(2 * p)).prod(1).sum()))})
    out["terms of W of order 18"] = len(top)
    return out


# ------------------------------------------------------------------ forces
def forces(sols, pairs=0):
    import e6_high_scale as hs
    import e6_v18_forces as vf
    from scipy.interpolate import CubicSpline
    from scipy.optimize import brentq
    vf.content(pairs)
    a = np.array(json.loads(vf.DATA.read_text())[vf.PLANE])
    table, out = CubicSpline(np.log(a[:, 0]), a[:, 1:]), []
    unit = {"D": np.array([2 / 5, 0, 1]), "H": np.array([3 / 5, 1, 0])}
    for s in sols:
        def run(x, s=s):
            r, g = None, 1.35
            for _ in range(3):                                   # masses in units g_st 1.22e18 GeV
                shift = -sum(unit[k[0]] * math.log(max(5.27 / 12.2 / m, 1.)) for k, z in s[
                    "masses"].items() for m in z if m) / 2 / math.pi
                r = hs.run(math.exp(x), 1.3, shift=shift)
                if r is None:
                    return None
                g = r["g_st"]
            return r | {"g_st": g}

        def gravitino(r, d, s=s):
            lam, inv = vf.lam(r["1/alpha_2"], r["M_s"], d[2], d[3])
            m = s["hidden 3 3bar"] * r["g_st"] * 1.22e18
            return 3 * (lam**8 * m)**(1 / 3) / vf.MP**2, inv
        lo, hi = math.log(1e7), math.log(1e15)
        while hi - lo > 1e-3:
            x = (lo + hi) / 2
            lo, hi = (x, hi) if run(x) is None else (lo, x)
        edge, row = hi, {"seed, kappa": s["seed, kappa"], "lowest m_S": math.exp(hi)}
        rational = np.array([-.1433, -.0952, -.1383 - .89694, -.1383 + .59814])   # R6134
        for name, d in [("rational point", rational)] + [
                (f"A = {x:g}", table(math.log(x))) for x in (22.6, 25., 29.5)]:

            def one(x, d=d):
                return run(x)["d12"] - d[0]
            if one(edge) > 0:
                r = run(brentq(one, edge, math.log(1e16), xtol=1e-3))
                g, inv = gravitino(r, d)
                row[name] = {
                    "m_S": r["m_S"], "g_st": r["g_st"], "alpha_3(M_Z)": 1 / (
                        1 / .118 - r["d32"] + d[1]), "m_3/2": g, "1/alpha_h": inv,
                    "m_3/2 from W of order 18, coefficients of size 1": s[
                        "W of order 18, terms of size 1"] * r["g_st"] * 1.22e18}

            def two(x, d=d):
                r = run(x)
                return math.log(gravitino(r, d)[0]) - x
            if two(edge) > 0:
                r = run(brentq(two, edge, math.log(1e15), xtol=1e-3))
                row[f"{name}, m_S = m_3/2"] = {
                    "m_S": r["m_S"], "g_st": r["g_st"], "miss of 1/alpha_1, 1/alpha_3": [
                        r["d12"] - d[0], r["d32"] - d[1]]}
        out.append(row)
    return out


def main(args):
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    for name, f in (("parities", parities), ("exact", exact), ("census", census), ("star", star),
                    ("forces", lambda: forces(old["star"]["solutions"])),
                    ("one pair, census", lambda: census(old["exact"]["all"])),
                    ("one pair, star", lambda: star(ONE, line=.4)),
                    ("one pair, forces", lambda: forces(old["one pair, star"]["solutions"], 1))):
        if args[0] in (name, "all"):
            old[name] = json.loads(json.dumps(f(), default=float), parse_float=lambda x: float(
                f"{float(x):.4g}"))
            print(name, json.dumps(old[name])[:3000], flush=True)
            if "--save" in args:
                OUT.write_text(json.dumps(old, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
