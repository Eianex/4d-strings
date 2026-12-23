"""S5c: vacua with the exact symmetry sigma, seen from the second family of down quarks and leptons.

`Mirror`     where the mirror P of e6_v21.py lives: the simple factors of the left lattice that its
             reflected direction touches (needs ORB5.pkl).
`Model`      F = D = 0 with ONE random coefficient per monomial of W, tied to its mirror, so that F
             terms, masses and gauge invariance fit together (e6_v21_v18.py drew each derivative
             apart: its rank 24 of the neutral masses is 22).
`Signed`     lowest order of a pair term in the Kahler potential: monomials in v and conj(v) that
             obey every rule except the shift of W. Such a term gives a mass m_3/2 v^n.
`low`        lowest order of a term of W, with no limit on the order (integer program).
`supports`   the 2^28 choices of sigma-even vevs, tested on the patterns of orders <= 5: how many
             D-d^c and H_u-L pairs get mass inside the block of the light down fields, and the
             ranks of the up, down and lepton couplings.
`parity`     orders of the terms with the hidden meson M = 3 3bar, which is odd under matter parity.
Fields: indices 0-51 of `singlets` for the vevs, indices of `fields` for the rest.
Run: python FILE [--save] [ORB5.pkl]        (20 minutes; 12 of them for the supports)
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from e6_s5_vacua_extra import EVEN, roles
from e6_v21 import GOAL, MOD, ROOT, V21, Residual, Table, Vevs, mirror, vector
from e6_v21_v18 import V18
from e6_v21_vacuum import V20, sigma
from scipy.optimize import Bounds, LinearConstraint, least_squares, linprog, milp

T = Table()
S = T.sing
PART, TURN, _ = mirror(T)
PHASE = sigma(T, PART, TURN)[1]
ROLE = {a: list(dict.fromkeys(b)) for a, b in roles(T, [S[i] for i in V21]).items()}
HU, HD, UP = 107, 204, 104
ODD = [i for i in range(52) if i not in EVEN]                           # odd under matter parity
PAIR = {i: (S.index(int(PART[S[i]])), 1 if PHASE.turn(S[i]) == 0 else -1) for i in EVEN
        if PART[S[i]] != S[i]}
UNITS = [i for i in EVEN if i > 2 and (i not in PAIR or PAIR[i][0] > i)]     # sigma-even directions
V12 = (10, 11, 18, 20, 34, 40, 43, 45)
MESON = next((i, j) for i in (4, 5, 12) for j in (138, 143, 144)
             if not (T.hid[i] + T.hid[j]).any())
VEC = np.array([vector(T, i) for i in range(len(T.q))], float)
W_VECTOR = np.array([0] * 14 + [-6, -6] + [int(x) for x in GOAL], float)


def units(vevs):
    return [i for i in UNITS if i in vevs]


class Model:
    def __init__(self, on, seed):
        self.units, self.seed, self.c = list(on), seed, {}
        self.on = sorted(set(on) | {PAIR[i][0] for i in on if i in PAIR})
        self.v = Vevs(T, [S[i] for i in self.on], 3)
        self.pos = {S[i]: a for a, i in enumerate(self.on)}
        self.map = np.zeros((len(self.on), len(on)))
        for a, i in enumerate(self.units):
            self.map[self.on.index(i), a] = 1
            if i in PAIR:
                self.map[self.on.index(PAIR[i][0]), a] = PAIR[i][1]
        self.q = T.q[[S[i] for i in self.on]].astype(float)
        self.xi = T.trace / (48 * np.pi**2)

    def coef(self, off, mon, kind):
        full = tuple(sorted((*off, *mon)))
        key = min(full, tuple(sorted(int(PART[i]) for i in full)))
        if key not in self.c:
            r, v = np.random.default_rng([self.seed, *key]), np.zeros(5, complex)
            x = 1.3**(len(key) - 3) * r.uniform(.6, 1.4) * np.exp(2j * np.pi * r.random())
            if kind == 1:
                v[0] = x
            else:                                     # linear in the four moduli of plane 3
                u = r.normal(size=4) + 1j * r.normal(size=4)
                v[1:] = 4 * x * u / np.linalg.norm(u)
            self.c[key] = v
        mult, left = 1, list(full)
        for i in off:
            mult *= left.count(i)
            left.remove(i)
        turn = round(sum(TURN[i] for i in full) - 1 / 3)
        return self.c[key] * mult * (1 if key == full else (-1)**turn)

    def build(self, offs, top):
        by = {}
        for n, off in enumerate(offs):
            for d in range(top + 1):
                for mon, kind in self.v.terms(off, d).items():
                    by.setdefault(d, []).append((n, [self.pos[i] for i in mon],
                                                 self.coef(off, mon, kind)))
        return len(offs), [(np.array([x[0] for x in y]),
                            np.array([x[1] for x in y], int).reshape(len(y), d),
                            np.array([x[2] for x in y])) for d, y in by.items()]

    @staticmethod
    def value(terms, f, z):
        out = np.zeros(terms[0], complex)
        for n, mon, c in terms[1]:
            np.add.at(out, n, (c @ np.r_[1, z]) * f[mon].prod(1))
        return out

    def matrix(self, *lists, top):
        s = self.build(list(itertools.product(*lists)), top)
        return self.value(s, self.f, self.z).reshape([len(x) for x in lists])

    def solve(self, low=.004, high=.127, tries=4):
        n, best = len(self.units), None
        terms = self.build([(S[i],) for i in EVEN], 5)

        def split(x):
            return self.map @ (x[:n] + 1j * x[n:2 * n]), x[2 * n:2 * n + 4] + 1j * x[2 * n + 4:]

        def res(x):
            f, z = split(x)
            r = self.value(terms, f, z)
            return np.r_[r.real, r.imag, (self.q.T @ abs(f)**2 + self.xi) / 6]
        for k in range(tries):
            rng = np.random.default_rng([self.seed, k])
            ends = [linprog(-c, A_eq=(abs(self.map).T @ self.q).T, b_eq=-self.xi, bounds=[
                (low, high)] * n).x for c in rng.exponential(size=(2, n)) * [[1], [-1]]]
            f = np.sqrt(rng.dirichlet([1, 1]) @ ends) * np.exp(2j * np.pi * rng.random(n))
            s = least_squares(res, np.r_[f.real, f.imag, .15 * rng.normal(size=8)], xtol=1e-15,
                              ftol=1e-15, gtol=1e-15, max_nfev=300)
            if best is None or s.cost < best.cost:
                best = s
            if best.cost < 1e-26:
                break
        self.f, self.z = split(best.x)
        return 2 * best.cost


class Signed:
    """Monomials in v and conj(v) that complete a pair in the Kahler potential."""

    def __init__(self, on, top=4):
        n, f = len(on), [S[i] for i in sorted(on)]
        v = VEC[f].astype(int)
        self.vec, hq, self.half = np.r_[v, -v], np.r_[T.hq[f], -T.hq[f]], []
        for k in range(top + 1):
            c = np.array([x for x in itertools.combinations_with_replacement(range(2 * n), k)
                          if not any(a + n in x for a in x)], np.int16).reshape(-1 if k else 1, k)
            h = hq[c].sum(1) if k else np.zeros(1, np.int64)
            o = np.argsort(h, kind="stable")
            self.half.append((h[o], c[o]))

    def order(self, off, top=8):
        for k in range(top + 1):
            (h1, c1), (h2, c2) = self.half[k // 2], self.half[k - k // 2]
            need = -h1 - T.hq[list(off)].sum()
            lo = np.searchsorted(h2, need, "left")
            num = np.searchsorted(h2, need, "right") - lo
            i = np.repeat(np.arange(len(num)), num)
            j = np.arange(len(i)) - np.repeat(np.cumsum(num) - num, num) + lo[i]
            x = self.vec[c1[i]].sum(1) + self.vec[c2[j]].sum(1) + VEC[list(off)].astype(
                int).sum(0)
            if ((x[:, :14] == 0).all(1) & (x[:, 14:16] % 6 == 0).all(1)
                    & (x[:, 16:22] % MOD[:6] == 0).all(1) & (x[:, 22] % 3 == 0)).any():
                return k
        return None


def low(off, on, cap=60):
    """Lowest number (>= 1) of vevs of a term of W; None if there is none at any order."""
    n, rhs = len(on), W_VECTOR - VEC[list(off)].sum(0)
    a = np.zeros((24, n + 10))
    a[:23, :n], a[14, n], a[15, n + 1], a[22, n + 9] = VEC[[S[i] for i in on]].T, 6, 6, 3
    a[23, :n] = 1
    for i, m in enumerate(MOD):
        a[16 + i, n + 2 + i] = -m
    lb, ub = np.zeros(n + 10), np.full(n + 10, 999.)
    ub[:n], lb[n + 2:n + 9], ub[n + 9] = cap, -999, 1
    z = milp(np.r_[np.ones(n), np.zeros(10)], integrality=np.ones(n + 10), bounds=Bounds(lb, ub),
             constraints=LinearConstraint(a, np.r_[rhs, 1], np.r_[rhs, np.inf]),
             options={"time_limit": 60})
    assert z.status in (0, 2)
    return None if z.x is None else round(z.fun)


# ------------------------------------------------------------------ all the supports
D4, D3 = (20, 22, 61, 174), ((49, 66), (52, 69), (55, 72))
H4, L3 = (47, 83, 85, 167), ((29, 40), (31, 42), (33, 44))


def masks():
    """{matrix: {(row, column): bit masks of the smallest sets of vevs that switch it on}}."""
    v, bit = Vevs(T, sorted({S[i] for i in UNITS} | {S[PAIR[i][0]] for i in UNITS if i in PAIR}),
                  3), {}
    for a, i in enumerate(UNITS):
        bit[S[i]] = 1 << a
        if i in PAIR:
            bit[S[PAIR[i][0]]] = 1 << a

    def table(rows, cols, extra, top):
        out = {}
        for (i, r), (j, c) in itertools.product(enumerate(rows), enumerate(cols)):
            got = []
            for d in range(top + 1):
                for x, y in itertools.product(r, c):
                    for mon in v.terms((x, y, *extra), d):
                        b = 0
                        for k in mon:
                            b |= bit[k]
                        if not any(k & b == k for k in got):
                            got.append(b)
            if got:
                out[i, j] = got
        return out
    one = [(i,) for i in ROLE["D"]]
    assert set(D4) < {i for i, in one}
    lep = [tuple(i + 1 for i in x) for x in L3]                          # the other half of each L
    return {"D": table([(i,) for i in D4], D3, (), 5), "H": table([(i,) for i in H4], L3, (), 5),
            "up": table([(i,) for i in ROLE["Q"]], [(i,) for i in ROLE["u"]], (HU,), 4),
            "down": table([(i,) for i in ROLE["Q"]], D3, (HD,), 4),
            "lepton": table([(i,) for i in ROLE["e"]], lep, (HD,), 4)}


def reach(rows):
    """For every pattern of a rows x 3 matrix, the sets of columns that a matching can cover."""
    p = np.arange(1 << 3 * rows)
    s = np.ones(len(p), np.uint8)
    for r in range(rows):
        new = s.copy()
        for c in range(3):
            has = (p >> 3 * r + c & 1).astype(np.uint8)
            for u in range(8):
                if not u >> c & 1:
                    new |= (s >> u & 1) * has << (u | 1 << c)
        s = new
    return s


def supports(tab, heavy, up):
    """Bit masks with <= `heavy` masses in the block, three light + heavy columns covered by the
    masses and the couplings together, for d and L, and generic rank of up >= `up`."""
    size = np.array([bin(i).count("1") for i in range(8)])
    rank = np.array([max((size[u] for u in range(8) if s >> u & 1), default=0) for s in range(256)])
    full = np.array([[any(a >> u & 1 and b >> w & 1 and u | w == 7 and not u & w for u in range(8)
                          for w in range(8)) for b in range(256)] for a in range(256)])
    r3, r4, keep = reach(3), reach(4), []

    def pattern(name, x):
        out = np.zeros(len(x), np.int32)
        for (i, j), z in tab[name].items():
            a = np.zeros(len(x), bool)
            for b in z:
                a |= x & b == b
            out |= a.astype(np.int32) << 3 * i + j
        return out
    for c in range(1 << len(UNITS) - 21):
        x = np.arange(c << 21, (c + 1) << 21, dtype=np.uint32)
        for m, y in (("D", "down"), ("H", "lepton")):
            s = r4[pattern(m, x)]
            x, s = x[rank[s] <= heavy], s[rank[s] <= heavy]
            x = x[full[s, r3[pattern(y, x)]]]
        keep.append(x[rank[r3[pattern("up", x)]] >= up])
    return [[UNITS[a] for a in range(len(UNITS)) if int(b) >> a & 1] for b in np.concatenate(keep)]


def flat(on):
    """(smallest |v|^2 x 48 pi^2 at best, number of U(1) broken)."""
    m = Model(on, 0)
    a, n = abs(m.map).T @ m.q, len(on)
    s = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[a.T, np.zeros(14)], b_eq=-T.trace,
                A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n),
                bounds=[(0, 200)] * n + [(0, None)])
    return (s.x[n] if s.status == 0 else -1.), int(np.linalg.matrix_rank(m.q)), m


def sources(m):
    """F terms of the sigma-odd neutral fields: [number of terms, all without moduli?]."""
    odd = [0, 1, 2] + [i for i in UNITS if i in PAIR]
    out = {}
    for i in odd:
        z = [k for d in range(1, 6) for k in m.v.terms((S[i],), d).values()]
        if z:
            out[i] = [len(z), all(k == 1 for k in z)]
    return out


# ------------------------------------------------------------------ one vacuum
def light(m, tol=1e-9):
    s, h = np.linalg.svd(m)[1:]
    return h[int((s > tol).sum()):].conj()


def sv(m, n=3):
    return [float(f"{x:.2g}") if x > 1e-10 else 0. for x in np.linalg.svd(m)[1][:n]]


def report(on, seeds=range(1, 41), high=False):
    m, name = Model(on, 0), lambda i: "/".join(map(str, PHASE(i)))
    k, v = Signed(m.on), m.v
    out = {"vevs": m.on, "group left": Residual(T, [S[i] for i in m.on]).type,
           "F terms of sigma-odd fields to order 5": sources(m)}
    for a, b in (("D", "d"), ("H", "L"), ("O", "Ob"), ("T", "Tb"), ("X", "Xb")):
        out[f"{a} {b}: phases, order in W, order in K"] = [
            [x, y, name(x), name(y), v.order((x, y), 6)[0], k.order((x, y))]
            for x in ROLE[a] for y in ROLE[b]]
    if high:
        out["every order: up, down, lepton"] = {
            f"{x} {y}": low((x, y, h), m.on) for a, b, h in (("Q", "u", HU), ("Q", "d", HD),
                                                             ("Lp", "e", HD))
            for x in ROLE[a] for y in ROLE[b]}
        out["every order: mu with each L"] = {y: low((UP, y), m.on) for y in ROLE["L"]}
        out["every order: first F of the sigma-odd fields"] = {
            i: low((S[i],), m.on) for i in [0, 1, 2, *PAIR]}
        out["every order: L N H_u"] = {
            f"{x} {i}": z for x in ROLE["L"] for i in ODD if (z := low((x, UP, S[i]), m.on))}
    rows, even, odd = [], [S[i] for i in EVEN], [S[i] for i in ODD]
    for seed in seeds:
        m = Model(on, seed)
        cost = m.solve(.008 if len(on) < 10 else .004)
        dd, hl = (m.matrix(ROLE[a], ROLE[b], top=5) for a, b in (("D", "d"), ("H", "L")))
        f = dict(zip(m.on, abs(m.f), strict=True))
        e = light(hl) @ m.matrix([i + 1 for i in ROLE["L"]], ROLE["e"], [HD], top=4)[:, :, 0]
        neutral = np.linalg.svd(m.matrix(even, even, top=4))[1]
        rows.append({"V": cost, "|z|": float(np.linalg.norm(m.z)),
                     "neutral masses": int((neutral > 1e-8).sum()), "D d": sv(dd), "H L": sv(hl),
                     "up": sv(m.matrix(ROLE["Q"], ROLE["u"], [HU], top=4)[:, :, 0]),
                     "down": sv(m.matrix(ROLE["Q"], ROLE["d"], [HD], top=4)[:, :, 0]
                                @ light(dd).T), "lepton": sv(e),
                     "N N": sv(m.matrix(odd, odd, top=5), 12),
                     "alpha' |s s'|": float(f[40] * np.linalg.norm(
                         [f.get(i, 0) for i in (5, 6, 20)]))})
    q = (.16, .5, .84)
    out["largest V"] = max(r["V"] for r in rows)
    out["rank of the neutral masses"] = sorted({r["neutral masses"] for r in rows})
    out["ranks: D d, H L, up, down, lepton, N N"] = [str(x) for x in Counter(tuple(
        sum(y > 0 for y in r[a]) for a in ("D d", "H L", "up", "down", "lepton", "N N"))
        for r in rows).most_common(3)]
    for a in ("up", "down", "lepton"):
        z = np.array([r[a] for r in rows])
        out[f"{a}: largest, second / largest; 16, 50, 84 %"] = [
            np.quantile(z[:, 0], q).round(3).tolist(),
            np.quantile(z[:, 1] / z[:, 0], q).round(3).tolist()]
    out["first solutions"] = rows[:3]
    return out


def parity(on):
    """Lowest orders of the terms with the meson M; None: never."""
    y = T.q @ np.array(T.hyper([S[i] for i in V18])[0], float)
    y = np.round(y / y[ROLE["Q"][0]]).astype(int)
    see, col = ~T.hid.any(1), [tuple(c) for c in T.col.tolist()]
    bar = sorted({col[i] for i in range(len(y)) if y[i] == -4 and see[i] and T.t3[i] == 0})

    def pick(q, c, s):
        return [i for i in range(len(y)) if see[i] and y[i] == q and col[i] == c and T.t3[i] == s]
    neg, zero = [tuple(-x for x in c) for c in bar], (0, 0)
    sets = {"u d d M": [pick(-4, bar[0], 0), pick(2, bar[1], 0), pick(2, bar[2], 0)],
            "Q L d M": [pick(1, neg[0], 1), pick(-3, zero, -1), pick(2, bar[0], 0)],
            "L L e M": [pick(-3, zero, -1), pick(-3, zero, 1), pick(6, zero, 0)],
            "L H_u M": [pick(-3, zero, -1), [UP]]}
    out = {"M": None, "M M": low(MESON * 2, on), "phase of M": str(sum(
        PHASE(i)[0] for i in MESON) % 1)}
    assert low(MESON, on) is None
    out["M N"] = {i: low((*MESON, S[i]), on) for i in ODD}
    for n, x in sets.items():
        best = {}
        for off in itertools.product(*x):
            if (z := low((*off, *MESON), on)) is not None:
                key = " ".join("/".join(map(str, PHASE(i))) for i in off)
                best[key] = min(best.get(key, 99), z)
        out[n] = best
    best = {}
    for off in itertools.product(pick(1, neg[0], 1), pick(1, neg[1], -1), pick(1, neg[2], 1),
                                 pick(-3, zero, -1)):
        if (z := low(off, on)) is not None:
            best.setdefault(str(off[3]), Counter())[z] += 1
    out["Q Q Q L: {L: {order: number of Q triples}}"] = {k: dict(sorted(v.items()))
                                                         for k, v in best.items()}
    return out


def anomalies():
    """2 (h/4 + sum T(r) (phase - 1/4)) of sigma for colour, weak and hidden, mod 1."""
    out = {}
    for name, h in (("colour roots", 3), ("weak root", 2), ("hidden roots", 3)):
        r = np.array(T.d[name]).reshape(-1, 14)[0]
        w = (2 * T.q @ T.gi @ r / (r @ T.gi @ r))**2 / 4 * T.n
        z = sum(Fr(float(w[i])).limit_denominator(8) * sum(x - Fr(1, 4) for x in PHASE(i))
                / len(PHASE(i)) for i in np.flatnonzero(w))
        out[name] = [str(2 * (Fr(h, 4) + z) % 1), (w @ T.q / np.where(T.trace, T.trace, 1)).round(
            4).tolist()]
    return out


def where(path):
    """|projection|^2 of the reflected direction e and of three roots on the left simple factors."""
    import pickle
    from pathlib import Path

    import scipy.sparse.csgraph as cg
    from e6_thresholds_s5c import num, short

    from strings4d import front_a3 as fa
    o = pickle.loads(Path(path).read_bytes())["orb"]
    gl, gr = num(o.gram_l), num(o.gram_r)
    u = np.array(fa._lll(gl + gr).tolist(), float)
    x = np.round(short(u @ (gl + gr) @ u.T, np.zeros(28), 2 + 1e-6) @ u)
    x = x[(np.einsum("ni,ij,nj->n", x, gr, x) < 1e-9) & (np.einsum("ni,ij,nj->n", x, gl, x) > 1.9)]
    n, lab = cg.connected_components(abs(x @ gl @ x.T) > 1e-6)
    at = {tuple(v): int(a) for v, a in zip(x.astype(int).tolist(), lab, strict=True)}
    turn = {a: at[tuple(np.round(v @ num(o.A)).astype(int).tolist())]
            for v, a in zip(x, lab.tolist(), strict=True)}
    b, root = num(o.I.basis), np.linalg.cholesky(gl + gr).T

    def split(v):
        out = []
        for i in range(n):
            f, s, _ = np.linalg.svd(root @ x[lab == i].T, full_matrices=False)
            out.append(round(float(((f[:, s > 1e-6].T @ root @ v)**2).sum()), 3))
        return out
    return {"roots of each factor": np.bincount(lab).tolist(), "theta sends factor to": turn,
            "e": split(T.gi[12] @ b)} | {
                k: split(np.array(T.d[k]).reshape(-1, 14)[0] @ T.gi @ b / 6)
                for k in ("colour roots", "weak root", "hidden roots")}


def main(args):
    out = {"sigma-odd neutral directions": [0, 1, 2, *(f"{i}, {PAIR[i][0]}" for i in UNITS
                                                       if i in PAIR)], "anomalies": anomalies()}
    path = [a for a in args if not a.startswith("--")]
    if path:
        out["the mirror in the left lattice"] = where(path[0])
    for n, v in (("V20", V20), ("V18", V18), ("V12", V12)):
        out[n] = report(units(v), range(1, 9 if n != "V12" else 41), n == "V12")
        print(n, json.dumps(out[n], default=str), flush=True)
    out["meson, V18"], out["meson, V12"] = parity(V18), parity(Model(V12, 0).on)
    tab = masks()
    for name, heavy, up in (("two families, up rank >= 2", 1, 2), ("two, up rank 3", 1, 3),
                            ("three, up rank >= 2", 0, 2)):
        x = supports(tab, heavy, up)
        good = [(flat(u), u) for u in x]
        good = [(f[0], u, sources(f[2])) for f, u in good if f[0] > 1e-6 and f[1] == 8]
        out[f"supports: {name}"] = {
            "of 2^28": len(x), "D-flat with only hypercharge": len(good),
            "F terms with a single term and no modulus": sum(
                any(z == [1, True] for z in s.values()) for *_, s in good),
            "no F term to order 5": sum(not s for *_, s in good),
            "the smallest of these": [u for _, u, s in good if not s and len(u) == 8]}
        print(name, json.dumps(out[f"supports: {name}"]), flush=True)
    text = json.dumps(out, indent=1, default=str)
    if "--save" in args:
        (ROOT / "e6_v18_family.json").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main(sys.argv[1:])
