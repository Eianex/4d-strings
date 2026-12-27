"""Model S5c: size of the order-2 top coupling Q u^c H_u s s' from the five-point sphere amplitude.

Four of the five fields are in theta or theta^3 and one in theta^2. Rational point of the torus.
Left   14 charges: exponentials. 8 directions N = E8(2) with the sign -1: four Z2 twist fields and
       the momentum p_N of the theta^2 field, on the double cover w^2 = z (z - x)(z - 1):
       sum over n in N + g_ab of (-1)^(n.g_bc) e^(i pi tau n^2/2 + 2 pi i n.p_N t).
Right  the twist is the shift rho/3 + rho/6 of A2 + D4 (e6_orbit5_labels), so every field is an
       exponential. The two picture changes insert currents of the rotated torus: roots of D4 of
       height 1 or 3 mod 6 with the coefficients of the centraliser of the cyclic element (`d4`).
Then the integrand has a closed form in (tau, t). `Patch` gives it for one ordering of the twist
fields; the six orderings cover the x plane once with tau in the fundamental domain of SL(2, Z).
Checks: periods t -> t + 1, t -> -t (integrand single-valued); T and S between patches; the integral
does not depend on the twist field put at infinity; `z3` compares cubics of exponentials with
the formula of hep-th/9110060 for the Z3 orbifold at the SU(3) point.
Normalisation: y = g_st (g_st sqrt(alpha') / 2 pi)^2 I s s'. Each further field is an integrated
vertex g_st sqrt(alpha') / 2 pi: a modulus vev phi must give the BPS mass g_st q phi of a state of
charge q. g_st^2 = k_a g_a^2, and an untwisted cubic of a level-1 group has y = g.
`tables`    everything the integral needs, for one coupling (stored in the data file).
`fi`        alpha' |phi|^2 = n / (48 pi^2) for sum n q = -Tr q; over a sample of vacua.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE ...
     ORB5.pkl FIELDS.pkl HAM.pkl [--save]  caches of e6_model_s5.py; HAM: spectrum_at(.., [higgs])
     (3 minutes); without arguments, only the stored tables (20 s).
"""

import itertools
import json
import pickle
import sys
from collections import defaultdict
from fractions import Fraction as Fr
from functools import lru_cache
from math import gamma
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_top_s5c.json"
TERMS = 14                                                           # of the q-products
PI = np.pi


# ------------------------------------------------------------------ the integrand
def log_theta(t, tau):
    """Logs of theta_2,3,4(0), theta_1..4(t), theta_1(2t)/theta_1'(0); 0 < Im t < Im tau / 2."""
    lq = 1j * PI * tau
    q, y = np.exp(lq), np.exp(2j * PI * t)
    c0 = c2 = c3 = c4 = p1 = p2 = p3 = p4 = d1 = 0
    for n in range(1, TERMS):
        e, o = q ** (2 * n), q ** (2 * n - 1)
        c0, c2 = c0 + np.log(1 - e), c2 + 2 * np.log(1 + e)
        c3, c4 = c3 + 2 * np.log(1 + o), c4 + 2 * np.log(1 - o)
        p1 = p1 + np.log(1 - e * y) + np.log(1 - e / y)
        p2 = p2 + np.log(1 + e * y) + np.log(1 + e / y)
        p3 = p3 + np.log(1 + o * y) + np.log(1 + o / y)
        p4 = p4 + np.log(1 - o * y) + np.log(1 - o / y)
        d1 = d1 + np.log(1 - e * y * y) + np.log(1 - e / (y * y))
    low = lq / 4 + c0 - 1j * PI * t
    return (np.log(2) + lq / 4 + c0 + c2, c0 + c3, c0 + c4, 1j * PI / 2 + low + np.log(1 - y) + p1,
            low + np.log(1 + y) + p2, c0 + p3, c0 + p4,
            1j * PI / 2 - 2j * PI * t + np.log(1 - y * y) + d1 - np.log(2 * PI) - 2 * c0)


class Patch:
    """Twist fields a, b, c, d at 0, x, 1, infinity; the theta^2 field e at w."""

    def __init__(self, table, perm):
        self.t, self.perm = table, perm
        self.sum = table["theta"][perm]
        self.phase = 1.

    def __call__(self, tau, t, point=False):
        a, b, c, _ = self.perm
        e, h = self.t["e"], self.t["p_N^2"] / 2
        t2, t3, t4, s1, s2, s3, s4, two = log_theta(t, tau)
        x, x1 = 4 * (t2 - t3), 4 * (t4 - t3)                                # x, 1 - x
        w, w1, wx = 2 * (t2 + s4 - t3 - s1), 2 * (t4 + s2 - t3 - s1), 2 * (t4 + t2 + s3 - 2 * t3
                                                                          - s1)
        dw = np.log(2 * PI) + 1j * PI + 2 * t3 + (w + w1 + wx) / 2

        def power(m):
            return m[a, b] * x + m[b, c] * x1 + m[a, e] * w + m[b, e] * wx + m[c, e] * w1
        lat = sum(n * np.exp(1j * PI * tau * n2 + 2j * PI * k * t) for n2, k, n in self.sum)
        left = power(self.t["left"]) - x - x1 - 8 * t3 - h * (dw + two) + np.log(2) * h
        out = self.t["coefficient"] * lat * np.exp(left + np.conj(power(self.t["right"])))
        if point:
            return out, np.exp(x), np.exp(w)
        return out * abs(PI * np.exp(x + x1 + 4 * t3) * np.exp(dw)) ** 2 * tau.imag


def patches(table, last=-1):
    """The six patches, with relative phases from T and S; and the error of the closed loops."""
    odd = [i for i in range(5) if i != table["e"]]
    d = odd.pop(last)
    out = {p: Patch(table, (*p, d)) for p in itertools.permutations(odd)}
    first = next(iter(out))
    phase, todo, err = {first: 1.}, [first], 0.
    while todo:
        p = todo.pop()
        a, b, c = p
        for kind, new in (("T", (b, a, c)), ("S", (c, b, a))):
            ratio = []
            for u, v, tau in ((.31, .17, -.4 + 1.2j), (.6, .33, -.4 + 1.05j)):
                t = np.array(u + v * tau)
                i1, x, w = out[p](np.array(tau), t, True)
                if kind == "T":
                    tau2, t, size, w2 = tau + 1, t, 1 - x, (w - x) / (1 - x)
                else:
                    tau2, t, size, w2 = -1 / tau, t / tau, 1., 1 - w
                    s = t.imag / tau2.imag
                    t = t - np.floor(s) * tau2
                    t = tau2 - t if s % 1 > .5 else t
                    t = t - np.floor((t - t.imag / tau2.imag * tau2).real)
                i2, _, w3 = out[new](np.array(tau2), t, True)
                assert abs(w3 - w2) < 1e-7
                ratio.append(i2 / i1 / abs(size) ** 6)
            err = max(err, abs(ratio[0] - ratio[1]), abs(abs(ratio[0]) - 1))
            z = phase[p] / ratio[0]
            if new in phase:
                err = max(err, abs(phase[new] - z))
            else:
                phase[new] = z
                todo.append(new)
    for p, x in out.items():
        x.phase = phase[p]
    return out, err


def periods(table):
    """Largest failure of I(t + 1) = I(t), I(-t) = I(t) and I(tau - t) = I(t) on the edges."""
    err, eps, tau = 0., 1e-8, np.array(.13 + 1.1j)
    for p in patches(table)[0].values():
        for a, b in (((eps, .23), (1 - eps, .23)), ((.2, eps), (.8, eps)),
                     ((.2, .5 - eps), (.8, .5 - eps))):
            x, y = (p(tau, np.array(u + v * tau), True)[0] for u, v in (a, b))
            err = max(err, abs(x / y - 1))
    return err


def nodes(n):
    """Nodes on (0, 1) for integrands with mild singularities at the ends."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (x + 1) / 2, w / 2
    a, b = x**3, (1 - x) ** 3
    return a / (a + b), w * 3 * (x * (1 - x)) ** 2 / (a + b) ** 2


def integral(table, n=(8, 24, 24, 16), last=-1):
    """I = integral of d^2x d^2w (d^2 = dRe dIm). n: nodes in Re tau, Im tau, and t."""
    xr, wr = (z / 2 for z in np.polynomial.legendre.leggauss(n[0]))
    xs, ws = np.polynomial.legendre.leggauss(n[1])
    xs, ws = (xs + 1) / 2, ws / 2
    u, wu = nodes(n[2] // 2)
    v, wv = nodes(n[3])
    u, wu = np.r_[u / 2, (1 + u) / 2], np.r_[wu, wu] / 2
    u, v = np.meshgrid(u, v / 2, indexing="ij")
    weight = np.outer(wu, wv / 2)
    total = 0
    for p in patches(table, last)[0].values():
        for a, wa in zip(xr, wr, strict=True):
            for s, wb in zip(xs, ws, strict=True):
                tau = a + 1j * (np.sqrt(1 - a * a) - 3 * np.log(1 - s))
                total += p.phase * wa * wb * 3 / (1 - s) * (p(tau, u + v * tau) * weight).sum()
    return total


def z3(nmax=30):
    """|<sigma sigma sigma>| of the Z3 orbifold of one torus at the SU(3) point, for equal and for
    different fixed points: (from exponentials, from hep-th/9110060 with its alpha' = 2)."""
    f = np.exp(2j * PI * np.outer(range(3), range(3)) / 3) / np.sqrt(3)
    exp = [abs(sum(f[i, p[0]] * f[j, p[1]] * f[k, p[2]]
                   for p in itertools.permutations(range(3)))) for i, j, k in ((0, 0, 0),
                                                                              (0, 1, 2))]
    n = np.arange(-nmax, nmax + 1)
    a, b = np.meshgrid(n, n)
    side = 8 * PI**2                                                  # (2 pi)^2 alpha'
    norm = np.sqrt(side * np.sqrt(3) / 2) * 3**.25 / (2 * PI) * gamma(2 / 3)**2 / gamma(1 / 3)
    lit = []
    for s in (0, 1 / 3):
        m = (a + s) ** 2 + (a + s) * (b + s) + (b + s) ** 2
        lit.append(norm * abs(np.exp((1j * PI - np.sqrt(3) / (8 * PI) * side) * m).sum()))
    return exp, lit


# ------------------------------------------------------------------ currents of the rotated torus
CARTAN = np.array([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
ROOTS = [r for r in itertools.product(range(-2, 3), repeat=4)
         if np.array(r) @ CARTAN @ np.array(r) == 2]


def eps(a, b):
    """Cocycle of D4."""
    return (-1) ** int(np.array(a) @ (np.tril(CARTAN, -1) + np.eye(4, dtype=int)) @ np.array(b) % 2)


def bracket(x, y):
    """[x, y] in so(8): 24 root components, then 4 Cartan ones (basis of simple roots)."""
    out, at = np.zeros(28, complex), {r: i for i, r in enumerate(ROOTS)}
    for (i, a), (j, b) in itertools.product(enumerate(ROOTS), repeat=2):
        if x[i] and y[j]:
            d = np.array(a) @ CARTAN @ np.array(b)
            if d == -1:
                out[at[tuple(np.add(a, b).tolist())]] += eps(a, b) * x[i] * y[j]
            elif d == -2:
                out[24:] += eps(a, b) * x[i] * y[j] * np.array(a)
    rho = np.array(ROOTS) @ CARTAN
    out[:24] += rho @ x[24:] * y[:24] - rho @ y[24:] * x[:24]
    return out


@lru_cache(None)
def d4():
    """({root: coefficient}) of J_1 (height 1 mod 6) and J_3 (height 3 mod 6), both of norm 1.
    J_3 is one null vector of the centraliser of J_1; its conjugate has the same |coefficients|."""
    marks = {(1, 0, 0, 0): 1, (0, 0, 1, 0): 1, (0, 0, 0, 1): 1, (0, 1, 0, 0): 2,
             (-1, -2, -1, -1): 1}
    j1 = np.zeros(28, complex)
    for i, r in enumerate(ROOTS):
        j1[i] = np.sqrt(marks.get(r, 0) / 6)
    grade = [i for i, r in enumerate(ROOTS) if (sum(r) - 3) % 6 == 0]
    unit = np.eye(28, dtype=complex)
    _, s, v = np.linalg.svd(np.array([bracket(j1, unit[i]) for i in grade]).T)
    null = v[(s > 1e-9).sum():].conj()
    assert len(null) == 2

    def form(x, y):
        return sum(eps(ROOTS[i], tuple(-t for t in ROOTS[i])) * x[k] * y[grade.index(
            ROOTS.index(tuple(-t for t in ROOTS[i])))] for k, i in enumerate(grade))
    g = [[form(x, y) for y in null] for x in null]
    lines = [z * null[0] + null[1] for z in np.roots([g[0][0], 2 * g[0][1], g[1][1]])]
    lines = [x / np.linalg.norm(x) for x in lines]
    assert abs(abs(form(*lines)) - 1) < 1e-9
    j3 = {ROOTS[i]: complex(c) for i, c in zip(grade, lines[0], strict=True) if abs(c) > 1e-9}
    return {r: np.sqrt(m / 6) for r, m in marks.items()}, j3


# ------------------------------------------------------------------ from the model to the tables
class Lattice:
    """Neighbour lattice of S5c, its projection on N and on the charges (exact)."""

    def __init__(self, st):
        import e6_model_s5 as s5
        import e6_orbit5_labels as lab
        import e6_orbit_spectra as es
        import e6_orbit_toral as et
        import e6_susy_shifts as ss
        import sympy as sp
        import verify_610_hamiltonian as vh

        from strings4d import front_a3 as fa
        from strings4d import front_b25 as f25
        self.vh, m = vh, es.model(json.loads(es.DATA.read_text())[5])
        rest, shift, _ = et.toralise(m)
        old = f25.orbifold(m, next(iter(f25.chiral_shifts(m).values())), "Z6-II")
        new, h = lab.toralise_right(m, rest, shift)
        p = ss.neighbour(st.orb, s5.CASES["S5c"][0])[0]
        co = p * m.coords
        right = [co[:, 24:][:, at] * m.gn[at, at] * x.T for kind, at, _ in lab.BLOCKS
                 for x in lab.coxeter(m, kind, at)[0]]
        charges = sp.Matrix.hstack(co * m.form * (st.orb.I.basis * m.coords).T * 6, *right)
        assert all(x.q == 1 for x in charges)
        self.off = [Fr(int(x.p), int(x.q)) for x in (sp.Matrix([old.h]) + h) * p.inv() * charges]
        self.gram = np.array((co * m.form * co.T).tolist(), float)
        act = np.array((p * new * p.inv()).tolist(), float)
        self.minus = (np.eye(28) - act) / 2
        rows, u, r = fa._int_row_reduce([[int(x) for x in charges.row(i)] for i in range(28)])
        self.rows, self.u = rows[:r], np.array(u, object)[:r]
        n = np.array(u, float)[r:]
        n = np.array(vh._lll(n @ self.gram @ n.T).tolist(), float) @ n
        self.n, self.gn = n, n @ self.gram @ n.T
        assert round(np.linalg.det(self.gn)) == 256 and (np.diag(self.gn) == 4).all()

    def lift(self, a, q, p):
        """N part of a momentum of theta^a with the charges q (x 6) and right momentum p."""
        t, v = [x - a * y for x, y in zip([*q, *p], self.off, strict=True)], np.zeros(28, object)
        for row, c in zip(self.rows, self.u, strict=True):
            j = next(i for i, x in enumerate(row) if x)
            k = t[j] / int(row[j])
            assert k.denominator == 1
            t, v = [x - int(k) * int(y) for x, y in zip(t, row, strict=True)], v + int(k) * c
        assert not any(t)
        return np.array(v, float) @ self.minus

    def coset(self, v, bound):
        c = np.linalg.lstsq(self.n.T, v, rcond=None)[0]
        return self.vh.short(self.gn, c - np.round(c), bound) @ self.n


def tables(lat, f, zero=(3, 4), last=(3,), cut=9):
    """Data of the amplitude of five fields; f[0], f[1] fermions, `zero` in the picture 0; `last`:
    which twist fields may go to infinity (positions in the list of the four)."""
    e = next(i for i, x in enumerate(f) if x.a % 2 == 0)
    odd = [i for i in range(5) if i != e]
    assert all(f[i].a % 2 for i in odd)
    num = [[np.array([float(z) for z in getattr(x, k)]) for x in f] for k in ("q", "r", "p")]
    q, r, p = (np.array(x) for x in num)
    left = q @ lat.gi @ q.T / 36
    metric = np.zeros((6, 6))
    metric[:2, :2], metric[2:, 2:] = np.array([[2, 1], [1, 2]]) / 3, np.linalg.inv(CARTAN)
    pic = np.array([0. if i in zero else -.5 if i < 2 else -1. for i in range(5)])
    choices, right = [], []
    for i in zero:
        choices.append([])
        for plane, cur in zip((0, 2), d4(), strict=True):
            for root, c in cur.items():
                a = np.r_[0, 0, np.array(root) @ CARTAN]
                size = 1 + r[i, plane] + a @ metric @ p[i]           # power of the distance
                assert size > -1e-9
                if size < 1e-9:
                    choices[-1].append((plane, root, a, c))
    for x, y in itertools.product(*choices):
        if x[0] != y[0] and abs(x[2] + y[2] + p.sum(0)).max() < 1e-9:
            h, k = r.copy(), p.copy()
            h[:2] += .5
            for i, z in zip(zero, (x, y), strict=True):
                h[i, z[0]] += 1
                k[i] += z[2]
            assert abs(h.sum(0)).max() < 1e-9
            m = k @ metric @ k.T + h @ h.T - np.outer(pic, pic)
            m[0, 1] = m[1, 0] = m[0, 1] - .5
            np.fill_diagonal(m, 0)
            assert abs(m.sum(1) + 2).max() < 1e-9                    # weight 1 of the five fields
            right.append((abs(x[3] * y[3]), m))
    assert len(right) == 1                                           # one term: no relative signs
    pn = lat.lift(f[e].a, f[e].q, f[e].p)
    norm = 2 - left[e, e]
    pn = next(y for y in lat.coset(pn, 2.01) if abs(y @ lat.gram @ y - norm) < 1e-6)
    theta = {}
    for a, b, c, d in itertools.permutations(odd):
        if odd.index(d) not in last:
            continue
        g, mu = (lat.lift(f[i].a + f[j].a, [x + y for x, y in zip(f[i].q, f[j].q, strict=True)],
                          [x + y for x, y in zip(f[i].p, f[j].p, strict=True)])
                 for i, j in ((a, b), (b, c)))
        n = lat.coset(g, 2 * cut)
        n2 = np.einsum("ni,ij,nj->n", n, lat.gram, n) / 2
        sign = np.cos(PI * (n - n[0]) @ lat.gram @ mu)
        got = defaultdict(int)
        for x, y, s in zip(np.round(2 * n2), np.round(2 * n @ lat.gram @ pn), sign, strict=True):
            got[x / 2, y / 2] += round(s)
        theta[a, b, c, d] = [(*k, s) for k, s in sorted(got.items()) if s]
    return {"e": e, "p_N^2": round(norm), "coefficient": right[0][0], "left": left,
            "right": right[0][1], "theta": theta}


def couplings(point, five=("Q u Hu",)):
    """Neutral pairs s, s' that complete Q u^c H_u: (indices, exact without torus moduli?)."""
    import e6_model_s5 as s5
    import e6_orbit5_labels as lab
    step = defaultdict(set)
    for row in lab.picture_changes()[1:]:
        step[tuple(row[6:9])].add(tuple(Fr(x) for x in row[:6]))
    two = defaultdict(set)
    for a, b in itertools.product(step, repeat=2):
        two[tuple(np.add(a, b).tolist())] |= {tuple(np.add(p, q).tolist()) for p in step[a]
                                              for q in step[b]}
    f, groups = point.fields, s5.matter(point)[0]
    at = {id(x): i for i, x in enumerate(f)}
    neutral = [x for x in f if x.neutral and not (x.zero and x.a == 0)]
    by, out = defaultdict(list), []
    for x, y in itertools.combinations_with_replacement(neutral, 2):
        by[tuple(-a - b for a, b in zip(x.q, y.q, strict=True))].append((x, y))
    for t in itertools.product(*({x.key: x for x in g}.values() for g in groups[five[0]])):
        for s in by.get(tuple(map(sum, zip(*(x.q for x in t), strict=True))), ()):
            z = [*t, *s]
            if sum(x.a for x in z) % 6 == 0 and sum(x.b for x in z) % 2 == 0:
                r = tuple(int(-1 - sum(c)) if sum(c).denominator == 1 else None
                          for c in zip(*(x.r for x in z), strict=True))
                p = tuple(-sum(c) for c in zip(*(x.p for x in z), strict=True))
                out.append(([at[id(x)] for x in z], p in two.get(r, ())))
    return out


def massless(point, f):
    """Pairs of the five fields with an exact cubic to a massless field."""
    from e6_model_s5 import any_cubic
    return [(i, j, x.a) for i, j in itertools.combinations(range(5), 2) for x in point.fields
            if any_cubic([f[i], f[j], x])]


def fi(point, sets):
    """sqrt(sum |s|^2) |s'| alpha' for the sampled minimal vacua; sets: lists of fields."""
    v = np.array(point.T, float)
    out = []
    for on in sets:
        a = np.array([x.q for x in on], float)
        n = -np.linalg.lstsq(a.T, v, rcond=None)[0]
        assert abs(n @ a + v).max() < 1e-6
        out.append(n / (48 * PI**2))
    return out


def pack(t):
    out = {k: v.round(12).tolist() if isinstance(v, np.ndarray) else v for k, v in t.items()}
    return out | {"theta": {" ".join(map(str, k)): v for k, v in t["theta"].items()}}


def unpack(t):
    return t | {"left": np.array(t["left"]), "right": np.array(t["right"]),
                "theta": {tuple(map(int, k.split())): v for k, v in t["theta"].items()}}


def main(args):
    out = json.loads(DATA.read_text()) if DATA.exists() else {}
    if len(args) > 2:
        import e6_model_s5 as s5
        import e6_susy_shifts as ss
        st = ss.Start(args[0])
        data = pickle.loads(Path(args[1]).read_bytes())["S5c"]
        ham = pickle.loads(Path(args[2]).read_bytes())
        ham = next(v[1] for k, v in ham.items() if k[0] == "S5c")
        lat = Lattice(st)
        lat.gi = np.array(st.gi, float)
        point = s5.Point(st, "S5c", data, ham)
        f = point.fields
        vevs = [(a, tuple(q), tuple(d)) for a, q, d in s5.VEVS["on"]]
        on = [next(x for x in f if (x.a, x.q, x.d) == v) for v in vevs]
        size = fi(point, [on])[0]
        rows, kinds = [], {}
        for ids, exact in couplings(point):
            z = [f[i] for i in ids]
            row = {"fields": ids, "sectors (a, b)": [[x.a, x.b] for x in z],
                   "needs a torus modulus": not exact, "s, s' on in V":
                   [x in on for x in z[3:]], "massless exchange": massless(point, z)}
            if exact:
                t = [tables(lat, z, p, (3,) if p[0] > 2 else ())
                     for p in ((3, 4), (2, 4), (2, 3))]
                assert all(np.allclose(x["right"], t[0]["right"]) for x in t)      # pictures
                key = json.dumps(pack(t[0])["left"]) + json.dumps(pack(t[0])["right"])
                row["I"] = round(abs(integral(t[0], (6, 14, 16, 10))), 2)
                if key not in kinds:
                    kinds[key] = tables(lat, z, last=range(4))
            rows.append(row)
        out = {"fields": {str(i): {"sector": [f[i].a, f[i].b], "6 q": list(f[i].q), "H-momentum":
                                   list(map(str, f[i].r)), "p": list(map(str, f[i].p))}
                          for i in sorted({i for r in rows for i in r["fields"]})},
               "couplings": rows, "alpha' |v|^2 in V": size.tolist(),
               "tables": [pack(t) for t in kinds.values()]}
        if "--save" in args:
            DATA.write_text(json.dumps(out, separators=(",", ":")) + "\n")
        for r in rows:
            print(r)
        print("alpha' |v|^2", size.round(5))
    print("Z3 control", z3())
    for t in map(unpack, out["tables"]):
        val = [abs(integral(t, last=i)) for i in (range(4))]
        print("sum of left exponents", t["left"][0].round(3), "periods", periods(t), "loops",
              patches(t)[1], "I", val, "y / (g^3 alpha' s s')", val[0] / 4 / PI**2)


if __name__ == "__main__":
    main(sys.argv[1:])
