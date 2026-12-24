r"""Sibling (3, 0) of S5c: the tests of reports/model-3-0.md, in the order fixed there.

`Lattice`, `Torus`  the engines of e6_top_s5c, e6_large_torus_s5c and e6_down_leptons_s5c with the
           lattice of a sibling (e6_siblings_model.Sibling). z: moduli of plane 3 that keep colour
           and weak (5 complex); z = 0 is the rational point, with a level-2 SU(2)_a x SU(2)_b.
`spectrum` test 1. `symmetry` test 2: the order-1 couplings at z = 0 and their slopes.
`Vacuum`   test 3: vevs SET (one of the two best of susy-siblings), F = D = 0. Couplings of order 3
           and 4 of W' computed; those of order 5 are draws tied by SU(2)_a.
`thresholds`, `box`  test 4: miss of (1/alpha_1, 1/alpha_3); m_S free or equal to m_3/2; the six
           leftover masses within a factor 3 of m_S.
`vacua`    solved points: thresholds, box, top, charm, bottom and tau of order 1.
`charm`    test 5b: points on the zero of the charm entry of field 28, vev 27 small. `swap`: the
           same with Q0 as the charm.
`down`     test 6: least number of vevs in Q d L for each doublet Q (integer program, no limit on
           the order), and bottom and tau of orders 1 and 2 at the solved points.
`vectors`  massless vectors with zero and with nonzero charge, from the Hamiltonian and from the
           partition function; the lightest neutral vector of norm 2 at the solved points.
`Torus.light`  the lightest massive state; controlled = heavier than g_st x largest vev.
Units 1/sqrt(alpha'); W of n fields = g (g / 2 pi)^(n - 3) I; g = g_st.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE DIR MODE
     DIR as in e6_siblings_model.py, with sibling_3_0.pkl; MODE setup (30 min), vacua, charm, swap,
     down or vectors DIR2 (DIR2: orb5.pkl, fields.pkl, locus.pkl of e6_model_s5.py, for S5c);
     each writes its part of data/e6_model_30.json.
"""

import itertools
import json
import math
import pickle
import sys
from pathlib import Path

import e6_charm_s5c as cc
import e6_down_leptons_s5c as dl
import e6_large_torus_s5c as lt
import e6_model_s5 as s5
import e6_orbit5_labels as lab
import e6_orbit_spectra as es
import e6_orbit_toral as et
import e6_s5_vacua as sv
import e6_siblings_model as sm
import e6_susy_shifts as ss
import e6_thresholds_s5c as th
import e6_top_s5c as t5
import numpy as np
import sympy as sp
from scipy.optimize import Bounds, LinearConstraint, least_squares, linprog, milp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25

PI, R = math.pi, sp.Rational
OUT = Path(__file__).resolve().parents[1] / "data" / "e6_model_30.json"
SET = (2, 9, 10, 12, 14, 21, 23, 27, 28, 29, 31, 32, 42, 43)
ALPHA = (0, 6, -6, 6, 0, 0, 0, 0, -6, -6, -6, 6, -6, 0)             # 6 x roots of the two SU(2)
BETA = (0, 0, 0, 6, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0)
TIE = .25                                         # spread of couplings that SU(2)_a makes equal
SIX = 750.                                      # (2 pi)^3 x 3: guess for |I| of six fields
HU = 1                                                    # the light H_u: no mass at any order
EX = ("octet 1", "octet 2", "triplet 1", "triplet 2", "(3,2) pair")


class Lattice(t5.Lattice):
    """e6_top_s5c.Lattice for a Sibling: same shift as Sibling.labelled."""

    def __init__(self, s):
        self.vh, m = t5_vh(), es.model(json.loads(es.DATA.read_text())[5])
        rest, shift, _ = et.toralise(m)
        old = f25.orbifold(m, next(iter(f25.chiral_shifts(m).values())), "Z6-II")
        new, h = lab.toralise_right(m, rest, shift)
        amb = (sp.Matrix([old.h]) + h - sp.Matrix([[R(t.numerator, t.denominator)
                                                    for t in s.old.h]])) * m.coords
        left = amb[:, :]
        left[:, 24:] = sp.zeros(1, 6)
        conv = m.form * m.coords.T * m.gram.inv()
        left, right = left * conv, (amb - left) * conv
        b = s.b
        co, off = b * m.coords, (s.h + left * s.den + right) * b.inv()
        rows = [co[:, 24:][:, at] * m.gn[at, at] * x.T for kind, at, _ in lab.BLOCKS
                for x in lab.coxeter(m, kind, at)[0]]
        charges = sp.Matrix.hstack(co * m.form * (s.orb.I.basis * co).T * 6, *rows)
        assert all(x.q == 1 for x in charges)
        self.off = [t5.Fr(int(x.p), int(x.q)) for x in off * charges]
        self.gram = np.array((co * m.form * co.T).tolist(), float)
        self.minus = (np.eye(28) - np.array((b * new * b.inv()).tolist(), float)) / 2
        rows, u, r = fa._int_row_reduce([[int(x) for x in charges.row(i)] for i in range(28)])
        self.rows, self.u = rows[:r], np.array(u, object)[:r]
        n = np.array(u, float)[r:]
        n = np.array(self.vh._lll(n @ self.gram @ n.T).tolist(), float) @ n
        self.n, self.gn, self.gi = n, n @ self.gram @ n.T, np.array(s.st.gi, float)
        assert round(np.linalg.det(self.gn)) == 256 and np.allclose(np.diag(self.gn), 4)


def t5_vh():
    import verify_610_hamiltonian as vh
    return vh


class Torus(lt.Torus):
    def __init__(self, s, rational, point):
        self.s, self.f, self.p = s, point.fields, point
        self.lat = lat = Lattice(s)
        self.e = np.linalg.inv(np.linalg.cholesky(lat.gn)) @ lat.n
        zero = [t5.Fr(0)] * 6
        roots = [*s.st.roots[point.rule[1]], point.rule[3]]
        keep = np.array([self.vec(0, tuple(round(6 * x) for x in np.array(r)), zero)
                         for r in roots])
        _, x, v = np.linalg.svd(keep)
        self.free = v[int((x > 1e-6).sum()):]
        self.na, self.nb = (self.vec(0, x, zero) for x in (ALPHA, BETA))
        self.left = lat.n @ lat.gram @ self.e.T
        self.basis = np.block([[self.left, np.zeros((8, 2))], [np.zeros((2, 8)), cc.A3]])
        self.reduced, have, out = {}, {(x.a, x.q) for x in self.f}, []
        for x in rational.fields:                          # what z lifts: mass 2 |n.z|
            if x.a % 2 == 0 and (x.a, x.q) not in have:
                w = self.free.T @ (self.free @ self.vec(x.a, x.q, x.p))
                if not any(min(np.linalg.norm(u - w), np.linalg.norm(u + w)) < 1e-6 for u in out):
                    out.append(w)
        self.lift = np.array(out)
        self.generic = boost(self.draw(np.random.default_rng(5), .15))
        self.m = sv.Model(point, "generic")
        self.at = {id(x): i for i, x in enumerate(self.f)}

    def vec(self, a, q, p):
        lat = self.lat
        size = 2 - np.array(q) @ lat.gi @ np.array(q) / 36
        v = next(y for y in lat.coset(lat.lift(a, q, p), size + 1e-3)
                 if abs(y @ lat.gram @ y - size) < 1e-6)
        return v @ lat.gram @ self.e.T

    def draw(self, rng, size, n=1):
        """The direction of n with the heaviest lightest state."""
        z = (rng.normal(size=(n, len(self.free))) + 1j * rng.normal(size=(n, len(self.free)))
             ) @ self.free
        z /= np.linalg.norm(z, axis=1)[:, None]
        return size * z[abs(z @ self.lift.T).min(1).argmax()]

    def ids(self, off, vevs):
        return [self.at[id(x)] for x in (*off, *(self.m.n[k] for k in vevs))]

    def coupling(self, off, vevs):
        """Engine of a product of four odd fields, or of five with one even field."""
        x = self.ids(off, vevs)
        even = [i for i in x if self.f[i].a % 2 == 0]
        if not even:
            return lt.Four(self, x)
        y = [i for i in x if i != even[0]]
        return dl.Coupling(self, (*y[:2], even[0], *y[2:]))

    def majorant(self, z):
        x = self.frame @ np.block([[np.eye(8), np.zeros((8, 2))],
                                   [np.zeros((2, 8)), self.turn.T]]) @ boost(z)
        return x @ x.T

    def thresholds_at(self, z):
        """(delta_12, delta_32, Delta_hidden, Delta_weak)."""
        d = self.kernel.integral(self.majorant(z))[1]
        return [*map(float, th.delta(d)), float(d[3]), float(d[1])]

    def light(self, z):
        """Mass of the lightest massive state of the theta^2 partition function, at most 1."""
        k = self.kernel
        q, big, at, _ = k.vectors(self.majorant(z), 3.)
        r = (big - q) / 2
        s = (r > 1e-9) & (r < .5)
        n = np.round(-q[s] / 2 - k.first[at[s]]).astype(int)
        ok = (n >= 0) & (n < 3)
        c, r = k.coef[n[ok], :, at[s][ok]].real, r[s][ok]
        r = r[abs(c).max(1) > 1e-6]
        return math.sqrt(2 * r.min()) if len(r) else 1.

    def climb(self, rng, size, goal=.34, zero=None, steps=900):
        """Random walk to a point where every state weighs `goal`; zero: coupling to cancel."""
        def score(z):
            a = min(self.light(z), goal)
            return a if zero is None or a < best - .01 else a - abs(value(zero, z)) / 10
        z, step, best, miss = self.draw(rng, size, 60), .12, -9., 0
        best = score(z)
        for _ in range(steps):
            d = (rng.normal(size=5) + 1j * rng.normal(size=5)) @ self.free * step
            new = score(z + d)
            if new > best:
                z, best, miss = z + d, new, 0
            else:
                miss += 1
                step = step * .8 if miss % 25 == 0 else step
            if best > goal - 3e-3:
                break
        return z, best


def boost(z):
    return lt.boost(cc.boost(z))


def value(c, z, fine=False):
    """Coupling I at z (complex for four fields, modulus for five)."""
    if isinstance(c, lt.Four):
        return complex(c.value(boost(z), (8, 14) if fine else (6, 10)))
    return abs(c.value(boost(z), (4, 18, 16, 12) if fine else (4, 12, 10, 8))[0])


# ------------------------------------------------------------------ tests 1 and 2
def spectrum(s, points):
    gi, g, f, out = np.array(s.st.gi, float), s.st.g, s.st.rule[0], {}
    y = s.st.rule and points["generic"].y6 / 6
    out["two methods agree"] = s.agree
    out["F.F, F.h, k_Y / k_2"] = [f @ g @ f, f @ g @ s.st.h, y @ g @ y]
    rng = np.random.default_rng(0).normal(size=(200, 14))
    for name, p in points.items():
        q = np.array([[*x.q] for x in p.fields] + [[*r] for r in p.gauginos if any(r)], float) / 6
        n = np.array([x.n for x in p.fields] + [k for r, k in p.gauginos.items() if any(r)], float)
        t = n @ q
        a = n @ (q @ gi @ rng.T) ** 3
        b = np.einsum("ai,ij,aj->a", rng, gi, rng) * (rng @ gi @ t)
        c = s5.certificate(p)
        out[name] = {
            "Weyl fermions, vectors": [int(sum(x.n for x in p.fields) + p.gauginos.total()),
                                       int(p.gauginos.total())],
            "content": sm.names(p.content()), "factors": sm.factors(p),
            "one axion: Tr (x.q)^3 / (x.x Tr x.q) (1/4), error": [
                (a @ b) / (b @ b), abs(a - b / 4).max() / abs(a).max()],
            "D = 0, standard sign, all neutral fields on: rank": c["rank"],
            "c > 0": str(c["with FI term"]["c"])}
    return out


def first_order(t):
    """Order-1 up entries with H_u = HU: (Q, u, vev)."""
    q, u, h = t.m.m["Q"], t.m.m["u"], t.m.lower[HU]
    return {"top 28": ((q[0], u[1], h), (28,)), "top 27": ((q[0], u[2], h), (27,)),
            "charm 28": ((q[1], u[0], h), (28,)), "charm 27": ((q[2], u[0], h), (27,))}


def symmetry(t):
    out, slope, h = {}, {}, 1e-3
    for k, x in first_order(t).items():
        c, zero = t.coupling(*x), np.zeros(8, complex)
        i0 = value(c, zero, True)
        d = np.array([[(value(c, h * k * v, True) - value(c, -h * k * v, True)) / 2 / h
                       for k in (1, 1j)] for v in t.free])
        slope[k] = (d[:, 0] - 1j * d[:, 1]) / 2 @ t.free
        out[k] = {"kind": c.kind, "|I| at z = 0": abs(i0), "|slope|, |conjugate slope|": [
            np.linalg.norm(slope[k]), np.linalg.norm((d[:, 0] + 1j * d[:, 1]) / 2)],
            "closure": c.closure}
    a, b = slope["charm 28"], slope["charm 27"]
    diff = a - b
    out["charm 28 - charm 27 = K na: |K|, error"] = [abs(diff @ t.na), np.linalg.norm(
        diff - (diff @ t.na) * t.na)]
    out["rank of the lifted vectors"] = int(np.linalg.matrix_rank(t.lift))
    out["doublets under a, b: number of neutral fields"] = [[sum(abs(abs(
        2 * np.array(x.q) @ t.lat.gi @ np.array(r) / 36) - 1) < 1e-6 for x in t.m.n)]
        for r in (ALPHA, BETA)]
    return out, slope


# ------------------------------------------------------------------ test 3
class Vacuum:
    def __init__(self, t):
        self.t, n = t, t.m.n
        self.q = np.array([n[k].q for k in SET], float)
        self.xi = np.array(t.p.T, float) / 48 / PI**2
        self.mon = {i: mo for i, x in enumerate(n) if (mo := sorted(sv.monomials(
            n, SET, (x,), 5), key=lambda y: (len(y), y)))}
        assert set(self.mon) == {4, 20, 26, 38} and not sv.monomials(n, SET, (), 6)
        self.engine = {(i, mo): t.coupling((n[i],), mo) for i, l_ in self.mon.items()
                       for mo in l_ if len(mo) < 5}
        self.engine = dict(self.engine)

    def coefficients(self, z, rng, g=1.35):
        """SU(2)_a makes the couplings of 26 equal to those of 20 at z = 0, and those of 4 and 38
        invariants; F of 38 = 0 then repeats F of 4 = 0. Away from z = 0 that is one condition on
        z, which needs couplings of order 5: assumed, not checked."""
        def noise():
            return complex(*rng.normal(size=2)) / 2**.5
        base = [SIX * noise() for _ in range(3)]
        five = SIX * noise()
        big = {4: [five, -five], 20: base, 26: base}
        out = {}
        for i in (4, 20, 26):
            c = [value(self.engine[i, mo], z) for mo in self.mon[i] if len(mo) < 5]
            c += [x * (1 + TIE * noise()) for x in big[i]]
            out[i] = [(mo, g * (g / 2 / PI) ** (len(mo) - 2) * x)
                      for mo, x in zip(self.mon[i], c, strict=True)]
        return out

    def solve(self, co, rng, tries=6, small=None):
        """F = D = 0; the solution with the smallest largest vev. small: |vev 27| / |vev 28|."""
        n, at = len(SET), {k: i for i, k in enumerate(SET)}
        scale = np.array([1e2, 1e3, 1e3])

        def res(y):
            f = y[:n] + 1j * y[n:]
            r = scale * [sum(c * np.prod([f[at[j]] for j in mo]) for mo, c in e)
                         for e in co.values()]
            d = (self.q.T @ abs(f) ** 2 + self.xi) * 2
            more = [] if small is None else [abs(f[at[27]]) - small * abs(f[at[28]])]
            return np.r_[r.real, r.imag, d, more]
        best = None
        for _ in range(tries):
            ends = [linprog(-c, A_eq=self.q.T, b_eq=-self.xi, bounds=[(1e-5, .08)] * n).x
                    for c in rng.exponential(size=(2, n)) * [[1], [-1]]]
            f = np.sqrt(rng.dirichlet([1, 1]) @ ends) * np.exp(2j * PI * rng.random(n))
            s = least_squares(res, np.r_[f.real, f.imag], xtol=1e-15, ftol=1e-15, gtol=1e-15,
                              max_nfev=500)
            f = s.x[:n] + 1j * s.x[n:]
            if s.cost < 1e-20 and abs(f).min() > .002 and (
                    best is None or abs(f).max() < abs(best).max()):
                best = f
        return best


# ------------------------------------------------------------------ test 4
def setup_forces():
    import e6_high_scale as hs
    from e6_charm_running import HIGGS, OCT, SMF, TRI, XY, susy
    hs.FULL = susy([*SMF, *HIGGS, OCT, OCT, TRI, TRI, XY, (1, -2, 1, 3), (1, 2, 1, 3)])
    hs.PART |= {"D": np.array([4 / 15, 0, 2 / 3]), "sD": np.array([2 / 15, 0, 1 / 3])}
    return hs


def heavy(pairs):
    """Shift of 1/alpha at M_s from the pairs D (first list) and H L (second) below M_s."""
    unit = np.array([2 / 5, 0, 1]), np.array([3 / 5, 1, 0])
    return -sum(u * math.log(max(5.27 / 12.2 / m, 1.)) for u, ms in zip(unit, pairs, strict=True)
                for m in ms) / 2 / PI


class Forces:
    """d12, d32, 1/alpha_2, g_st, M_s on a grid of m_S and of the four factors (octets, triplets,
    pair, D), in log_3; quadratic in the factors at each m_S."""

    def __init__(self, shift):
        hs, self.x = setup_forces(), np.linspace(math.log(1e8), math.log(1e15), 36)
        self.u = np.array(list(itertools.product((-1, 0, 1), repeat=4)), float)
        self.v = np.full((len(self.x), len(self.u), 5), np.nan)
        for i, x in enumerate(self.x):
            for j, u in enumerate(self.u):
                f = dict(zip((*EX, "D", "sD"), 3 ** u[[0, 0, 1, 1, 2, 3, 3]], strict=True))
                r = hs.run(math.exp(x), 1.3, f, shift=shift)
                if r:
                    self.v[i, j] = [r[k] for k in ("d12", "d32", "1/alpha_2", "g_st", "M_s")]

    @staticmethod
    def basis(u):
        i, j = np.triu_indices(4)
        return np.column_stack([np.ones(len(u)), u, u[:, i] * u[:, j]])

    def box(self, d, n=20000):
        """m_S free, chosen for the smallest largest miss: equal masses, and over the box (masses
        evenly spread in logarithm; two octets, triplets and D count as their mean)."""
        s = np.random.default_rng(1).uniform(-1, 1, (n, 6)) @ np.array(
            [[.5, 0, 0, 0], [.5, 0, 0, 0], [0, .5, 0, 0], [0, .5, 0, 0], [0, 0, 1, 0],
             [0, 0, 0, 1]])
        s = np.vstack([np.zeros(4), self.u, s])
        best, at = np.full(len(s), 99.), np.zeros((len(s), 3))
        for x, v in zip(self.x, self.v, strict=True):
            ok = np.isfinite(v[:, 0])
            if ok.sum() < len(ok):
                continue
            c = np.linalg.lstsq(self.basis(self.u), v[:, :2], rcond=None)[0]
            m = self.basis(s) @ c - np.array(d[:2])
            w = abs(m).max(1)
            k = w < best
            best[k], at[k] = w[k], np.c_[np.full(k.sum(), math.exp(x)), m[k]]
        j = best.argmin()
        return {"equal masses: miss 1/alpha_1, 1/alpha_3, m_S": [*at[0, 1:], at[0, 0]],
                "smallest largest miss in the box": best[j], "there: m_S, misses": at[j],
                "factors (octets, triplets, pair, D)": 3 ** s[j],
                "share of the box below 2": float((best[82:] < 2).mean())}

    def gravitino(self, d, fix, quark=.2):
        """Hidden SU(2), one flavour: W = Lambda^5 / qq, qq = (quark / sqrt(alpha'))^2, for equal
        masses: [(m_S, m_3/2)] wherever the forces stay weak."""
        out = []
        for x, v in zip(self.x, self.v[:, 40], strict=True):
            if np.isfinite(v[0]):
                inv = v[2] / 2 + (fix[0] + d[2] - fix[1] - d[3]) / 4 / PI
                lam = v[4] * math.exp(-2 * PI * inv / 5)
                out.append([math.exp(x), lam**5 / (quark * v[3] * 1.22e18) ** 2 / 2.435e18**2,
                            inv])
        return out


# ------------------------------------------------------------------ modes
def rnd(x):
    return json.loads(json.dumps(x, default=lambda y: [y.real, y.imag] if np.iscomplexobj(y)
                                 and np.ndim(y) == 0 else y.tolist() if hasattr(y, "tolist")
                                 else str(y)), parse_float=lambda y: float(f"{float(y):.5g}"))


def load(folder):
    folder = Path(folder)
    file = folder / "torus_3_0.pkl"
    if file.exists():
        t = pickle.loads(file.read_bytes())
        t.lat.vh, t.at = t5_vh(), {id(x): i for i, x in enumerate(t.f)}
        return t
    (_, s), = sm.load(folder, [(3, 0)])
    rational, point = s.point(), s.point(s.w.generic())
    t = Torus(s, rational, point)
    t.points = {"rational": rational, "generic": point}
    form, base = s.orb.gram_l - s.orb.gram_r, s.orb.I.basis
    gi = sp.Matrix(s.orb.I.G.tolist()).inv()

    def vector(r):
        return sp.Matrix([[round(float(x)) for x in r]]) * gi * base
    a, b = s.st.simple[point.rule[1]]
    rows = [vector(a), vector(a) + 2 * vector(b), vector(point.rule[3]),
            sp.Matrix([[round(float(x)) for x in point.y6]]) * base,
            vector(s5.hidden_roots(point)[0])]
    norm = [(v * form * v.T)[0] for v in rows]
    assert norm == [1, 3, 1, 60, 2]
    rows = [v / sp.sqrt(n) for v, n in zip(rows, norm, strict=True)]
    frame = th.orthogonal(base, form)
    orbit = {g: th.Orbit(s.orb, g, rows, frame) for g in (1, 2, 3)}
    t.fix = {g: th.fixed(orbit[g]) for g in (1, 3)}
    t.kernel = th.Kernel(orbit[2], (6, 10, 3.))
    t.form, t.orb = form, s.orb
    t.frame = th.Model.frame_n(t, t.kernel.o.m)
    assert abs(t.frame @ t.frame.T - t.kernel.maj0).max() < 1e-9
    t.turn = t.align(gi * base / 6)
    t.lat.vh = None
    file.write_bytes(pickle.dumps(t))
    t.lat.vh = t5_vh()
    return t


def setup(t):
    b1, d1 = t.kernel.common()
    b, d = t.kernel.integral()
    sym, slope = symmetry(t)
    beta = [t.fix[1][0][0] + t.fix[3][0][0] + b1 + x for x in (0, b[1], b[2])]
    return {"spectrum": spectrum(t.s, t.points), "symmetry": sym, "slopes": slope,
            "b / k of colour, weak, Y: partition function, spectrum": [beta, th.Model.beta(
                t.points["rational"], t.s.st.gi)],
            "Delta / k at the rational point: theta, theta^3, theta^2 (colour, weak, Y)": [
                t.fix[1][1][:4], t.fix[3][1][:4], [d1, d1 + d[1], d1 + d[2]]],
            "delta_12, delta_32 at the rational point": th.delta(d)}


def low_energy(t, z, f, ups, g):
    v = dict(zip(SET, abs(f), strict=True))
    i = {k: abs(value(c, z)) for k, c in ups.items()}
    y = [g * g / 2 / PI * math.hypot(i[f"{k} 28"] * v[28], i[f"{k} 27"] * v[27])
         for k in ("top", "charm")]
    return {"|I|": i, "y_t, y_c at M_s": y, "y_c / y_t": y[1] / y[0]}


def judge(t, vac, z, rng, ups, small=None, tries=6):
    """Solve at z and measure everything; None without a vacuum."""
    f = vac.solve(vac.coefficients(z, rng), rng, tries, small)
    if f is None:
        return None
    n, v = t.m, dict(zip(SET, abs(f), strict=True))
    d, light = t.thresholds_at(z), t.light(z)
    pair = [abs(value(t.coupling((n.m[a][0], n.flip[a, b][j]), (2, 29)), z)) * v[2] * v[29]
            * 1.4**2 / 2 / PI for a, b, j in (("D", "d", 3), ("H", "L", 2))]
    six = 3 * .2**6                                     # order 6: v^6 with a guessed coefficient
    out = {"|z|": np.linalg.norm(z), "z": z, "|vevs|": abs(f), "lightest state": light,
           "thresholds (12, 32, hidden, weak)": d, "heavy pairs D, H L of order 2": pair}
    force = Forces(heavy([[max(p, 1e-6), six] for p in pair]))
    out["box, m_S free"] = b = force.box(d)
    fix = t.fix[1][1][4] + t.fix[3][1][4], t.fix[1][1][2] + t.fix[3][1][2]
    got = force.gravitino(d, fix)
    k = max(range(len(got)), key=lambda i: got[i][1] / got[i][0])
    out["largest m_3/2 / m_S with weak forces: m_S, m_3/2, 1/alpha_h"] = got[k]
    g = float(np.interp(math.log(b["equal masses: miss 1/alpha_1, 1/alpha_3, m_S"][2]), force.x,
                        np.nan_to_num(force.v[:, 40, 3])))
    out |= {"g_st": g, "lightest / (g_st x largest vev)": light / g / abs(f).max(),
            "lightest / (g_st x vevs 27, 28)": light / g / math.hypot(v[27], v[28])}
    return out | low_energy(t, z, f, ups, g)


def vacua(t, n=16):
    vac, out = Vacuum(t), []
    ups = {k: t.coupling(*x) for k, x in first_order(t).items()}
    rng = np.random.default_rng(1)
    for i in range(n):
        z = t.climb(rng, (.45, .7, 1., 1.4)[i % 4])[0]
        r = judge(t, vac, z, rng, ups)
        out.append(r and rnd(r))
        print(json.dumps(out[-1]), flush=True)
    return out


def charm(t, n=8, zero="charm 28", seed=2):
    """Points where the entry `zero` vanishes and every state weighs 0.31, if possible;
    vev 27 = 0.1 x vev 28."""
    vac, out = Vacuum(t), []
    ups = {k: t.coupling(*x) for k, x in first_order(t).items()}
    rng = np.random.default_rng(seed)
    for i in range(n):
        z, _ = t.climb(rng, (.6, .9, 1.2)[i % 3], .33, ups[zero], 500)
        r = judge(t, vac, z, rng, ups, .1, 12)
        out.append(rnd(r or {f"no vacuum; lightest, |{zero}|": [
            t.light(z), abs(value(ups[zero], z))]}))
        print(json.dumps(out[-1]), flush=True)
    return out


def swap(t):
    """The same with the names exchanged: Q0 u is the charm and the top comes from Q1 u0, Q2 u0."""
    return charm(t, 10, "top 28", 4)


def order(n, off, on):
    """Least number of vevs among n[on] that completes the product `off` by the rules of
    e6_s5_vacua.monomials; None if no number does; -1 if the solver does not decide."""
    v = np.array([s5.Rules.vector(n[i]) for i in on], float)
    b = np.sum([s5.Rules.vector(x) for x in off], 0) - np.r_[np.zeros(21), 1, 1]
    k = len(on)
    a = np.zeros((23, k + 9))
    a[:, :k] = v.T
    a[14, k] = a[15, k + 1] = 6
    a[range(16, 23), range(k + 2, k + 9)] = -np.array(sv.R6MOD, float)
    rhs = -b
    rhs[14:16] -= 6
    s = milp(np.r_[np.ones(k), np.zeros(9)], constraints=LinearConstraint(a, rhs, rhs),
             integrality=np.ones(k + 9), options={"time_limit": 30}, bounds=Bounds(
                 np.r_[np.zeros(k + 2), np.full(7, -1e4)], np.full(k + 9, 1e4)))
    return round(s.fun) if s.success else None if s.status == 2 else -1


def down(t):
    """y of orders 1 and 2, H_d = cos L3 + sin L4. Every relative phase is left free and the largest
    singular value is bounded by the norm of a row or column: the minima are lower bounds."""
    m, (g, _) = t.m, s5.matter(t.p)
    (q, d, h), (lep, e, h2) = g["Q d L"], g["L e L"]
    assert [t.at[id(x)] for x in h] == [t.at[id(x)] for x in h2]
    every = range(len(m.n))
    out = {f"orders of Q{i} d_j L_k: {name}": [[order(m.n, (a, b, c), on) for c in h] for b in d]
           for i, a in enumerate(q) for name, on in (("vevs SET", SET), ("all neutral", every))}
    out["orders of Q_i u_j H_u: vevs SET, all neutral"] = [
        [[order(m.n, (a, b, m.lower[HU]), on) for b in m.m["u"]] for a in q] for on in (SET, every)]
    ent = {"d": {3: [(1, 1, 32), (2, 1, 31)], 4: [(1, 1, 14), (2, 1, 12)]},
           "e": {3: [(1, 1, 32), (1, 2, 31)], 4: [(1, 1, 14), (1, 2, 12)]}}
    two = {"d": [(1, 5, 28), (2, 5, 27)], "e": [(5, 1, 28), (5, 2, 27)]}           # with vev 23, L4
    side = {"d": (q, d), "e": (lep, e)}
    eng = {(x, k): [(v, t.coupling((side[x][0][i], side[x][1][j], h[k]), (v,))) for i, j, v in w]
           for x, l_ in ent.items() for k, w in l_.items()}
    eng2 = {x: [(v, t.coupling((side[x][0][i], side[x][1][j], h[4]), (23, v))) for i, j, v in w]
            for x, w in two.items()}
    rows, ang = [], np.linspace(0, PI / 2, 2001)[:, None]
    old = json.loads(OUT.read_text())
    for r in old["vacua"] + old["charm"] + old["swap"]:
        if r is None or "z" not in r:
            continue
        z, v = np.array(r["z"]) @ [1, 1j], dict(zip(SET, r["|vevs|"], strict=True))
        y = {k: np.array([abs(value(c, z)) * v[i] for i, c in w]) * r["g_st"]**2 / 2 / PI
             for k, w in eng.items()}
        lo = {x: np.linalg.norm(np.cos(ang) * y[x, 3] - np.sin(ang) * y[x, 4], axis=1)
              for x in "de"}
        y2 = {x: np.linalg.norm([value(c, z) * v[i] for i, c in w]) * v[23] * r["g_st"]**3
              / 4 / PI**2 for x, w in eng2.items()}
        one = np.maximum(lo["d"], lo["e"])
        both = np.max([lo[x] for x in "de"] + [np.sin(ang[:, 0]) * y2[x] for x in "de"], axis=0)
        top = max(r["y_t, y_c at M_s"])
        rows.append({"H_d = L3: down, lepton": [np.linalg.norm(y[x, 3]) / top for x in "de"],
                     "H_d = L4: down, lepton": [np.linalg.norm(y[x, 4]) / top for x in "de"],
                     "order 2, H_d = L4: down, lepton": [y2[x] / top for x in "de"],
                     "least of the larger, over the angle: order 1; orders 1 and 2": [
                         one.min() / top, both.min() / top],
                     "angle": float(ang[both.argmin(), 0])})
    return out | {"y / y_t": rows}


def vectors(t, folder):
    def count(p):
        g = p.gauginos
        return [sum(k for r, k in g.items() if not any(r)), sum(k for r, k in g.items() if any(r))]

    def engine(orb):
        c = [0, 0]
        for (r, w, _), k in orb.sector(0).items():
            if w == (-lab.HALF,) * 4:
                c[any(r)] += k
        return c
    folder = Path(folder)
    start = ss.Start(folder / "orb5.pkl")
    data = pickle.loads((folder / "fields.pkl").read_bytes())["S5c"]
    out = {"(3,0) " + k: count(p) for k, p in t.points.items()}
    out |= {"(3,0) rational, partition function": engine(t.s.orb),
            "S5c rational": count(s5.Point(start, "S5c", data)),
            "S5c with the light Higgs": count(sv.point(folder / "orb5.pkl", folder / "fields.pkl",
                                                      folder / "locus.pkl", "S5c")),
            "S5c rational, partition function": engine(
                ss.neighbour_model(start.orb, s5.CASES["S5c"][0])[1][0])}
    g, old, n = th.num(t.kernel.gram), json.loads(OUT.read_text()), []
    for z in [np.zeros(8)] + [np.array(r["z"]) @ [1, 1j] for r in old["vacua"] + old["charm"]
                              + old["swap"] if r and "z" in r]:
        maj = g @ t.majorant(z) @ g
        u = np.array(fa._lll(maj).tolist(), float)
        x = np.round(th.short(u @ maj @ u.T, np.zeros(10), 8.) @ u)
        q, b = (np.einsum("ni,ij,nj->n", x, a, x) for a in (g, maj))
        n.append(int(((abs(q - 2) < 1e-6) & (b < 7.9)).sum()))
    return out | {"neutral vectors of norm 2 with mass^2 < 5.9, z = 0 and solved points": n}


def main(args):
    t, old = load(args[0]), json.loads(OUT.read_text()) if OUT.exists() else {}
    old[args[1]] = rnd({"setup": setup, "vacua": vacua, "charm": charm, "swap": swap,
                         "down": down,
                         "vectors": vectors}[args[1]](t, *args[2:]))
    OUT.write_text(json.dumps(old, separators=(",", ":")) + "\n")
    print(json.dumps(old[args[1]])[:8000])


if __name__ == "__main__":
    main(sys.argv[1:])
