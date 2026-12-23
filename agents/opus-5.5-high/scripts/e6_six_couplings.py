"""S5c: the eighteen couplings of order 5 of W, the condition on the plane-3 moduli, and the forces.

Each coupling is one field of theta^2 and four of theta: genus one, as the up couplings, but the
picture changes sit in planes 2 and 3 instead of 1 and 3.
`Plane2`   the coupling at any plane-3 point (engine of e6_down_leptons_s5c: 24 choices of the D4
           classes of the twist fields give one product of exponentials each).
`closed`   second method: the closed formula with both currents as exponentials (e6_top_s5c); only
           for the couplings that do not vanish at the rational point.
At the rational point the level-2 SU(3) that permutes (7 8 9), (21 23 25), (22 24 26), (27 28 29)
is a gauge group, with the simple roots N1, N2 in N. Its Weyl group fixes the relative signs:
     c_abc(z) = sign(abc) x F(z moved by the permutation),    one function F for each sextet.
The sextet k has the third pair of fields 5 33, 6 31 or 20 35. `gap` is 1 + R, with
     R = c_102 c_021 c_210 / (c_012 c_120 c_201);   F = 0 at order 4 asks for R = -1.
`masses`   light untwisted states of a charge at a point (exact lattice list).
Run: python FILE TORUS.pkl couplings|region|vacua|yukawas [--save]
     TORUS.pkl as in e6_v18_forces.py; with e6_model_s5 caches ORB5 for the masses.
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
import e6_thresholds_s5c as th
import e6_top_s5c as t5
import numpy as np
import sympy as sp

PI = math.pi
ROOT = Path(__file__).resolve().parents[1] / "data"
OUT = ROOT / "e6_six_couplings.json"
SING = json.loads((ROOT / "e6_v21_fields.json").read_text())["singlets"]
TRIPLES = (((5, 33), (7, 8, 9), (21, 23, 25)), ((6, 31), (7, 8, 9), (22, 24, 26)),
           ((20, 35), (21, 23, 25), (22, 24, 26)))
G, GBAR = (27, 28, 29), (40, 39, 38)
QUARTIC = {3: 20, 5: 11, 6: 10}                          # W = field x partner x sum_k G_k GBAR_k
STAR = (8, 10, 11, 20, 21, 22, 25, 26, 27, 29, 31, 33, 35, 38, 40)
A2 = np.array([[2, -1], [-1, 2]])
CURRENT = {r: 3**-.5 for r in ((1, 0), (0, 1), (-1, -1))}          # plane-2 current, norm 1
GRID = (4, 14, 12, 10)


# ------------------------------------------------------------------ one coupling
class Plane2(dl.Coupling):
    """f = [theta, theta, theta^2, theta, theta]; plane-3 current on `at`, plane-2 on `cur`."""

    def __init__(self, torus, ids, at=3, cur=2):
        self.t, self.f, self.at = torus, [torus.f[i] for i in ids], at
        f, lat, odd = self.f, torus.lat, [0, 1, 3, 4]
        assert f[2].a == 2 and all(f[i].a % 2 for i in odd)
        assert not any(map(sum, zip(*(x.q for x in f), strict=True)))
        q, r, p = (np.array([[float(z) for z in getattr(x, k)] for x in f]) for k in "qrp")
        self.kl = [dl.d4_class(cc.weight(x)) for x in f]
        height = [round((p[i, 2:] @ cc.CINV).sum() + (0 if any(self.kl[i]) else 3), 3) % 6
                  for i in range(5)]
        table = {a: dl.twisted(a) for a in (1, 3, 5)}
        total = (sum(height[i] for i in odd) + (p[2, 2:] @ cc.CINV).sum()) % 6
        assert abs(total - 3) < 1e-2                                 # the block of plane 1 is odd
        self.even, self.closed = False, []
        fermion = [i for i in odd if i not in (at, cur)][:2]
        for ks in itertools.product(dl.SHIFT, repeat=4):
            if (np.sum(ks, 0) % 2).any():
                continue
            y = p.copy()
            for i, k in zip(odd, ks, strict=True):
                y[i, 2:] = table[f[i].a][next(
                    (c, h) for c, h in table[f[i].a] if c == k and abs(h - height[i]) < .01)]
            if abs(y[:, 2:].sum(0)).max() > 1e-9:
                continue
            for root, c in CURRENT.items():
                a = np.r_[np.array(root) @ A2, np.zeros(4)]
                if abs(a + y.sum(0)).max() < 1e-9 and abs(
                        1 + r[cur, 1] + a @ dl.METRIC @ y[cur]) < 1e-9:
                    self.closed.append((ks, c, right(r, y, fermion, {cur: (1, a), at: (2, 0)}, at)))
        assert self.closed
        left = q @ lat.gi @ q.T / 36
        dict.__init__(self, {"e": 2, "p_N^2": round(2 - left[2, 2]), "left": left,
                             "coefficient": 1., "right": np.zeros((5, 5))})
        self["theta"] = {z: [(0., 0., 1.)] for z in itertools.permutations(odd) if z[3] == 4}
        pn = lat.lift(f[2].a, f[2].q, f[2].p)
        self.pn = next(y for y in lat.coset(pn, 2.01)
                       if abs(y @ lat.gram @ y - 2 + left[2, 2]) < 1e-6)
        self.solve = {z: self.equations(z) for z in self["theta"]}
        self.at_point(torus.generic)
        t5.Patch = dl.Patch
        found, self.closure = t5.patches(self)
        self.phase = {(*k, 4): v.phase for k, v in found.items()}

    def __call__(self, z, grid=GRID):
        return self.value(lt.boost(cc.boost(z)), grid)[0]


def right(r, y, fermion, currents, bare=None):
    """Right exponents; currents: {field: (plane, momentum)}; `bare`: one without exponential."""
    h, y, pic = r.copy(), y.copy(), np.full(5, -1.)
    h[fermion] += .5
    pic[fermion] = -.5
    for i, (plane, a) in currents.items():
        h[i, plane] += 1
        y[i] += a
        pic[i] = 0
    assert abs(h.sum(0)).max() < 1e-9 and abs(y.sum(0)).max() < 1e-9
    m = y @ dl.METRIC @ y.T + h @ h.T - np.outer(pic, pic)
    a, b = fermion
    m[a, b], m[b, a] = m[a, b] - .5, m[b, a] - .5
    np.fill_diagonal(m, 0)
    want = np.full(5, -2.)
    if bare is not None:
        want[bare] = -1
    assert np.allclose(m.sum(1), want)
    return m


def closed(torus, ids, zero=(3, 4)):
    """lt.Five with planes 2 and 3 in the picture changes; the amplitude is the sum of the list."""
    def tables(lat, f, last=(), which=0):
        q, r, p = (np.array([[float(z) for z in getattr(x, k)] for x in f]) for k in "qrp")
        fermion = [i for i in (0, 1, 3, 4) if i not in zero][:2]
        fit = []
        for i in zero:
            fit.append([])
            for plane, cur, lo, cartan in ((1, CURRENT, 0, A2), (2, t5.d4()[1], 2, t5.CARTAN)):
                for root, c in cur.items():
                    a = np.zeros(6)
                    a[lo:lo + len(root)] = np.array(root) @ cartan
                    size = 1 + r[i, plane] + a @ dl.METRIC @ p[i]
                    assert size > -1e-9
                    if size < 1e-9:
                        fit[-1].append((plane, a, c))
        out = [(abs(x[2] * y[2]), right(r, p, fermion, {zero[0]: x[:2], zero[1]: y[:2]}))
               for x, y in itertools.product(*fit)
               if x[0] != y[0] and abs(x[1] + y[1] + p.sum(0)).max() < 1e-9]
        closed.terms = len(out)
        return {"left": q @ lat.gi @ q.T / 36, "coefficient": out[which][0],
                "right": out[which][1]}
    old, out = t5.tables, []
    try:
        for which in range(2):
            t5.tables = lambda *a, which=which, **k: tables(*a, which=which, **k)
            if which == 0 or closed.terms > which:
                out.append(lt.Five(torus, ids, "J"))
    finally:
        t5.tables = old
    return out


# ------------------------------------------------------------------ the family
def reflection(n):
    return np.eye(8) - 2 * np.outer(n, n) / (n @ n)


class Family:
    def __init__(self, path):
        import verify_610_hamiltonian as vh
        self.t = t = pickle.loads(Path(path).read_bytes())
        t.lat.vh = vh
        self.q = np.array([t.f[i].q for i in SING], float)
        self.gi = t.lat.gi
        self.n1, self.n2, self.m = (self.vec(self.q[a] - self.q[b]) for a, b in (
            (7, 8), (8, 9), (5, 6)))
        n3 = self.vec(self.q[7] - self.q[9])
        a, b, c = map(reflection, (self.n1, self.n2, n3))
        self.weyl = {(0, 1, 2): np.eye(8), (1, 0, 2): a, (0, 2, 1): b, (2, 1, 0): c,
                     (1, 2, 0): a @ b, (2, 0, 1): b @ a}
        self.n = np.array([self.n1, self.n2, n3])
        self.f, self.g = {}, {}

    def vec(self, d):
        """N part of the untwisted vector of norm 2 with the charge d/6 and no right momentum."""
        size, lat = 2 - d @ self.gi @ d / 36, self.t.lat
        v = lat.lift(0, tuple(int(x) for x in d), [t5.Fr(0)] * 6)
        return next(y for y in lat.coset(v, size + 1e-3) if abs(
            y @ lat.gram @ y - size) < 1e-6) @ lat.gram @ self.t.e.T

    def ids(self, k, p):
        (h, s), a, b = TRIPLES[k]
        return [SING[i] for i in (h, a[p[0]], s, b[p[1]], G[p[2]])]

    def quintic(self, k, p, z, grid=GRID):
        """Coupling with its sign; p = positions in the three triplets."""
        if k not in self.f:
            self.f[k] = Plane2(self.t, self.ids(k, (0, 1, 2)))
        sign = round(np.linalg.det(np.eye(3)[list(p)]))
        return sign * self.f[k](self.weyl[p].T @ z, grid)

    def quartic(self, i, k, z, n=(8, 14)):
        """i x QUARTIC[i] x G_k GBAR_k."""
        if i not in self.g:
            self.g[i] = lt.Four(self.t, [SING[x] for x in (i, QUARTIC[i], G[0], GBAR[0])])
        p = {0: (0, 1, 2), 1: (1, 0, 2), 2: (2, 1, 0)}[k]
        return self.g[i].value(lt.boost(cc.boost(self.weyl[p].T @ z)), n)

    def gap(self, k, z, grid=GRID):
        c = {p: self.quintic(k, p, z, grid) for p in self.weyl}
        return 1 + c[1, 0, 2] * c[0, 2, 1] * c[2, 1, 0] / (c[0, 1, 2] * c[1, 2, 0] * c[2, 0, 1])

    def second_order(self, k=2, r=.04):
        """F = z S z of the sextet that vanishes at the rational point (least squares)."""
        rng, iu = np.random.default_rng(7), np.triu_indices(8)
        z = rng.normal(size=(42, 8)) + 1j * rng.normal(size=(42, 8))
        z *= r / np.linalg.norm(z, axis=1)[:, None]
        v = np.array([self.quintic(k, (0, 1, 2), x, (4, 12, 10, 8)) for x in z])
        a = z[:, iu[0]] * z[:, iu[1]] * np.where(iu[0] == iu[1], 1, 2)
        c = np.linalg.lstsq(a, v, rcond=None)[0]
        s = np.zeros((8, 8), complex)
        s[iu] = s[iu[::-1]] = c
        return s, np.linalg.norm(a @ c - v) / np.linalg.norm(v)

    def third(self, s):
        """The other two vectors that complete m to a hexagon: (-m +- sqrt(3) r) / 2."""
        w = self.n2 + self.n[2]
        r = (s.real @ w) / np.linalg.norm(s.real @ w)
        return (-self.m + 3**.5 * r) / 2, (-self.m - 3**.5 * r) / 2

    def plane(self, v):
        """Basis of the moduli of the light-Higgs locus with z.v = 0."""
        return np.linalg.svd((self.t.free @ v).conj()[None])[2][1:].conj() @ self.t.free


class Light:
    """Untwisted states of the lattice of charges, N and plane 3."""

    def __init__(self, fam, orb):
        import e6_model_s5 as s5
        import e6_susy_shifts as ss
        self.fam, t = fam, fam.t
        st, o = ss.Start(orb), t.kernel.o
        p, b = ss.neighbour_model(st.orb, s5.CASES["S5c"][0])[0], o.orb.I.basis
        gi = sp.Matrix([[sp.Rational(round(float(x) * 720), 720) for x in r] for r in st.gi])
        self.c = lt.num(gi * st.orb.I.basis * p.inv() / 6)
        self.co = lt.num(b.T * (b * b.T).inv())
        self.u = [(lt.num(u)[0], lt.num(w * o.form * o.m.T)[0]) for u, w in o.classes]
        self.g = t.frame @ np.diag([1.] * 8 + [-1.] * 2) @ t.frame.T
        turn = np.block([[np.eye(8), np.zeros((8, 2))], [np.zeros((2, 8)), t.turn.T]])
        self.basis = np.linalg.inv(self.g) @ t.frame @ turn
        self.charges = {}
        for a, b in itertools.product(STAR, repeat=2):              # exchanged between two vevs
            x, y = t.f[SING[a]], t.f[SING[b]]
            if (x.a, x.b) == (y.a, y.b):
                self.add(fam.q[a] - fam.q[b], f"{a} - {b}")
        for x, _ in t.lifted:
            if x.a == 0:
                self.add(np.array(x.q, float), f"colour {x.colour}, 2 T3 {x.t3}, 6 Y {x.y}")
        self.norm1 = np.array([*(n for _, n in t.lifted), *fam.n, fam.m])

    def add(self, d, name):
        v = d @ self.c
        hit = [c for u, c in self.u if abs((x := (v - u) @ self.co) - np.round(x)).max() < 1e-6]
        if hit:
            self.charges[tuple(d.tolist())] = name, hit[0] @ self.g

    def masses(self, d, point, top=.8):
        """Masses x sqrt(alpha') of the states with charge d/6, below top."""
        _, c = self.charges[tuple(d)]
        q2, b = np.array(d) @ self.fam.gi @ np.array(d) / 36, self.basis @ point
        c = c - np.round(c)
        y = (th.short(b @ b.T, c, 2 - q2 + top**2) + c) @ b
        l2, r2 = (y[:, :8] ** 2).sum(1), (y[:, 8:] ** 2).sum(1)
        level = (2 - q2 - l2 + r2) / 2
        ok = (2 * r2 <= top**2) & (l2 + r2 > 1e-9) & (abs(level - np.round(level)) < 1e-4) & (
            level > -1e-6)
        return np.sort(np.sqrt(2 * r2[ok]))

    def linear(self, point):
        return math.sqrt(2) * np.linalg.norm(self.norm1 @ point[:8, 8:], axis=1).min()

    def lightest(self, point, top=1.):
        best = self.linear(point), "theta^0 or theta^2 state of the rational point"
        for d, (name, _) in self.charges.items():
            m = self.masses(d, point, top)
            if len(m) and m[0] < best[0] - 1e-6:
                best = float(m[0]), name
        return best


# ------------------------------------------------------------------ vacua on z.v = 0
def solve(fam, z, g_st=1.3, seeds=12):
    """F = 0 to order 4 and D = 0 for STAR at fixed moduli; the solution with the smallest largest
    vev. Coefficients in units g_st^2 sqrt(alpha') / 2 pi."""
    import e6_s5c_decision as sd
    from scipy.optimize import least_squares, linprog
    x, at = g_st / 2 / PI, {i: k for k, i in enumerate(STAR)}
    four = {i: [fam.quartic(i, k, z) for k in (0, 2)] for i in QUARTIC}
    five = {(k, p): x * fam.quintic(k, p, z) for k, ps in (
        (0, ((1, 0, 2), (1, 2, 0))), (1, ((1, 0, 2), (1, 2, 0))),
        (2, ((1, 0, 2), (1, 2, 0), (0, 1, 2), (2, 1, 0), (0, 2, 1), (2, 0, 1)))) for p in ps}
    eqs = []
    for i, c in four.items():
        e = [([QUARTIC[i], G[j], GBAR[j]], v) for j, v in zip((0, 2), c, strict=True)]
        if i != 3:
            k = i - 5
            e += [([TRIPLES[k][0][1], 8, TRIPLES[k][2][p[1]], G[p[2]]], five[k, p])
                  for p in ((1, 0, 2), (1, 2, 0))]
        eqs.append(e)
    a, b = TRIPLES[2][1:]
    for slot, ps in ((0, ((1, 0, 2), (1, 2, 0))), (1, ((0, 1, 2), (2, 1, 0))),
                     (2, ((0, 2, 1), (2, 0, 1)))):
        eqs.append([([20, 35, *(y[p[j]] for j, y in enumerate((a, b, G)) if j != slot)],
                     five[2, p]) for p in ps])
    q, n = sd.T.q[sd.S[list(STAR)]].astype(float), len(STAR)

    def res(y):
        f = y[:n] + 1j * y[n:]
        r = np.array([sum(c * np.prod(f[[at[i] for i in mon]]) for mon, c in e) for e in eqs])
        return np.r_[30 * r.real, 30 * r.imag, (q.T @ abs(f)**2 + sd.XI) / 6]
    best = None
    for s in range(seeds):
        rng = np.random.default_rng([1, s])
        ends = [linprog(-c, A_eq=q.T, b_eq=-sd.XI, bounds=[(.002, .12)] * n).x
                for c in rng.exponential(size=(2, n)) * [[1], [-1]]]
        f = np.sqrt(rng.dirichlet([1, 1]) @ ends) * np.exp(2j * PI * rng.random(n))
        got = least_squares(res, np.r_[f.real, f.imag], xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=400)
        f = got.x[:n] + 1j * got.x[n:]
        if got.cost < 1e-16 and abs(f).min() > .01 and (
                best is None or abs(f).max() < abs(best[0]).max()):
            best = f, got.cost
    return best, {"four": four, "five": five}


def pairs(fam, z, f, seed, mode="random"):
    """Masses of the pairs and of the hidden 3 3bar for one draw of the coefficients that are not
    computed (e6_s5c_decision.Model), and the size of W of order 18."""
    import e6_s5c_decision as sd
    m = sd.Model(STAR, seed, -1)
    m.f, m.z = f, fam.t.free @ z
    top = sd.Vevs(sd.T, sd.S[list(STAR)], 9).terms((), 18)
    p = np.array([[t.count(int(sd.S[i])) for i in STAR] for t in top], int)
    return {"masses": {k: sd.sv(m.matrix(*x, top=7)) for k, x in sd.BLOCKS.items()},
            "hidden 3 3bar": abs(m.value(m.terms(sd.MESON, 5), m.f, m.z)),
            "W of order 18, terms of size 1": float(np.sqrt((abs(f)**(2 * p)).prod(1).sum()))}


def balance(s, d, factors=None):
    """m_S = m_3/2 with the thresholds d: g_st, and the misses of 1/alpha_1 and 1/alpha_3."""
    import e6_high_scale as hs
    import e6_v18_forces as vf
    from scipy.optimize import brentq
    vf.content(0)
    unit = {"D": np.array([2 / 5, 0, 1]), "H": np.array([3 / 5, 1, 0])}
    shift = -sum(unit[k[0]] * math.log(max(5.27 / 12.2 / m, 1.)) for k, z in s["masses"].items()
                 for m in z if m) / 2 / PI

    def f(x):
        r = hs.run(math.exp(x), 1.3, factors, shift=shift)
        if r is None:
            return None, None
        lam = vf.lam(r["1/alpha_2"], r["M_s"], d[2], d[3])[0]
        return r, 3 * (lam**8 * s["hidden 3 3bar"] * r["g_st"] * 1.22e18)**(1 / 3) / vf.MP**2
    lo, hi = math.log(1e7), math.log(1e15)
    while hi - lo > 1e-3:
        x = (lo + hi) / 2
        lo, hi = (x, hi) if f(x)[0] is None else (lo, x)
    if math.log(f(hi)[1]) < hi:
        return None
    r, _ = f(brentq(lambda x: math.log(f(x)[1]) - x, hi, math.log(1e16), xtol=1e-3))
    return {"m_S": r["m_S"], "g_st": r["g_st"], "miss 1/alpha_1": r["d12"] - d[0],
            "miss 1/alpha_3": r["d32"] - d[1]}


FACTORS = [dict(zip(("octet 1", "octet 2", "triplet 1", "triplet 2", "(3,2) pair"), (
    a, a, b, b, c), strict=True)) for a, b, c in itertools.product((1 / 3, 3), repeat=3)]


def vacua(fam, rows, seeds=(1, 2, 3), least=.2):
    """Vacuum STAR and forces at the points of `region`. Controlled: lightest state of the torus
    heavier than g_st times the largest vev."""
    out = []
    for row in rows:
        if row["lightest"][0] < least:
            continue
        z = np.array(row["z"][0]) + 1j * np.array(row["z"][1])
        best, c = solve(fam, z)
        new = {k: row[k] for k in ("on", "|z|", "z", "lightest", "thresholds")}
        out.append(new)
        if best is None:
            new["vacuum"] = None
            print(new, flush=True)
            continue
        f, vev = best[0], float(abs(best[0]).max())
        new |= {"|vevs|": abs(f), "cost": best[1], "quartics": {
            k: abs(np.array(v)) for k, v in c["four"].items()}, "forces": []}
        for seed in seeds:
            s = pairs(fam, z, f, seed)
            r = balance(s, row["thresholds"])
            if r is None:
                continue
            t = [balance(s, row["thresholds"], x) for x in FACTORS]
            k = max((i for i in range(len(t)) if t[i]), key=lambda i: t[i]["miss 1/alpha_1"])
            new["forces"].append({"seed": seed, "pairs": s["masses"], "3 3bar": s["hidden 3 3bar"],
                                  "equal masses": r, "best within a factor 3": t[k], "factors":
                                  list(FACTORS[k].values())[::2], "controlled": bool(
                                      row["lightest"][0] > r["g_st"] * vev),
                                  "lightest / (g_st vev)": row["lightest"][0] / r["g_st"] / vev})
        print(new["on"], new["|z|"], row["lightest"][0], "vev", vev, [
            (x["equal masses"], x["best within a factor 3"]["miss 1/alpha_1"], x["controlled"])
            for x in new["forces"]], flush=True)
    return out


def yukawas(fam, rows, tops=3):
    """Up entries that STAR turns on at order 2 (fields 20 and 40), at the points of `vacua` with
    the smallest miss that are controlled: |I|, the two Yukawas at M_s, the lightest exchange."""
    s, s2 = SING[20], SING[40]
    up = [dl.Coupling(fam.t, (a, b, dl.HU, s, s2)) for a, b in ((122, 159), (124, 158))]
    good = [(max(r["best within a factor 3"]["miss 1/alpha_1"] for r in x["forces"]), i)
            for i, x in enumerate(rows) if x.get("forces") and x["forces"][0]["controlled"]]
    out = []
    for _, i in sorted(good, reverse=True)[:tops]:
        x = rows[i]
        z = np.array(x["z"][0]) + 1j * np.array(x["z"][1])
        v = [abs(u.value(lt.boost(cc.boost(z)))[0]) for u in up]
        g = x["forces"][0]["equal masses"]["g_st"]
        a = x["|vevs|"][STAR.index(20)] * x["|vevs|"][STAR.index(40)]
        out.append({"row": i, "|I|": v, "alpha' |s s'|": a, "y(M_s)": [
            g**3 * a * y / 4 / PI**2 for y in v], "second / first": min(v) / max(v)})
        print(out[-1], flush=True)
    return out


# ------------------------------------------------------------------ modes
def rnd(x):
    return json.loads(json.dumps(x, default=lambda y: y.tolist() if hasattr(
        y, "tolist") and not np.iscomplexobj(y) else [y.real, y.imag] if np.ndim(y) == 0 else [
            np.real(y).tolist(), np.imag(y).tolist()]), parse_float=lambda y: float(
                f"{float(y):.5g}"))


def couplings(fam):
    rng, zero, out = np.random.default_rng(4), np.zeros(8), {}

    def draw(r, basis=fam.t.free):
        g = (rng.normal(size=len(basis)) + 1j * rng.normal(size=len(basis))) @ basis
        return r * g / np.linalg.norm(g)
    points = [zero, draw(.2), draw(.5)]
    x = fam.ids(0, (0, 1, 2))
    out["|I| of 5 7 23 29 33 at |z| = 0, 0.2, 0.5: D4 classes"] = [
        abs(Plane2(fam.t, x)(z)) for z in points]
    out["moving the plane-3, plane-2 currents to other fields"] = [
        [abs(Plane2(fam.t, x, a, b)(z)) for z in points] for a, b in ((4, 2), (4, 3))]
    out["closed formula, currents on fields (i, j): terms"] = {str(zero_): [
        [abs(y.value(lt.boost(cc.boost(z)))[0]) for z in points] for y in closed(fam.t, x, zero_)]
        for zero_ in ((3, 4), (0, 1), (0, 3))}
    z = draw(.4)
    out["largest |c / (sign F(moved z)) - constant| of the 18 couplings; closure"] = rows = []
    for k in range(3):
        for p in fam.weyl:
            c = Plane2(fam.t, fam.ids(k, p))
            r = [c(y) / fam.quintic(k, p, y) for y in (z, draw(.6))]
            rows.append([k, list(p), abs(r[0] - r[1]), abs(abs(r[0]) - 1), c.closure])
    s, err = fam.second_order()
    out["sextet 20 35: F = z S z; S^2 / |S|^2 - 1, error of the fit"] = [
        abs(s @ s.conj().T / 441.9**2 - np.eye(8)).max(), err]
    size = np.linalg.svd(s)[1]
    out["|S|"] = [size.min(), size.max()]
    v1, v2 = fam.third(s)
    out["vectors"] = {"n1": fam.n1, "n2": fam.n2, "m": fam.m, "v1": v1, "v2": v2}
    out["|1 + R| at |z| = 0.5 by sextet"] = rows = {}
    for k in range(3):
        rows[str(TRIPLES[k][0])] = {"generic": abs(fam.gap(k, draw(.5)))} | {
            f"{n}.z = 0": abs(fam.gap(k, draw(.5, fam.plane(v)))) for n, v in (
                ("n1", fam.n1), ("m", fam.m), ("v1", v1), ("v2", v2))}
    return out


def region(fam, light, old, draws=60):
    """Points with v.z = 0: lightest state and thresholds (delta_12, delta_32, Delta_h, Delta_w)."""
    rng, rows = np.random.default_rng(3), []
    for i in range(draws):
        name, size = ("v1", "v2")[i % 2], (.5, .6, .7, .8, 1., 1.3)[(i // 2) % 6]
        basis = fam.plane(np.array(old["couplings"]["vectors"][name]))
        zs = [size * y / np.linalg.norm(y) @ basis for y in (
            rng.normal(size=(60 if i % 3 else 400, 3, 2)) @ [1, 1j])]
        z = max(zs, key=lambda y: light.linear(lt.boost(cc.boost(y))))
        p = lt.boost(cc.boost(z))
        d, b, x, h = fam.t.thresholds(p)
        rows.append({"on": name, "|z|": size, "z": z, "lightest": light.lightest(p),
                     "thresholds": [*d, h, h - x[-1] + x[1]], "b": b})
        print(rows[-1]["|z|"], rows[-1]["lightest"], rows[-1]["thresholds"], flush=True)
    return rows


def main(args):
    fam, save = Family(args[0]), "--save" in args
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    if args[1] == "couplings":
        new = {"couplings": couplings(fam)}
    elif args[1] == "region":
        new = {"region": region(fam, Light(fam, args[2]), old)}
    elif args[1] == "vacua":
        new = {"vacua": vacua(fam, old["region"])}
    elif args[1] == "yukawas":
        new = {"yukawas": yukawas(fam, old["vacua"])}
    print(json.dumps(rnd(new))[:6000])
    if save:
        OUT.write_text(json.dumps(old | rnd(new), indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
