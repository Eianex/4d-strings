"""Front A-24: the level-one hypercharge theorem in general, its explicit witnesses in the
front-a-19 readings, and the level-six contrast of front-b-41.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-24.md (R2100-...). Issue #605.

The one-line object behind everything is the *charge vector*

    phi_Y = Y + T3 + omega_C,     phi_Y . p = Q + t/3 (mod nothing: exactly),

with T3 the SU(2)_L Cartan vector (b / |b|^2), omega_C the colour coweight that measures the
triality t / 3, and Y the hypercharge vector (Q = T3 + Y). For SU(2)_L at level k2 and SU(3)_C at
level k3 (roots of norm 2/k), the fixed part c = T3 + omega_C has |c|^2 = k2/2 + 2 k3/3, so

    k_Y = 2 |phi_Y|^2 - k2 - 4 k3 / 3                                         (R2100)

whenever Y commutes with SU(3) x SU(2). Integer colourless charges plus one Standard-Model quark
put phi_Y in the gauge lattice (the dual of the charge lattice of the whole string spectrum); if
that lattice is even, 3 k_Y + 3 k2 + 4 k3 = 0 (mod 12), Schellekens' condition. At level one:
k_Y in 5/3 + 4N, and 5/3 forces the X boson (R2101). The E8 check (``e8_census``) enumerates every
phi in E8 with the SM projections. ``level_one_witnesses`` finds the fractionally charged
colourless states of the front-a-19 product readings (R2102). ``LevelSix`` checks the level-six
side on the line lattices of front-b-41 (R2103-R2104).
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as Fr

import numpy as np

# ================================================================ R2100: the norm formula


def c_norm(k2: Fr, k3: Fr) -> Fr:
    """|T3 + omega_C|^2 = k2/2 + 2 k3/3 (roots of norm 2/k: |T3|^2 = 1/|b|^2 = k2/2;
    |omega_C|^2 = (k3)^2 |lambda_1|^2 = k3^2 (2/(3 k3)) = 2 k3/3)."""
    return Fr(k2) / 2 + Fr(2) * Fr(k3) / 3


def ky_from_phi(phi2: Fr, k2: Fr = Fr(1), k3: Fr = Fr(1)) -> Fr:
    """k_Y = 2 |phi_Y|^2 - k2 - 4 k3/3 (level one: 2 |phi_Y|^2 - 7/3)."""
    return 2 * Fr(phi2) - 2 * c_norm(k2, k3)


def schellekens_ok(k_y: Fr, k2: Fr = Fr(1), k3: Fr = Fr(1)) -> bool:
    """3 k_Y + 3 k2 + 4 k3 = 0 (mod 12): |phi_Y|^2 even in R2100."""
    x = 3 * Fr(k_y) + 3 * Fr(k2) + 4 * Fr(k3)
    return x.denominator == 1 and x.numerator % 12 == 0


def allowed_ky(k2: int = 1, k3: int = 1, n_max: int = 4) -> list[Fr]:
    """The k_Y allowed by an even gauge lattice: |phi_Y|^2 in 2N, at least |c|^2."""
    c2 = c_norm(k2, k3)
    out, n = [], 0
    while len(out) < n_max:
        n += 1
        if 2 * n >= c2:
            out.append(ky_from_phi(Fr(2 * n), k2, k3))
    return out


def x_norm(k: Fr, k_y: Fr | None = None) -> Fr:
    """|x_X|^2 of the charge vector with the charges of the X boson, (3, 2)_{-5/6}, for
    k2 = k3 = k: colour weight 2/(3k), doublet weight 1/(2k), hypercharge (5/6)^2 / |Y|^2 =
    25/(18 k_Y). With k_Y = 5k/3 the sum is 2/k, the norm of a root of level k."""
    k = Fr(k)
    k_y = Fr(5) * k / 3 if k_y is None else Fr(k_y)
    return Fr(2) / (3 * k) + Fr(1) / (2 * k) + Fr(25) / (18 * k_y)


# ================================================================ R2101: the E8 census


def e8_vectors(max_norm: int = 8) -> np.ndarray:
    """Every vector of E8 (even coordinate sum, all integer or all half-integer) with norm
    at most max_norm (ortho coordinates)."""
    r = int(np.floor(np.sqrt(max_norm)))
    ints = np.array(list(itertools.product(range(-r, r + 1), repeat=8)), dtype=float)
    hs = np.arange(-r - 0.5, r + 1.0, 1.0)
    halves = np.array(list(itertools.product(hs, repeat=8)), dtype=float)
    out = []
    for v in (ints, halves):
        v = v[(np.rint(v.sum(1)) % 2 == 0) & ((v * v).sum(1) <= max_norm + 1e-9)]
        out.append(v)
    return np.vstack(out)


# SU(5) inside E8 in the standard frame: e_i - e_j, i, j in 0..4
E8_A1 = np.array([1.0, -1, 0, 0, 0, 0, 0, 0])      # colour a1
E8_A2 = np.array([0.0, 1, -1, 0, 0, 0, 0, 0])      # colour a2
E8_B = np.array([0.0, 0, 0, 1, -1, 0, 0, 0])       # SU(2)_L root b


def sm_c(a1: np.ndarray, a2: np.ndarray, b: np.ndarray) -> np.ndarray:
    """c = b/2 + (a1 + 2 a2)/3 (level one), so phi_Y = c + Y."""
    return b / 2 + (a1 + 2 * a2) / 3


def e8_census(max_norm: int = 8, a1=E8_A1, a2=E8_A2, b=E8_B) -> dict:
    """Every phi in E8 with phi.a1 = c.a1, phi.a2 = c.a2, phi.b = c.b (i.e. Y = phi - c commutes
    with SU(3) x SU(2)): Counter over k_Y, and for |phi|^2 = 2 whether r_X = a1 + a2 - phi is a
    root completing A2 + A1 to A4 (Cartan determinant 5) with charges (3, 2)_{-5/6}."""
    v = e8_vectors(max_norm)
    c = sm_c(a1, a2, b)
    want = np.array([c @ a1, c @ a2, c @ b])
    sel = v[np.all(np.abs(v @ np.vstack([a1, a2, b]).T - want) < 1e-9, axis=1)]
    ky = Counter()
    su5 = []
    for phi in sel:
        n2 = Fr(round(phi @ phi))
        ky[ky_from_phi(n2)] += 1
        if n2 == 2:
            y = phi - c
            rx = a1 + a2 - phi
            simple = np.vstack([a2, a1, -rx, -b])     # chain a2 - a1 - (-r_X) - (-b)
            cart = simple @ simple.T
            su5.append({"rx2": round(rx @ rx, 9), "Y_rx": round(y @ rx, 9),
                        "T3_rx": round(b @ rx / 2, 9), "colour": (round(a1 @ rx), round(a2 @ rx)),
                        "det": round(np.linalg.det(cart)),
                        "is_A4": bool(np.allclose(cart, 2 * np.eye(4) - np.eye(4, k=1)
                                                  - np.eye(4, k=-1)))})
    return {"ky": ky, "su5": su5}


# ================================================================ R2102: the front-a-19 witnesses


def level_one_witnesses(key: str = "E8^3/a", ci: int = 1, wi: int = 2) -> list[dict]:
    """For every anomaly-free three-family hypercharge of the product reading (ci, wi) of the
    front-a-19 model `key`: k_Y, |phi_Y|^2 (quark triality from the net doublet Q), whether
    phi_Y is in K (the left lattice) and phi_Y.V, and the colourless massless net states with
    fractional Q = T3 + Y: Counter over (sector, 2 T3_max, Y, |p|^2, hidden factors charged)."""
    from strings4d import front_a14 as h
    from strings4d import front_a16 as F
    from strings4d import front_a17 as G
    from strings4d import front_a21 as W
    from strings4d import front_a23 as H

    e = G.make_engine(key)
    a = F.chiral_lifts(e, 1)[0]
    s = e.spectrum(tuple(a))
    grp = F.Group.of(e, s.roots)
    kb = W.left_lattice(e)
    sc, sw = grp.factors[ci][1], grp.factors[wi][1]
    a1, a2, b = sc[0], sc[1], sw[0]
    cpr = grp.factors[ci][2]
    hidden = [(n, f[0], f[2]) for n, f in enumerate(grp.factors) if n not in (ci, wi)]
    good = F.good_hypercharges(e, s, (a1, a2), b)
    out = []

    def fr(x, den=1000):
        return Fr(float(x)).limit_denominator(den)

    for x in good:
        if h.sm_net_families(x["charges"]) != G.SM3:
            continue
        y = x["y"]
        tq = None
        for cnt in s.net.values():
            for lab in cnt:
                p = np.array(lab, float) / F.SCALE
                if (round(p @ b) == 1 and abs(p @ y - 1 / 6) < 1e-9
                        and np.linalg.norm(cpr @ p) > 1e-9):
                    tq = round(p @ (a1 + 2 * a2)) % 3
        ca, cb = (a1, a2) if tq == 1 else (a2, a1)
        phi = y + b / 2 + (ca + 2 * cb) / 3
        rows = Counter()
        for k, cnt in s.net.items():
            for lab, m in cnt.items():
                p = np.array(lab, float) / F.SCALE
                if np.linalg.norm(cpr @ p) > 1e-9:
                    continue
                qv = p @ b / 2 + p @ y
                if abs(qv - round(qv)) < 1e-6:
                    continue
                hid = tuple(t for n, t, pr in hidden if np.linalg.norm(pr @ p) > 1e-9)
                rows[(k, round(p @ b), fr(p @ y), fr(p @ p), hid)] += m
        out.append({"kY": x["kY"], "phi2": fr(phi @ phi), "phi_in_K": H.in_lattice(kb, phi),
                    "phi_V": fr(phi @ s.v), "two_phi_in_K": H.in_lattice(kb, 2 * phi),
                    "fractional": rows, "y": y, "phi": phi})
    return out


# ================================================================ R2103-R2104: level six


class LevelSix:
    """The colour reading of front-b-41 on the line lattice of a D_1 = 3 model: SU(2)_L on line
    i (singlet weight a), SU(2)_R on line j (singlet b), SU(3)_C on the third line l.
    Charges are functionals on the charge coordinates (I* = Z^6); levels via Lines.level."""

    def __init__(self, ln, frame=(0, 1, 0, 0)):
        import sympy as sp
        self.sp = sp
        self.ln = ln
        self.i, self.j, self.a, self.b = frame
        self.l = 3 - self.i - self.j
        others = [[w for n, w in enumerate(ln.weights[x]) if n != s]
                  for x, s in ((self.i, self.a), (self.j, self.b))]
        self.cl, self.cr = (o[0] - o[1] for o in others)
        self.colour_roots = [w - v for w, v in itertools.combinations(ln.weights[self.l], 2)]

    def t3(self, c, q):
        return self.ln.dot(q, c) / self.ln.dot(c, c)

    def bl(self, q):
        """Colour reading of R2022: B - L = -(t_L + t_R)/3."""
        return -(self.ln.t(self.i, q, self.a) + self.ln.t(self.j, q, self.b)) / 3

    def y(self, q):
        return self.t3(self.cr, q) + self.bl(q) / 2

    def q_em(self, q):
        return self.t3(self.cl, q) + self.y(q)

    def omega(self, q):
        """t_C / 3 with t_C = lambda_8 of the colour line (= 1 mod 3 on its weights)."""
        return self.ln.t(self.l, q, 0) / 3

    def phi(self, q):
        """phi_Y . q = Q + t_C/3."""
        return self.q_em(q) + self.omega(q)

    def levels(self) -> dict:
        ln = self.ln
        k2 = ln.level(lambda q: self.t3(self.cl, q))
        r = self.colour_roots[0]
        k3 = ln.level(lambda q: self.t3(r, q))
        ky = ln.level(self.y)
        phi2 = ln.level(self.phi) / 2
        return {"k2": k2, "k3": k3, "kY": ky, "phi2": phi2,
                "formula": 2 * phi2 - k2 - self.sp.Rational(4, 3) * k3}

    def commutes(self) -> bool:
        """Y annihilates the SU(2)_L root and the colour roots."""
        return all(self.y(r) == 0 for r in (self.cl, *self.colour_roots))

    def x_type(self) -> list:
        """Family charges (sector 1) with the X-boson charges: colour triplet, SU(2)_L doublet
        component with T3 = +1/2 and Y = -5/6. Returns [(q, |q|^2, trialities, q in I*)]."""
        out = []
        for q in self.ln.fam:
            if self.t3(self.cl, q) == self.sp.Rational(1, 2) and \
                    self.y(q) == -self.sp.Rational(5, 6):
                out.append((q, self.ln.dot(q, q), self.ln.triality(q),
                            all(x.is_integer for x in q)))
        return out


def level_six_reports(names=("M24 on N(A1^24)", "N(D4^6)"), frames=None) -> dict:
    """{model: [per frame: levels, commutes, integral on every sector, x-type vectors]}."""
    from strings4d import front_b25 as f25
    from strings4d import front_b41 as f
    ms = f.models()
    out = {}
    for name in names:
        m = ms[name]
        a = next(iter(f25.chiral_shifts(m).values()))
        ln = f.model_lines(m, a)
        rows = []
        for fr in (frames or [(0, 1, 0, 0)]):
            L6 = LevelSix(ln, fr)
            rows.append({"frame": fr, "levels": L6.levels(), "commutes": L6.commutes(),
                         "integral": ln.integral_on_cosets(L6.phi),
                         "x_type": L6.x_type()})
        out[name] = rows
    return out


__all__ = ["E8_A1", "E8_A2", "E8_B", "LevelSix", "allowed_ky", "c_norm", "e8_census",
           "e8_vectors", "ky_from_phi", "level_one_witnesses", "level_six_reports",
           "schellekens_ok", "sm_c", "x_norm"]
