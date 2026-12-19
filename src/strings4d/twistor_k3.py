"""R146–R149: twisted elliptic genera of K3 for symplectic automorphisms of order 1, 2, 3, 6
(and 4 as a control), exact. Backs notes/twistor-k3.md.

Method (first principles, no formula copied from tables).  For a symplectic automorphism g
of K3 with isolated fixed points, the twisted-twining elliptic genus

    phi_(r,s)(tau, z) = Tr_{g^r-twisted}( g^s (-1)^F q^{L0 - c/24} y^{J0} qbar^{...} )

localises (Atiyah–Bott; Borisov–Libgober for the orbifold elliptic genus) on the common
fixed points p of g^r and g^s.  If g^r, g^s act on T_p K3 = C^2 as diag(e^{2 pi i w}, e^{-2 pi i w})
with w = alpha*tau + beta, the contribution is

    G(w; tau, z) = theta1(tau, w + z) theta1(tau, w - z) / theta1(tau, w)^2,

an elliptic function of w (periods 1, tau), so (alpha, beta) only matter mod 1.  With
U = e^{2 pi i w}, y = e^{2 pi i z}, q = e^{2 pi i tau} the product formula gives

    G = (1 - (y + 1/y) U + U^2)/(1 - U)^2
        * prod_{n>=1} (1-Uy q^n)(1-U^-1 y^-1 q^n)(1-U y^-1 q^n)(1-U^-1 y q^n)
          / [(1-Uq^n)(1-U^-1 q^n)]^2.

At z = 0, G = 1, so phi_(0,1)(tau, 0) = #Fix(g) = m_1 (topological Lefschetz).  The S-transform
of phi_(0,1) is phi_(1,0) and amounts to w = theta_p -> theta_p * tau (checked in the note).

Coefficients live in Q(omega), omega = e^{2 pi i/3}: all sixth roots of unity are in Z[omega]
(zeta_6 = 1 + omega), so for N | 6 everything is exact.  Order 4 (control) needs i, which we
avoid: for order 4 only the untwisted twining genera (rational) are computed.

Fixed-point data (Nikulin 1979; Garbagnati–Sarti for the orbit structure):
  2A (1^8 2^8): 8 points, g acts by -1.
  3A (1^6 3^6): 6 points, g acts by (omega, omega^-1).
  6A (1^2 2^2 3^2 6^2): 2 points fixed by g (type 1/6(1,5)); 4 more fixed by g^2 only
      (two g-orbits of 2, g^2 acts by omega^{+-1}); 6 more fixed by g^3 only (two orbits of 3).
  4B (1^4 2^2 4^4), control: 4 points fixed by g (type 1/4(1,3)); 4 more fixed by g^2 only.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from math import gcd

# ----------------------------------------------------------------- exact arithmetic in Q(omega)


class Om:
    """a + b*omega with omega^2 = -1 - omega (omega = e^{2 pi i/3}); a, b rational."""

    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, o):
        o = _om(o)
        return Om(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Om(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-_om(o))

    def __rsub__(self, o):
        return _om(o) - self

    def __mul__(self, o):
        o = _om(o)
        # (a + b w)(c + d w) = ac + (ad + bc) w + bd w^2,  w^2 = -1 - w
        ac, bd = self.a * o.a, self.b * o.b
        return Om(ac - bd, self.a * o.b + self.b * o.a - bd)

    __rmul__ = __mul__

    def conj(self):
        # omega-bar = omega^2 = -1 - omega
        return Om(self.a - self.b, -self.b)

    def norm(self) -> Fraction:
        n = self * self.conj()
        assert n.b == 0
        return n.a

    def inv(self):
        n = self.norm()
        c = self.conj()
        return Om(c.a / n, c.b / n)

    def __truediv__(self, o):
        return self * _om(o).inv()

    def iszero(self) -> bool:
        return self.a == 0 and self.b == 0

    def __eq__(self, o):
        o = _om(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def __complex__(self):
        return complex(float(self.a) - 0.5 * float(self.b), float(self.b) * 3**0.5 / 2)

    def __repr__(self):
        return f"({self.a}+{self.b}w)"


def _om(x) -> Om:
    return x if isinstance(x, Om) else Om(x)


def root6(k: int) -> Om:
    """zeta_6^k exactly (zeta_6 = e^{i pi/3} = 1 + omega)."""
    z = Om(1)
    for _ in range(k % 6):
        z = z * Om(1, 1)
    return z


def root_of_unity(frac: Fraction) -> Om:
    """e^{2 pi i frac} for frac with denominator dividing 6."""
    frac = Fraction(frac) % 1
    assert (6 * frac).denominator == 1, "only roots of unity of order | 6"
    return root6(int(6 * frac))


# ------------------------------------------------- truncated series in q^{1/L}, Laurent in y

L = 6  # q exponents are stored in units of 1/L


class Series:
    """Finite sum of c * q^{e/L} y^l with c in Q(omega), truncated at q-exponent < qmax."""

    def __init__(self, qmax: int, terms=None):
        self.qmax = qmax  # in units of 1/L
        self.t: dict[tuple[int, int], Om] = {}
        if terms:
            for k, v in terms.items():
                self.add_term(k[0], k[1], v)

    def add_term(self, e: int, ell: int, c):
        if e >= self.qmax:
            return
        c = _om(c)
        v = self.t.get((e, ell), Om()) + c
        if v.iszero():
            self.t.pop((e, ell), None)
        else:
            self.t[(e, ell)] = v

    @classmethod
    def one(cls, qmax):
        return cls(qmax, {(0, 0): Om(1)})

    def __add__(self, o):
        r = Series(self.qmax, dict(self.t))
        for (e, ell), c in o.t.items():
            r.add_term(e, ell, c)
        return r

    def __sub__(self, o):
        return self + o.scale(-1)

    def scale(self, c):
        c = _om(c)
        return Series(self.qmax, {k: v * c for k, v in self.t.items()})

    def __mul__(self, o):
        r = Series(self.qmax)
        acc: dict[tuple[int, int], Om] = defaultdict(Om)
        for (e1, l1), c1 in self.t.items():
            for (e2, l2), c2 in o.t.items():
                if e1 + e2 < self.qmax:
                    acc[(e1 + e2, l1 + l2)] = acc[(e1 + e2, l1 + l2)] + c1 * c2
        for k, v in acc.items():
            if not v.iszero():
                r.t[k] = v
        return r

    def at_y(self, yval: Om) -> dict[int, Om]:
        """Substitute y -> yval (a root of unity in Q(omega)); returns {q-exponent: coeff}."""
        out: dict[int, Om] = defaultdict(Om)
        for (e, ell), c in self.t.items():
            yp = Om(1)
            base = yval if ell >= 0 else yval.inv()
            for _ in range(abs(ell)):
                yp = yp * base
            out[e] = out[e] + c * yp
        return {e: v for e, v in out.items() if not v.iszero()}

    def iszero(self) -> bool:
        return not self.t

    def min_q(self) -> int:
        return min(e for e, _ in self.t)


def _inv_one_minus(a_e: int, a_l: int, coeff: Om, qmax: int) -> Series:
    """1/(1 - coeff q^{a_e/L} y^{a_l}) as a geometric series (a_e > 0)."""
    assert a_e > 0
    s = Series(qmax)
    k, c = 0, Om(1)
    while k * a_e < qmax:
        s.add_term(k * a_e, k * a_l, c)
        k += 1
        c = c * coeff
    return s


def _one_minus(a_e: int, a_l: int, coeff: Om, qmax: int) -> Series:
    return Series(qmax, {(0, 0): Om(1), (a_e, a_l): -coeff})


def local_G(alpha: Fraction, beta: Fraction, qmax: int) -> Series:
    """G(w) for w = alpha*tau + beta (alpha, beta reduced mod 1; not both 0).
    U = c q^alpha with c = e^{2 pi i beta}."""
    alpha, beta = Fraction(alpha) % 1, Fraction(beta) % 1
    assert (alpha, beta) != (0, 0)
    c = root_of_unity(beta)
    ae = int(alpha * L)
    assert Fraction(ae, L) == alpha
    cinv = c.inv()
    # prefactor (1 - (y + 1/y) U + U^2) / (1 - U)^2
    num = Series(qmax)
    for e, ell, coef in ((0, 0, Om(1)), (ae, 1, -c), (ae, -1, -c), (2 * ae, 0, c * c)):
        num.add_term(e, ell, coef)
    if ae > 0:
        den = _inv_one_minus(ae, 0, c, qmax)
        pre = num * den * den
    else:  # U = c is a nontrivial root of unity: 1/(1 - c)^2 is a number
        inv = (Om(1) - c).inv()
        pre = num.scale(inv * inv)
    s = pre
    n = 1
    while n * L - ae < qmax or n * L < qmax:
        e_plus, e_minus = n * L + ae, n * L - ae  # exponents of U q^n and U^-1 q^n
        for ell in (1, -1):
            s = s * _one_minus(e_plus, ell, c, qmax)
            s = s * _one_minus(e_minus, -ell, cinv, qmax)
        for _ in range(2):
            s = s * _inv_one_minus(e_plus, 0, c, qmax)
            s = s * _inv_one_minus(e_minus, 0, cinv, qmax)
        n += 1
    return s


# --------------------------------------------------------------------- fixed-point data

# For each class: order N and a list of (count, k, theta): `count` points whose stabiliser in
# <g> is generated by g^k, where g^k acts on the tangent plane by
# (e^{2 pi i theta}, e^{-2 pi i theta}).
FIXED_DATA: dict[str, tuple[int, list[tuple[int, int, Fraction]]]] = {
    "2A": (2, [(8, 1, Fraction(1, 2))]),
    "3A": (3, [(6, 1, Fraction(1, 3))]),
    "6A": (6, [(2, 1, Fraction(1, 6)), (4, 2, Fraction(1, 3)), (6, 3, Fraction(1, 2))]),
    "4B": (4, [(4, 1, Fraction(1, 4)), (4, 2, Fraction(1, 2))]),
}

FRAMES: dict[str, dict[int, int]] = {
    "1A": {1: 24},
    "2A": {1: 8, 2: 8},
    "3A": {1: 6, 3: 6},
    "6A": {1: 2, 2: 2, 3: 2, 6: 2},
    "4B": {1: 4, 2: 2, 4: 4},
}


def phi(cls: str, r: int, s: int, qmax: int) -> Series:
    """Twisted-twining genus phi_(r,s): g^r-twisted sector, g^s inserted.  (r, s) != (0, 0)."""
    n, data = FIXED_DATA[cls]
    r, s = r % n, s % n
    assert (r, s) != (0, 0)
    total = Series(qmax)
    for count, k, theta in data:
        if r % k or s % k:
            continue
        alpha, beta = (r // k) * theta, (s // k) * theta
        if cls == "4B" and (Fraction(beta) % 1).denominator == 4:
            raise ValueError("order-4 phases need i; not implemented (control only)")
        total = total + local_G(alpha, beta, qmax).scale(count)
    return total


def phi_twining_rational(cls: str, s: int, qmax: int) -> Series:
    """Untwisted twining genus phi_(0,s) using t = U + 1/U only (rational; works for order 4)."""
    n, data = FIXED_DATA[cls]
    s %= n
    total = Series(qmax)
    for count, k, theta in data:
        if s % k:
            continue
        b = (s // k) * theta % 1
        t = {Fraction(0): 2, Fraction(1, 2): -2, Fraction(1, 3): -1, Fraction(2, 3): -1,
             Fraction(1, 6): 1, Fraction(5, 6): 1, Fraction(1, 4): 0, Fraction(3, 4): 0}[b]
        total = total + _rational_G(Fraction(t), qmax).scale(count)
    return total


def _rational_G(t: Fraction, qmax: int) -> Series:
    """G at U = root of unity with U + 1/U = t (U != 1): only t enters."""
    # (U^2 - (y+1/y)U + 1)/(U-1)^2 = (y + 1/y - t)/(2 - t)
    pre = Series(qmax, {(0, 1): Om(1 / (2 - t)), (0, -1): Om(1 / (2 - t)),
                        (0, 0): Om(-t / (2 - t))})
    s = pre
    n = 1
    while n * L < qmax:
        e = n * L
        # (1 - Uy q^n)(1 - U^-1 y q^n) = 1 - t y q^n + y^2 q^2n, same with y -> 1/y
        for ell in (1, -1):
            s = s * Series(qmax, {(0, 0): Om(1), (e, ell): Om(-t), (2 * e, 2 * ell): Om(1)})
        den = Series(qmax, {(0, 0): Om(1), (e, 0): Om(-t), (2 * e, 0): Om(1)})
        inv = _series_inverse_q(den, qmax)
        s = s * inv * inv
        n += 1
    return s


def _series_inverse_q(s: Series, qmax: int) -> Series:
    """Inverse of a y-independent series with constant term 1."""
    assert s.t.get((0, 0)) == Om(1) and all(ell == 0 for _, ell in s.t)
    coeffs = {e: c for (e, _), c in s.t.items()}
    inv: dict[int, Om] = {0: Om(1)}
    for e in range(1, qmax):
        acc = Om()
        for k in range(1, e + 1):
            if k in coeffs and (e - k) in inv:
                acc = acc + coeffs[k] * inv[e - k]
        inv[e] = -acc
    return Series(qmax, {(e, 0): c for e, c in inv.items() if not c.iszero()})


# ------------------------------------------------ Jacobi forms phi_{0,1}, phi_{-2,1}, E2-type


def phi_m21(qmax: int) -> Series:
    """phi_{-2,1} = -theta1^2/eta^6 = (y - 2 + 1/y) prod (1-yq^n)^2 (1-q^n/y)^2/(1-q^n)^4."""
    s = Series(qmax, {(0, 1): Om(1), (0, 0): Om(-2), (0, -1): Om(1)})
    n = 1
    while n * L < qmax:
        e = n * L
        for _ in range(2):
            s = s * _one_minus(e, 1, Om(1), qmax) * _one_minus(e, -1, Om(1), qmax)
        for _ in range(4):
            s = s * _inv_one_minus(e, 0, Om(1), qmax)
        n += 1
    return s


def phi_01(qmax: int) -> Series:
    """phi_{0,1} = (1/2) * K3 elliptic genus.  Independent route: phi_{0,1} = 4 sum_i
    theta_i(z)^2/theta_i(0)^2, i = 2, 3, 4, with product formulas (half-integer q powers
    cancel between theta_3 and theta_4)."""
    h = L // 2  # q^{1/2} in units of 1/L
    # theta2(z)^2/theta2(0)^2 = (y + 2 + 1/y)/4 prod (1+yq^n)^2(1+q^n/y)^2/(1+q^n)^4
    t2 = Series(qmax, {(0, 1): Om(Fraction(1, 4)), (0, 0): Om(Fraction(1, 2)),
                       (0, -1): Om(Fraction(1, 4))})
    n = 1
    while n * L < qmax:
        e = n * L
        for _ in range(2):
            t2 = t2 * _one_minus(e, 1, Om(-1), qmax) * _one_minus(e, -1, Om(-1), qmax)
        for _ in range(4):
            t2 = t2 * _inv_one_minus(e, 0, Om(-1), qmax)
        n += 1

    def t34(sign: int) -> Series:
        s = Series.one(qmax)
        m = 1
        while (2 * m - 1) * h < qmax:
            e = (2 * m - 1) * h
            c = Om(-sign)  # 1 + sign*y q^{m-1/2} = 1 - (-sign) y q^{...}
            for _ in range(2):
                s = s * _one_minus(e, 1, c, qmax) * _one_minus(e, -1, c, qmax)
            for _ in range(4):
                s = s * _inv_one_minus(e, 0, c, qmax)
            m += 1
        return s

    return (t2 + t34(1) + t34(-1)).scale(4)


def sigma1(n: int) -> int:
    return sum(d for d in range(1, n + 1) if n % d == 0)


def phi2_level(N: int, qmax: int) -> Series:
    """phi_2^{(N)}(tau) = 24/(N-1) q d/dq log(eta(N tau)/eta(tau)) = 1 + O(q),
    weight 2 on Gamma_0(N)."""
    pref = Fraction(24, N - 1)
    s = Series(qmax, {(0, 0): Om(1)})
    n = 1
    while n * L < qmax:
        s.add_term(n * L, 0, Om(pref * sigma1(n)))
        if n % N == 0:
            s.add_term(n * L, 0, Om(-pref * N * sigma1(n // N)))
        n += 1
    return s


def eta_formula(chi: int, coeffs: dict[int, Fraction], qmax: int) -> Series:
    """(chi/12) phi_{0,1} + (sum_N a_N phi_2^{(N)}) phi_{-2,1}."""
    t = Series(qmax)
    for N, a in coeffs.items():
        t = t + phi2_level(N, qmax).scale(Om(a))
    return phi_01(qmax).scale(Om(Fraction(chi, 12))) + t * phi_m21(qmax)


def fit_weight2(cls: str, levels: list[int], qmax: int) -> dict[int, Fraction]:
    """Find a_N with phi_g = (m1/12) phi_{0,1} + (sum a_N phi_2^{(N)}) phi_{-2,1}, using the
    y^1 coefficients at q^0, q^1, ... (solved exactly), and return them."""
    import sympy as sp

    g = phi(cls, 0, 1, qmax)
    m1 = FRAMES[cls][1]
    base = phi_01(qmax).scale(Om(Fraction(m1, 12)))
    m21 = phi_m21(qmax)
    syms = sp.symbols(f"a0:{len(levels)}")
    eqs = []
    for n in range(len(levels) + 2):
        e = n * L
        lhs = (g - base).t.get((e, 1), Om())
        rhs = 0
        for a, N in zip(syms, levels, strict=True):
            prod = phi2_level(N, qmax) * m21
            c = prod.t.get((e, 1), Om())
            assert c.b == 0
            rhs += a * sp.Rational(c.a.numerator, c.a.denominator)
        assert lhs.b == 0
        eqs.append(sp.Eq(rhs, sp.Rational(lhs.a.numerator, lhs.a.denominator)))
    sol = sp.solve(eqs, syms, dict=True)
    assert len(sol) == 1
    return {N: Fraction(str(sol[0][a])) for a, N in zip(syms, levels, strict=True)}


# --------------------------------------------------------------- derived quantities


def witten_index(series: Series) -> dict[int, Om]:
    """phi(tau, z = 0) as {q-exponent: coefficient}."""
    return series.at_y(Om(1))


def ns_energies(series: Series) -> list[tuple[Fraction, int, Om]]:
    """Spectral flow to the NS sector (c = 6, index 1): q^{n} y^{l} -> NS energy
    E = n + l/2 + 1/4 - 1/2 ... normalised so that the untwisted NS vacuum has E = -c/24 = -1/4.
    Concretely E = n + l/2 + 1/4 (the untwisted 2/y term at q^0 gives -1/4).
    Returns sorted (E, NS charge l + 1, coefficient)."""
    out = []
    for (e, ell), c in series.t.items():
        out.append((Fraction(e, L) + Fraction(ell, 2) + Fraction(1, 4), ell + 1, c))
    return sorted(out, key=lambda x: (x[0], x[1]))


def frame_from_traces(traces: dict[int, int], n: int) -> dict[int, int]:
    """Frame shape prod d^{m_d} with Tr(g^k) = sum_{d | k} d m_d (Moebius inversion)."""

    def mu(m: int) -> int:
        res, p, x = 1, 2, m
        while p * p <= x:
            if x % p == 0:
                x //= p
                if x % p == 0:
                    return 0
                res = -res
            p += 1
        return -res if x > 1 else res

    frame = {}
    for d in range(1, n + 1):
        if n % d:
            continue
        val = sum(mu(d // e) * traces[e % n if e % n else n] for e in range(1, d + 1) if d % e == 0)
        assert val % d == 0
        if val:
            frame[d] = val // d
    return frame


def s_dual_vacuum(frame: dict[int, int]) -> Fraction:
    """Vacuum energy of the g-twisted sector of 1/eta_g: eta_g(-1/tau) ~ prod eta(tau/d)^{m_d}
    starts at q^{sum m_d/(24 d)}, so the twisted vacuum is -(1/24) sum m_d / d (P1 asks -1/N)."""
    return -Fraction(1, 24) * sum(Fraction(m, d) for d, m in frame.items())


def order_of_frame(frame: dict[int, int]) -> int:
    n = 1
    for d in frame:
        n = n * d // gcd(n, d)
    return n


def solve_from_zero(N: int, levels: list[int], qmax: int, orders: int = 3):
    """R147: unknowns m1 and a_N (weight-2 basis phi_2^{(N)} of Gamma_0(N)).  Impose only
    (i) N = 4: the y^{+-1} coefficient of the q^0 term is 2 (the two spectral-flow images of the
    vacuum are g-invariant), and (ii) phi_g(tau, z = 1/N) = 0 on the first `orders` powers of q.
    Returns the unique solution {"m1": ..., N: a_N} (exact), or raises if not unique."""
    import sympy as sp

    m1 = sp.Symbol("m1")
    syms = sp.symbols(f"a0:{len(levels)}")
    m21 = phi_m21(qmax)
    p01 = phi_01(qmax)
    zeta = root_of_unity(Fraction(1, N))
    parts = [(None, p01.scale(Om(Fraction(1, 12))))]
    parts += [(N_, phi2_level(N_, qmax) * m21) for N_ in levels]
    eqs = []
    # (i) y^1 coefficient at q^0
    lhs = m1 * sp.Rational(1, 12)
    for a, (_, s) in zip(syms, parts[1:], strict=True):
        c = s.t.get((0, 1), Om())
        lhs += a * sp.Rational(c.a.numerator, c.a.denominator)
    eqs.append(sp.Eq(lhs, 2))
    # (ii) zero at z = 1/N, split into the 1 and omega components
    evals = [s.at_y(zeta) for _, s in parts]
    for e in range(0, orders * L, L):
        for comp in ("a", "b"):
            expr = 0
            for coef, ev in zip([m1, *syms], evals, strict=True):
                v = getattr(ev.get(e, Om()), comp)
                expr += coef * sp.Rational(v.numerator, v.denominator)
            eqs.append(sp.Eq(expr, 0))
    sol = sp.solve(eqs, [m1, *syms], dict=True)
    if len(sol) != 1 or any(not sol[0].get(x, x).is_number for x in [m1, *syms]):
        raise ValueError(f"not unique: {sol}")
    out = {"m1": Fraction(str(sol[0][m1]))}
    out.update({N_: Fraction(str(sol[0][a])) for a, N_ in zip(syms, levels, strict=True)})
    return out


def frame_from_zero_condition(N: int) -> dict[int, int] | None:
    """If phi_{g^k}(tau, k/N) = 0 for all k (all fixed points of g^k of type +-k/N) and N = 4
    holds, the q^0 term 2y + (m1(g^k) - 4) + 2/y forces Tr(g^k | H*) = m1(g^k) = 2|1 - zeta^k|^2
    for g^k != 1.  The traces are rational only for crystallographic orders; return the frame
    shape from Moebius inversion, or None if a trace is irrational."""
    from math import cos, pi

    traces = {}
    for k in range(1, N + 1):
        if k % N == 0:
            traces[N] = 24
            continue
        val = 2 * (2 - 2 * cos(2 * pi * k / N))
        if abs(val - round(val)) > 1e-9:
            return None
        traces[k] = round(val)
    return frame_from_traces(traces, N)


# ------------------------------------------- R149: symmetries of the cubic Gepner point (1)^6


def gepner_cubic_rr_states() -> list[tuple[str, tuple[int, ...]]]:
    """The 24 RR ground states of the Gepner model (1)^6 = six copies of the cubic LG model
    W = x^3 (c = 1 each), orbifolded by the diagonal Z_3 (Vafa's counting): untwisted sector
    monomials x^a d^6x with a in {0,1}^6 and sum(a) = 0 mod 3 (1 + 20 + 1 = 22), plus one ground
    state in each of the two twisted sectors."""
    from itertools import product

    states: list[tuple[str, tuple[int, ...]]] = []
    for a in product((0, 1), repeat=6):
        if sum(a) % 3 == 0:
            states.append(("u", a))
    states += [("t1", ()), ("t2", ())]
    return states


def gepner_cubic_order6_census(candidates=None):
    """Elements (sigma, n) of S_6 x| Z_3^6 acting on the 24 RR ground states of (1)^6/Z_3 as
    x^a d^6x -> sgn(sigma) omega^{n.(a+1)} x^{sigma a} d^6x (the twisted-sector states taken
    invariant: ASSUMPTION).  Keep those preserving N = 4, i.e. fixing the four states
    a = 000000, a = 111111, t1, t2 (needs sgn(sigma) = 1 and sum(n) = 0 mod 3).  Return the
    trace vectors (Tr g, Tr g^2, ..., Tr g^6) realised by elements of order 6 on the 24, each
    with one witness (sigma, n).  `candidates` restricts the search (default: all, ~1 min)."""

    states = gepner_cubic_rr_states()
    untw = [a for t, a in states if t == "u"]
    index = {a: i for i, a in enumerate(untw)}

    def sgn(p):
        s, seen = 1, set()
        for i in range(6):
            if i in seen:
                continue
            j, ln = i, 0
            while j not in seen:
                seen.add(j)
                j = p[j]
                ln += 1
            s *= (-1) ** (ln - 1)
        return s

    def act(p, n):
        """Matrix (as dict) on the untwisted states: a -> sigma(a) with phase."""
        m = {}
        for a in untw:
            b = tuple(a[p.index(i)] for i in range(6))  # (sigma a)_i = a_{sigma^-1 i}
            ph = sum(n[i] * (a[i] + 1) for i in range(6)) % 3
            m[index[a]] = (index[b], ph)
        return m

    found: dict[tuple[Om, ...], tuple[tuple[int, ...], tuple[int, ...]]] = {}
    for p, n in candidates or _gepner_candidates(sgn):
        m = act(p, n)
        # powers: track (image, phase) for each basis state
        traces = []
        cur = {i: (i, 0) for i in m}
        order = None
        for k in range(1, 7):
            cur = {i: (m[j][0], (ph + m[j][1]) % 3) for i, (j, ph) in cur.items()}
            tr = Om(2)  # the two twisted-sector states
            for i, (j, ph) in cur.items():
                if i == j:
                    tr = tr + Om(1) * root6(2 * ph)
            traces.append(tr)
            if order is None and all(i == j and ph == 0 for i, (j, ph) in cur.items()):
                order = k
        if order == 6:
            found.setdefault(tuple(traces), (p, n))
    return found


def _gepner_candidates(sgn):
    from itertools import permutations, product

    for p in permutations(range(6)):
        if sgn(p) != 1:
            continue
        for n in product(range(3), repeat=5):
            yield p, (*n, (-sum(n)) % 3)
