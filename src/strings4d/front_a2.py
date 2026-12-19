"""Front A-2: a spectrum calculator for 4D free-fermion heterotic models with rational phases.

Notes: notes/front-a-2.md. Results R1110-R1117 (results/registry.toml).

Conventions (they differ from part of the literature, so we state them):

* Light-cone gauge, 4D. Every internal world-sheet fermion is **complex**. The *left* side is the
  non-supersymmetric one: 22 complex fermions (c = 22) plus the 2 transverse X^mu. The *right*
  side is the supersymmetric one: 10 complex fermions, index 0 is psi^mu (the transverse pair),
  plus the 2 transverse X^mu (c = 12). Faraggi et al. put supersymmetry on the left; only the sign
  of the dot product changes.
* A boundary vector V has one phase per complex fermion, V(f) in (-1, 1]; f(sigma + 2 pi) =
  -exp(i pi V(f)) f(sigma), so 0 is Neveu-Schwarz and 1 is Ramond (hep-ph/9501361, eq. 4.1).
* A state in sector alpha has charges Q(f) in Z + alpha(f)/2 (Q(f) = alpha(f)/2 + F(f),
  hep-th/9208024 eq. 4). Masses: left Q_L^2/2 + N_L - 1, right Q_R^2/2 + N_R - 1/2.
  Massless: (Q_L^2 = 2, N_L = 0) or (Q_L = 0, N_L = 1: dX^mu or one of the 22 Cartan currents),
  and Q_R^2 = 1, N_R = 0. Tachyons: Q_R^2 = r < 1 and Q_L^2 = r + 1.
* Dot product: a.b = sum_left a b - sum_right a b (complex fermions counted once).
* Partition function (hep-ph/9501361, eqs. 4.3-4.4): Z = sum_{alpha, beta in Xi} C(alpha|beta)
  Tr_alpha exp(i pi beta.F) q^{L_0} qbar^{Lbar_0}, with F = Q - alpha/2 (alpha reduced).
  Summing over beta must give a projector, so C(alpha|beta) = eps_alpha chi_alpha(beta) with
  chi_alpha a character of Xi and eps_alpha = -1 for spacetime fermions. The S transformation
  then fixes every chi_alpha from the n x n numbers K_ij (C(V_i|V_j) = eps_i exp 2 pi i K_ij):

      chi_alpha(V_j) = eps_j eps_alpha exp 2 pi i [ alpha.V_j / 4 - sum_i a_i K_ji ],

  and S, T at the generators give K_ij + K_ji = V_i.V_j/4 + [eps_i eps_j = -1]/2,
  K_ii + K_i0 = V_i.V_i/8 + 1/2 (V_0 = 1, the all-Ramond vector), N_i K_ji in Z. In KLT language
  these are c(b_i|b_j) = exp(i pi b_i.b_j/2) c(b_j|b_i)* and c(b_i|b_i) = -exp(i pi b_i.b_i/4)
  c(b_i|1), up to the delta factors. We do not rely on them: :func:`modular_check` tests the S
  and T transformation of every term numerically (theta functions with characteristics).
* GSO projection (summing over beta): a state with charges Q in sector alpha = sum a_i V_i
  survives iff, for every j,  V_j.Q = 2 sum_i a_i K_ji + [eps_j eps_alpha = -1]  (mod 2).
"""
from __future__ import annotations

import cmath
import itertools
import math
from collections import Counter
from dataclasses import dataclass, field
from fractions import Fraction as F
from functools import reduce
from math import gcd

Vec = tuple[F, ...]


def red(x) -> F:
    """Reduce a phase to (-1, 1]."""
    x = F(x) % 2
    return x - 2 if x > 1 else x


def lcm(a: int, b: int) -> int:
    return a * b // gcd(a, b)


# ---------------------------------------------------------------------------------------------
# 1. The model: basis vectors, the group Xi, the phases K_ij
# ---------------------------------------------------------------------------------------------


@dataclass
class Model:
    nL: int
    nR: int
    basis: list[Vec]
    K: list[list[F]] | None = None
    names: list[str] = field(default_factory=list)

    def __post_init__(self):
        self.basis = [tuple(red(x) for x in v) for v in self.basis]
        for v in self.basis:
            if len(v) != self.nL + self.nR:
                raise ValueError("wrong vector length")
        if any(x != 1 for x in self.basis[0]):
            raise ValueError("basis vector 0 must be the all-Ramond vector 1")
        self.N = []
        for v in self.basis:
            n = 1
            while any((n * x) % 2 for x in v):
                n += 1
            self.N.append(n)
        if not self.names:
            self.names = [f"V{i}" for i in range(len(self.basis))]
        self._group: dict | None = None

    @property
    def n(self) -> int:
        return len(self.basis)

    def dot(self, a: Vec, b: Vec) -> F:
        left = sum((x * y for x, y in zip(a[: self.nL], b[: self.nL], strict=False)), F(0))
        right = sum((x * y for x, y in zip(a[self.nL :], b[self.nL :], strict=False)), F(0))
        return left - right

    def vec(self, coeffs) -> Vec:
        return tuple(
            red(sum((c * v[f] for c, v in zip(coeffs, self.basis, strict=False)), F(0)))
            for f in range(self.nL + self.nR)
        )

    def group(self) -> dict[Vec, tuple[int, ...]]:
        """All sectors alpha = sum a_i V_i (reduced) with their coefficient vectors."""
        if self._group is None:
            out: dict[Vec, tuple[int, ...]] = {}
            for c in itertools.product(*[range(n) for n in self.N]):
                v = self.vec(c)
                if v in out:
                    raise ValueError(f"dependent basis: {c} and {out[v]}")
                out[v] = c
            self._group = out
        return self._group

    def eps(self, i: int) -> int:
        """-1 if V_i makes spacetime fermions (psi^mu periodic)."""
        return -1 if self.basis[i][self.nL] == 1 else 1

    def eps_sector(self, a) -> int:
        e = 1
        for j in range(self.n):
            if a[j] % 2 and self.eps(j) < 0:
                e = -e
        return e

    def chi_exponent(self, a, j: int) -> F:
        """chi_alpha(V_j) = eps_j eps_alpha exp(2 pi i * this)."""
        al = self.vec(a)
        return self.dot(al, self.basis[j]) / 4 - sum(
            (a[i] * self.K[j][i] for i in range(self.n)), F(0))

    def C_eff(self, a, b) -> complex:
        """C(alpha|beta), the coefficient of Tr_alpha exp(i pi beta.F) q^L0 qbar^Lbar0."""
        ea = self.eps_sector(a)
        sign, ph = ea, F(0)
        for j in range(self.n):
            if b[j] == 0:
                continue
            ph += b[j] * self.chi_exponent(a, j)
            if b[j] % 2 and self.eps(j) * ea < 0:
                sign = -sign
        return sign * cmath.exp(2j * math.pi * float(ph))


def complete_K(m: Model, upper: dict[tuple[int, int], F], k00: F = F(0)) -> list[list[F]]:
    """Fill K from its free entries K_ij (i < j) and K_00 (0 or 1/2) with the S and T relations
    (module docstring)."""
    n = m.n
    K = [[F(0)] * n for _ in range(n)]
    K[0][0] = F(k00) % 1
    for (i, j), v in upper.items():
        if not i < j:
            raise ValueError("free entries need i < j")
        K[i][j] = F(v) % 1
    for i in range(n):
        for j in range(i + 1, n):
            sig = F(1, 2) if m.eps(i) * m.eps(j) < 0 else F(0)
            K[j][i] = (m.dot(m.basis[i], m.basis[j]) / 4 + sig - K[i][j]) % 1
    for i in range(1, n):
        K[i][i] = (m.dot(m.basis[i], m.basis[i]) / 8 + F(1, 2) - K[i][0]) % 1
    return K


def well_defined(m: Model) -> bool:
    """Every chi_alpha is a character of Xi: N_j * exponent and N_i K_ji are integers."""
    for i in range(m.n):
        for j in range(m.n):
            if (m.N[i] * m.K[j][i]) % 1:
                return False
    for _, a in m.group().items():
        for j in range(m.n):
            if (m.N[j] * m.chi_exponent(a, j)) % 1:
                return False
    return True


def consistent_K(m: Model, limit: int | None = None) -> list[list[list[F]]]:
    """All (or the first `limit`) completions K with well-defined characters."""
    n = m.n
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    opts = [[F(t, m.N[j]) for t in range(m.N[j])] for (i, j) in pairs]
    out = []
    for k00 in (F(0), F(1, 2)):
        for fr in itertools.product(*opts):
            m.K = complete_K(m, dict(zip(pairs, fr, strict=False)), k00)
            if well_defined(m):
                out.append(m.K)
                if limit and len(out) >= limit:
                    return out
    return out


def basis_rules(m: Model) -> dict:
    """KLT conditions on the vectors in our normalisation (verified, not assumed, by
    modular_check): N_ij V_i.V_j = 0 mod 4 (i != j) and N_i V_i.V_i = 0 mod 8. Returns the
    failures; an empty dict means the rules hold."""
    bad = {}
    for i in range(m.n):
        for j in range(m.n):
            d = m.dot(m.basis[i], m.basis[j])
            if i == j:
                if (m.N[i] * d) % 8:
                    bad[(i, i)] = m.N[i] * d
            else:
                nij = lcm(m.N[i], m.N[j])
                if (nij * d) % 4:
                    bad[(i, j)] = nij * d
    return bad


# ---------------------------------------------------------------------------------------------
# 2. Numerical modular invariance, term by term (theta functions with characteristics)
# ---------------------------------------------------------------------------------------------


def _theta(a: float, b: float, tau: complex, terms: int = 14) -> complex:
    return sum(
        cmath.exp(1j * math.pi * tau * (n + a) ** 2 + 2j * math.pi * (n + a) * b)
        for n in range(-terms, terms + 1)
    )


def _eta(tau: complex) -> complex:
    q = cmath.exp(2j * math.pi * tau)
    p = 1.0 + 0j
    for n in range(1, 60):
        p *= 1 - q**n
    return cmath.exp(2j * math.pi * tau / 24) * p


def _zterm(m: Model, al: Vec, be: Vec, tau: complex, cache: dict) -> complex:
    """Tr_alpha exp(i pi beta.F) q^L0 qbar^Lbar0 over the fermions (bosons are invariant)."""
    if ("eta", tau) not in cache:
        cache[("eta", tau)] = _eta(tau)
    et = cache[("eta", tau)]
    z = cmath.exp(-1j * math.pi * float(m.dot(al, be)) / 2)
    pw: Counter = Counter()
    for f in range(m.nL + m.nR):
        pw[(al[f], be[f], f >= m.nL)] += 1
    for (a, b, right), p in pw.items():
        key = (a, b, tau)
        if key not in cache:
            cache[key] = _theta(float(a) / 2, float(b) / 2, tau) / et
        t = cache[key]
        z *= (t.conjugate() if right else t) ** p
    return z


def modular_check(m: Model, tau: complex = 0.31 + 1.13j, tol: float = 1e-7) -> dict:
    """Check C(alpha|beta) Z[alpha;beta](tau+1) = C(alpha|T beta) Z[alpha;T beta](tau) and
    C(alpha|beta) Z[alpha;beta](-1/tau) = C(beta|-alpha) Z[beta;-alpha](tau) for every
    non-vanishing term, with T beta = alpha + beta + 1. A term-by-term test: it does not rely on
    cancellations, so it also works for supersymmetric models whose total Z vanishes."""
    G = m.group()
    one = tuple(F(1) for _ in range(m.nL + m.nR))
    cache: dict = {}
    bad, total = 0, 0
    for al, ca in G.items():
        for be, cb in G.items():
            z = _zterm(m, al, be, tau + 1, cache)
            if abs(z) < 1e-9:
                continue
            bt = tuple(red(x + y + o) for x, y, o in zip(al, be, one, strict=False))
            rhs = m.C_eff(ca, G[bt]) * _zterm(m, al, bt, tau, cache)
            lhs = m.C_eff(ca, cb) * z
            total += 1
            bad += abs(lhs - rhs) > tol * abs(lhs)
            z = _zterm(m, al, be, -1 / tau, cache)
            ma = tuple(red(-x) for x in al)
            rhs = m.C_eff(cb, G[ma]) * _zterm(m, be, ma, tau, cache)
            lhs = m.C_eff(ca, cb) * z
            total += 1
            bad += abs(lhs - rhs) > tol * abs(lhs)
    return {"failures": bad, "terms": total, "ok": bad == 0 and total > 0}


# ---------------------------------------------------------------------------------------------
# 3. The massless spectrum (and the tachyons)
# ---------------------------------------------------------------------------------------------


def _charges(alpha: Vec, norm2: F, below: bool = False) -> list[Vec]:
    """All Q in prod_f (Z + alpha_f/2) with Q.Q = norm2 (or Q.Q < norm2 if below)."""
    shifts = [F(a) / 2 for a in alpha]
    den = reduce(lcm, [x.denominator for x in shifts] + [F(norm2).denominator], 1)
    budget = int(F(norm2) * den * den)
    bases = [int((x - math.floor(x)) * den) for x in shifts]
    r = math.isqrt(budget) // den + 3
    opts = [sorted((b + k * den for k in range(-r, r + 1) if (b + k * den) ** 2 <= budget),
                   key=abs) for b in bases]
    n = len(shifts)
    tail = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        tail[i] = tail[i + 1] + (min(x * x for x in opts[i]) if opts[i] else budget + 1)
    out: list[Vec] = []
    cur: list[int] = []

    def rec(i: int, left: int):
        if left < tail[i] or (below and left <= tail[i] and i < n and left == 0):
            return
        if i == n:
            if (left > 0) if below else (left == 0):
                out.append(tuple(F(x, den) for x in cur))
            return
        lim = left - tail[i + 1]
        for x in opts[i]:
            if x * x <= lim:
                cur.append(x)
                rec(i + 1, left - x * x)
                cur.pop()

    rec(0, budget)
    return out


@dataclass(frozen=True)
class State:
    sector: tuple[int, ...]
    QL: Vec | None  # None: left oscillator state (Q_L = 0, N_L = 1)
    osc: str  # "" (no oscillator), "X" (dX^mu, helicity +-1) or "cartan" (x 22)
    QR: Vec
    sign: int  # +1 spacetime boson, -1 fermion


def _targets(m: Model, a: tuple[int, ...]) -> tuple[F, ...]:
    """t_j such that the projection reads V_j.Q = t_j (mod 2)."""
    ea = m.eps_sector(a)
    return tuple(
        (2 * sum((a[i] * m.K[j][i] for i in range(m.n)), F(0))
         + (1 if m.eps(j) * ea < 0 else 0)) % 2
        for j in range(m.n)
    )


def _project(m, a, rights, lefts, sign, out):
    VL = [v[: m.nL] for v in m.basis]
    VR = [v[m.nL :] for v in m.basis]
    t = _targets(m, a)
    byres: dict = {}
    for ql, osc in lefts:
        key = tuple(sum((x * y for x, y in zip(v, ql, strict=False)), F(0)) % 2 for v in VL)
        byres.setdefault(key, []).append((ql, osc))
    for qr in rights:
        need = tuple((tj + sum((x * y for x, y in zip(v, qr, strict=False)), F(0))) % 2
                     for tj, v in zip(t, VR, strict=False))
        for ql, osc in byres.get(need, []):
            out.append(State(a, None if osc else ql, osc, qr, sign))


def massless_spectrum(m: Model) -> list[State]:
    """Massless states of every sector after all GSO projections (light-cone helicity states;
    each 'cartan' entry stands for 22 states and each 'X' entry for one helicity)."""
    states: list[State] = []
    zeroL = tuple(F(0) for _ in range(m.nL))
    for alpha, a in m.group().items():
        aL, aR = alpha[: m.nL], alpha[m.nL :]
        rights = _charges(aR, F(1))
        if not rights:
            continue
        lefts = [(q, "") for q in _charges(aL, F(2))]
        if all(x == 0 for x in aL):
            lefts += [(zeroL, "X"), (zeroL, "cartan")]
        _project(m, a, rights, lefts, 1 if aR[0] == 0 else -1, states)
    return states


def tachyons(m: Model) -> list[State]:
    """Level-matched physical tachyons: Q_R^2 = r < 1, Q_L^2 = r + 1, N_L = N_R = 0."""
    out: list[State] = []
    for alpha, a in m.group().items():
        aL, aR = alpha[: m.nL], alpha[m.nL :]
        rights = _charges(aR, F(1), below=True) + (
            [tuple(F(0) for _ in aR)] if all(x == 0 for x in aR) else [])
        bynorm: dict = {}
        for q in rights:
            bynorm.setdefault(sum((x * x for x in q), F(0)), []).append(q)
        for r, qs in bynorm.items():
            lefts = [(q, "") for q in _charges(aL, r + 1)]
            if lefts:
                _project(m, a, qs, lefts, 1 if aR[0] == 0 else -1, out)
    return out


# ---------------------------------------------------------------------------------------------
# 4. Reading the spectrum: supersymmetry, gauge group, chirality
# ---------------------------------------------------------------------------------------------


def susy_count(states: list[State]) -> int:
    """N = number of gravitini of helicity +3/2 (right helicity +1/2 with dX^mu helicity +1)."""
    return sum(1 for s in states if s.osc == "X" and s.sign < 0 and s.QR[0] == F(1, 2))


def gauge_roots(states: list[State]) -> list[Vec]:
    """Left charge vectors of the massless vector bosons (right part psi^mu, helicity +1)."""
    return sorted({s.QL for s in states  # type: ignore[misc]
                   if s.osc == "" and s.sign > 0 and s.QR[0] == 1})


def cartan_count(states: list[State], nL: int) -> int:
    ok = any(s.osc == "cartan" and s.sign > 0 and s.QR[0] == 1 for s in states)
    return nL if ok else 0


def _ip(a: Vec, b: Vec) -> F:
    return sum((x * y for x, y in zip(a, b, strict=False)), F(0))


def root_components(roots: list[Vec]) -> list[list[Vec]]:
    """Connected components of the root system (roots joined if their product is non-zero)."""
    if not roots:
        return []
    import numpy as np
    from scipy.sparse.csgraph import connected_components

    R = np.array([[float(x) for x in r] for r in roots])
    adj = np.abs(R @ R.T) > 1e-9
    _, lab = connected_components(adj, directed=False)
    comps: dict[int, list[Vec]] = {}
    for r, c in zip(roots, lab, strict=True):
        comps.setdefault(int(c), []).append(r)
    return list(comps.values())


def _rank(vectors: list[Vec]) -> int:
    rows = [list(v) for v in vectors]
    rank, col = 0, 0
    ncol = len(rows[0]) if rows else 0
    while rows and col < ncol and rank < len(rows):
        piv = next((r for r in range(rank, len(rows)) if rows[r][col] != 0), None)
        if piv is None:
            col += 1
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        for r in range(len(rows)):
            if r != rank and rows[r][col] != 0:
                f = rows[r][col] / rows[rank][col]
                rows[r] = [x - f * y for x, y in zip(rows[r], rows[rank], strict=False)]
        rank += 1
        col += 1
    return rank


def identify(comp: list[Vec]) -> str:
    """Name of a simply-laced simple algebra from its roots (all roots have norm 2)."""
    r = _rank(comp)
    n = len(comp)
    if n == r * (r + 1):
        return f"A{r}"
    if r >= 4 and n == 2 * r * (r - 1):
        return f"D{r}"
    ex = {(6, 72): "E6", (7, 126): "E7", (8, 240): "E8"}
    if (r, n) in ex:
        return ex[(r, n)]
    return f"?(rank {r}, {n} roots)"


def gauge_group(states: list[State], nL: int) -> dict:
    roots = gauge_roots(states)
    comps = root_components(roots)
    names = sorted((identify(c) for c in comps), key=lambda s: (s[0], -len(s), s))
    nonab = sum(_rank(c) for c in comps)
    rank = cartan_count(states, nL)
    return {"factors": names, "u1": rank - nonab, "rank": rank, "dim": len(roots) + rank,
            "components": comps}


def left_handed(states: list[State]) -> Counter:
    """Charges Q_L of the helicity -1/2 matter fermions (no left oscillator)."""
    return Counter(s.QL for s in states if s.sign < 0 and s.osc == "" and s.QR[0] == F(-1, 2))


def chiral_weights(states: list[State]) -> Counter:
    """n(Q) - n(-Q) over left-handed matter fermions, kept where positive. Empty iff the matter
    spectrum is vector-like (every left-handed Q has a left-handed partner with -Q)."""
    neg = left_handed(states)
    net: Counter = Counter()
    for q, c in neg.items():
        net[q] += c
        net[tuple(-x for x in q)] -= c
    return Counter({q: c for q, c in net.items() if c > 0})


def is_chiral(states: list[State]) -> bool:
    return bool(chiral_weights(states))


# ---------------------------------------------------------------------------------------------
# 5. The front-A models: 6A on the left, the 3-cycle (and its partners) on the right
# ---------------------------------------------------------------------------------------------

NL, NR = 22, 10
# Right complex fermions: psi^mu, then for X in (chi, y, w): the k = 1 Fourier mode of the
# (123) triple, the k = 1 mode of the (456) triple, and the pair (X_0^(123) + i X_0^(456)) of
# the two diagonal (k = 0) real fermions.
RIGHT_LABELS = ("psi", "chiA", "chiB", "chi0", "yA", "yB", "y0", "wA", "wB", "w0")


def _right(chi1, chi0, y1, y0, w1, w0, chiB=None, yB=None, wB=None) -> list[F]:
    chiB = chi1 if chiB is None else chiB
    yB = y1 if yB is None else yB
    wB = w1 if wB is None else wB
    return [F(0), F(chi1), F(chiB), F(chi0), F(y1), F(yB), F(y0), F(w1), F(wB), F(w0)]


def tf_ok(v: Vec) -> bool:
    """The right-moving supercurrent sum_I chi^I y^I w^I keeps the boundary condition of psi^mu.

    In the Fourier basis of each triple, T_F = sum over (k1, k2, k3) with k1 + k2 + k3 = 0 mod 3
    of chi_k1 y_k2 w_k3; mode 2 is the conjugate of mode 1 and mode 0 is the diagonal fermion."""
    r = v[NL:]
    for t in (0, 1):  # triple (123) uses the A entries, (456) the B entries
        ph = {}
        for x, (i1, i0) in zip("cyw", ((1 + t, 3), (4 + t, 6), (7 + t, 9)), strict=True):
            ph[(x, 1)], ph[(x, 2)], ph[(x, 0)] = r[i1], -r[i1], r[i0]
        for k1, k2 in itertools.product(range(3), repeat=2):
            k3 = (-k1 - k2) % 3
            if (ph[("c", k1)] + ph[("y", k2)] + ph[("w", k3)] - r[0]) % 2:
                return False
    return True


def one_vector() -> Vec:
    return tuple([F(1)] * (NL + NR))


def s_vector() -> Vec:
    """S: periodic psi^mu and the six chi (generates N = 4)."""
    return tuple([F(0)] * NL + [F(1)] * 4 + [F(0)] * 6)


def six_a_left() -> list[F]:
    """6A on the 22 internal left complex fermions, long-string lift (front_a.left_klt_phases)."""
    from strings4d.front_a import left_klt_phases

    return left_klt_phases()


def right_c() -> list[F]:
    """The rule element c = (123)(456) on the six internal superfields (front-a-1, R1104)."""
    t = F(2, 3)
    return _right(t, 0, t, 0, t, 0)


def right_minus_c() -> list[F]:
    """-c: the signed 3-cycles X^I -> -X^(I+1); order 6, (-c)^2 = c^2, (-c)^3 = -1."""
    t = F(-1, 3)
    return _right(t, 1, t, 1, F(2, 3), 0)


def front_a1_model() -> Model:
    """{1, S, b} with b = (6A | c): the front-a-1 model (R1104-R1106)."""
    b = tuple(six_a_left() + right_c())
    return Model(NL, NR, [one_vector(), s_vector(), b], names=["1", "S", "b"])


def order_six_model() -> Model:
    """{1, S, g} with g = (6A | -c): one order-6 element on each side, g^2 ~ (6A^2 | c^2)."""
    g = tuple(six_a_left() + right_minus_c())
    return Model(NL, NR, [one_vector(), s_vector(), g], names=["1", "S", "g"])


# ---------------------------------------------------------------------------------------------
# 6. The elegant completion: Z6-II on the right, and why free fermions cannot reach it
# ---------------------------------------------------------------------------------------------


def order_six_su3_twists() -> list[tuple[int, int, int]]:
    """Twist vectors v = (a, b, c)/6 of order 6 on the three internal complex planes with
    a + b + c = 0 mod 6 (N >= 1: v lies in SU(3)) and no plane fixed (D = 4 exactly), up to
    permutations and an overall sign. Returns [(1, 1, 4), (1, 2, 3)]: Z6-I and Z6-II."""
    out = set()
    for a, b, c in itertools.product(range(1, 6), repeat=3):
        if (a + b + c) % 6 or gcd(gcd(gcd(a, b), c), 6) != 1:
            continue
        key = min(tuple(sorted(x % 6 for x in (s * a, s * b, s * c))) for s in (1, 5))
        out.add(key)
    return sorted(out)


def square_has_rule_shape(v: tuple[int, int, int]) -> bool:
    """g^2 is conjugate in O(6) to the front-a-1 rule element c = (123)(456): one fixed plane and
    two planes rotated by 1/3 (eigenvalues 1, 1, w, w^-1, w, w^-1)."""
    two = sorted((2 * x) % 6 for x in v)
    return two.count(0) == 1 and all(x in (2, 4) for x in two if x)


def susy_ns_levels(shift: tuple[F, ...]) -> tuple[F, F]:
    """Right (supersymmetric) side in the sector twisted by the shift kv on the three internal
    complex planes (bosonised NS fermions: p in Z^4, the GSO keeps sum p odd; the transverse
    psi^mu is the first entry and is not shifted). L0bar = (p + kv)^2/2 - 1/2 + delta_c, with
    delta_c = sum t(1 - t)/2 over the boson twists t = kv mod 1. Returns (lowest level, lowest
    GSO-kept level)."""
    sh = [F(0)] + [F(x) for x in shift]
    dc = sum(((x % 1) * (1 - x % 1) for x in sh[1:]), F(0)) / 2
    best_any, best_odd = None, None
    for pv in itertools.product(range(-2, 3), repeat=4):
        e = sum(((pi + x) ** 2 for pi, x in zip(pv, sh, strict=True)), F(0)) / 2 - F(1, 2) + dc
        best_any = e if best_any is None else min(best_any, e)
        if sum(pv) % 2:
            best_odd = e if best_odd is None else min(best_odd, e)
    return best_any, best_odd


def z6ii_level_table() -> list[dict]:
    """(6A | Z6-II) power by power: left 6A^k (24 bosons) ground energy and first level, right
    Z6-II^k NS ground and first GSO level, and the level-matching test (lowest GSO-allowed levels
    equal, the necessary condition used for front-a-1 in R1105)."""
    from strings4d.front_a import boson_shape_energy, boson_shape_first_level, shape_power

    six_a = ((1, 2), (2, 2), (3, 2), (6, 2))
    v = (F(1, 6), F(1, 3), F(-1, 2))  # Z6-II, sum v = 0 (N = 1)
    rows = []
    for k in range(1, 6):
        sl = shape_power(six_a, k)
        el = boson_shape_energy(sl)
        fl = el + boson_shape_first_level(sl)
        er, fr = susy_ns_levels(tuple(k * x for x in v))
        rows.append({"k": k, "E_L": el, "first_L": fl, "E_R": er, "first_R": fr,
                     "massless_both": fl == 0 and fr == 0})
    return rows


def _gammas():
    import numpy as np

    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.diag([1.0, -1.0]).astype(complex)
    i2 = np.eye(2)

    def kron(*a):
        r = np.array([[1]], complex)
        for x in a:
            r = np.kron(r, x)
        return r

    g = [kron(sx, i2, i2), kron(sy, i2, i2), kron(sz, sx, i2), kron(sz, sy, i2),
         kron(sz, sz, sx), kron(sz, sz, sy)]
    return g, kron(sz, sz, sz)


def _spin_lift(R, gam):
    """Spin(6) lift of R in SO(6) as a product of reflections (Cartan-Dieudonne)."""
    import numpy as np

    M = R.copy()
    S = np.eye(8, dtype=complex)
    for i in range(6):
        e = np.zeros(6)
        e[i] = 1
        v = M[:, i] - e
        if np.linalg.norm(v) > 1e-9:
            v = v / np.linalg.norm(v)
            M = (np.eye(6) - 2 * np.outer(v, v)) @ M
            S = S @ sum(v[j] * gam[j] for j in range(6))
    return S


def centraliser_susy_census() -> Counter:
    """All signed permutations h of the six internal coordinates with det h = +1 commuting with
    c = (123)(456). For each, the largest number of spinors of the internal SU(4) left invariant
    by <c, h>, over every choice of spinor lift (phases +-1, +-i: a generous count). Returns a
    Counter of (N, order of h). At the free-fermion point the right-moving twists are exactly
    such signed permutations (shifts do not act on chi), so N = 1 is reached iff this has N = 1."""
    import numpy as np

    gam, g7 = _gammas()
    proj = (np.eye(8) + g7) / 2

    def pm(p, signs):
        R = np.zeros((6, 6))
        for i, (j, sg) in enumerate(zip(p, signs, strict=True)):
            R[j, i] = sg
        return R

    def n_inv(mats):
        A = np.vstack([(S - np.eye(8)) @ proj for S in mats] + [np.eye(8) - proj])
        return int(sum(np.linalg.svd(A, compute_uv=False) < 1e-8))

    c = pm([1, 2, 0, 4, 5, 3], [1] * 6)
    sc = _spin_lift(c, gam)
    phases = (1, -1, 1j, -1j)
    out: Counter = Counter()
    for p in itertools.permutations(range(6)):
        for signs in itertools.product((1, -1), repeat=6):
            h = pm(p, signs)
            if np.linalg.det(h) < 0 or not np.allclose(h @ c, c @ h):
                continue
            sh = _spin_lift(h, gam)
            best = max(n_inv([e1 * sc, e2 * sh]) for e1 in phases for e2 in phases)
            order = next(k for k in range(1, 25)
                         if np.allclose(np.linalg.matrix_power(h, k), np.eye(6)))
            out[(best, order)] += 1
    return out


# ---------------------------------------------------------------------------------------------
# 7. Benchmark: the NAHE set in this file's conventions
# ---------------------------------------------------------------------------------------------


def nahe_model() -> Model:
    """{1, S, b1, b2, b3} (Faraggi, hep-th/9208024 eq. 5) with every real fermion paired into a
    complex one. Right (supersymmetric): psi, chi12, chi34, chi56, y12, y34, y56, w12, w34, w56.
    Left: ybar12, ybar34, ybar56, wbar12, wbar34, wbar56, psibar1..5, etabar1..3, phibar1..8."""

    def vec(left=(), right=()):
        v = [F(0)] * (NL + NR)
        for i in left:
            v[i] = F(1)
        for i in right:
            v[NL + i] = F(1)
        return tuple(v)

    psib = list(range(6, 11))
    b1 = vec([1, 2, *psib, 11], (0, 1, 5, 6))
    b2 = vec([0, 5, *psib, 12], (0, 2, 4, 9))
    b3 = vec([3, 4, *psib, 13], (0, 3, 7, 8))
    return Model(NL, NR, [one_vector(), s_vector(), b1, b2, b3],
                 names=["1", "S", "b1", "b2", "b3"])
