"""R150–R153: the cubic Gepner witness of 6A from the Landau–Ginzburg orbifold elliptic genus,
and the c = 9 theory K3 x (c = 3).  Backs notes/k3-torus.md.  Exact, in Q(omega).

LG orbifold elliptic genus (Witten hep-th/9304026; Kawai–Yamada–Yang hep-th/9306096).  A chiral
field x of U(1) charge q contributes theta1(tau, (1-q)z)/theta1(tau, qz).  Inserting the phase
x -> e^{2 pi i lam} x (on x and on its fermion partner) gives

    F_lam(tau, z) = theta1(tau, (1-q)z - lam) / theta1(tau, qz + lam).

For the cubic model q = 1/3 and lam in (1/3)Z, so with B = z/3 + lam the numerator argument is
2B - 3 lam and F_lam = (-1)^{3 lam} theta1(tau, 2B)/theta1(tau, B), an entire function:

    theta1(2B)/theta1(B) = (u^{1/2} + u^{-1/2})
        * prod_{m>=1} (1 + u q^m)(1 + u^{-1} q^m)(1 - u^2 q^{2m-1})(1 - u^{-2} q^{2m-1}),
    u = e^{2 pi i B}  (from prod_n (1 - u^2 q^n) = prod_m (1 - u q^m)(1 + u q^m)(1 - u^2 q^{2m-1})).

So every block is a finite polynomial at each q-order (no y-poles): everything below is exact.

Permutations.  A d-cycle of fields x_1 -> x_2 -> ... -> x_d -> e^{2 pi i Lam} x_1 is traced with
the super-trace identity str_{V^{(x) d}}(P_cyc A^{(x) d}) = str_V(A^d), i.e. one field at
(d tau, d z) with phase Lam.  Each single-field Ramond ground state x^a dx is odd (it carries one
fermion zero mode dx), so each cycle carries a sign -1: the product is sgn(sigma) for six fields,
which is exactly the action on d^6x assumed in R149 (and derived here).

Orbifold by the diagonal J (x_i -> omega x_i), with c_hat = c/3:

    Z_{a,b;g}(tau, z) = (-1)^{c_hat (a + b + ab)} q^{c_hat a^2/2} y^{c_hat a}
                        * Z_g(tau, z + a tau + b),
    phi_g = (1/3) sum_{a, b} eps^a Z_{a,b;g},

(spectral flow by a units of the total U(1); g commutes with J).  eps in {1, omega, omega^2} is
the freedom to compose g with the quantum Z_3 symmetry (phase eps^a on the J^a-twisted sector).
The natural lift is eps = 1.

Series are dicts {(q-exponent, y-exponent): Om} with Fraction exponents, truncated at q < qmax.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import gcd, lcm

from strings4d.twistor_k3 import L, Om, phi, root6, root_of_unity

F = Fraction
Ser = dict  # {(Fraction q, Fraction y): Om}


def _mul(s: Ser, t: Ser, qmax: Fraction) -> Ser:
    acc: dict = defaultdict(Om)
    for (e1, l1), c1 in s.items():
        for (e2, l2), c2 in t.items():
            if e1 + e2 < qmax:
                acc[(e1 + e2, l1 + l2)] = acc[(e1 + e2, l1 + l2)] + c1 * c2
    return {k: v for k, v in acc.items() if not v.iszero()}


def _add(s: Ser, t: Ser, c=1) -> Ser:
    out = dict(s)
    for k, v in t.items():
        w = out.get(k, Om()) + v * c
        if w.iszero():
            out.pop(k, None)
        else:
            out[k] = w
    return {k: v for k, v in out.items()}


def _mono(qe, ye, c) -> Ser:
    return {(F(qe), F(ye)): c if isinstance(c, Om) else Om(c)}


def _phase(x: Fraction) -> Om:
    """e^{2 pi i x}, x in (1/6)Z."""
    return root_of_unity(F(x))


def cubic_block(d: int, lam: Fraction, a: int, b: int, qmax: Fraction, margin: int = 2) -> Ser:
    """F_Lam(d tau, d(z + a tau + b)) for a d-cycle of cubic fields with total phase Lam:
    (-1)^{3 Lam} (u^{1/2} + u^{-1/2}) prod_m (1 + u Q^m)(1 + u^{-1} Q^m)(1 - u^2 Q^{2m-1})
    (1 - u^{-2} Q^{2m-1}), Q = q^d,
    u = y^{d/3} q^{da/3} e^{2 pi i (db/3 + Lam)}."""
    lam = F(lam)
    assert (3 * lam).denominator == 1
    sign = -1 if (3 * lam).numerator % 2 else 1
    x = F(d * b, 3) + lam  # u = y^{d/3} q^{da/3} e^{2 pi i x}
    uq, uy = F(d * a, 3), F(d, 3)
    half = _phase(x / 2)
    pre = _add(_mono(uq / 2, uy / 2, half), _mono(-uq / 2, -uy / 2, half.inv()))
    # margin: pre and the first factors may carry negative q-powers when |a| > 1
    cut = qmax + margin
    s = {(F(0), F(0)): Om(1)}
    n = 1
    while d * (2 * n - 1) - 2 * abs(uq) < cut:
        for sgn in (1, -1):
            e = d * n + sgn * uq
            if e < cut:
                c = _phase(sgn * x)
                s = _mul(s, _add({(F(0), F(0)): Om(1)}, _mono(e, sgn * uy, c)), cut)
            e2 = d * (2 * n - 1) + 2 * sgn * uq
            if e2 < cut:
                c2 = _phase(2 * sgn * x)
                s = _mul(s, _add({(F(0), F(0)): Om(1)}, _mono(e2, 2 * sgn * uy, -c2)), cut)
        n += 1
    return {k: v * sign for k, v in _mul(pre, s, cut).items()}


def cycles_of(perm: tuple[int, ...], phases: tuple[int, ...]) -> list[tuple[int, Fraction]]:
    """Cycles (d, Lam) of x_i -> omega^{n_i} x_{perm[i]}; Lam = sum of n_i/3 along the cycle."""
    seen, out = set(), []
    for i in range(len(perm)):
        if i in seen:
            continue
        j, d, lam = i, 0, F(0)
        while j not in seen:
            seen.add(j)
            lam += F(phases[j], 3)
            j = perm[j]
            d += 1
        out.append((d, lam % 1))
    return out


def lg_sector(cycles, a: int, b: int, chat: int, qmax: Fraction) -> Ser:
    """Z_{a,b;g}: J^a-twisted sector with g J^b inserted (cubic fields)."""
    nf = sum(d for d, _ in cycles)
    # most negative q-power before the q^{c_hat a^2/2} prefactor: -nf(|a|/6 + max(0, 2|a|/3 - 1))
    neg = nf * (F(abs(a), 6) + max(F(0), F(2 * abs(a), 3) - 1))
    margin = 2 if abs(a) <= 1 else int(neg) + 2
    cut = qmax + margin
    s = {(F(0), F(0)): Om((-1) ** len(cycles))}  # each cycle: odd ground states -> sign -1
    for d, lam in cycles:
        s = _mul(s, cubic_block(d, lam, a, b, qmax, margin), cut)
    sign = (-1) ** ((chat * (a + b + a * b)) % 2)
    s = _mul(s, _mono(F(chat * a * a, 2), chat * a, sign), cut)
    return {k: v for k, v in s.items() if k[0] < qmax}


def geometric_eps(phases) -> Om:
    """The lift of g to the J-twisted sectors that acts on the spectral-flow (top) states as
    geometry does: eps = omega^{-sum n}.  For the 6A witness (sum n = 3) it is eps = 1, the lift
    forced by N = 4 (R150); for the elliptic curve it gives the Lefschetz numbers (R151)."""
    return root6(-2 * sum(phases))


def lg_orbifold_twining(perm, phases, qmax, eps: Om | None = None) -> Ser:
    """phi_g for (1)^n / Z_3 (n = 6: K3, c_hat = 2; n = 3: elliptic curve, c_hat = 1),
    g = (perm, phases); eps = extra phase eps^a of g on the J^a-twisted sector (default: the
    natural lift eps = 1).  For odd c_hat the spectral-flow sum runs over Z_6 (J^3 = -1 on the
    fields' Ramond sector), for even c_hat over Z_3."""
    n = len(perm)
    chat = n // 3
    eps = Om(1) if eps is None else eps
    cyc = cycles_of(tuple(perm), tuple(phases))
    total: Ser = {}
    qm = F(qmax)
    h = 3 if chat % 2 == 0 else 6
    arange = (-1, 0, 1) if h == 3 else (-2, -1, 0, 1, 2, 3)
    for a in arange:
        ea = Om(1)
        for _ in range(a % 3):
            ea = ea * eps
        for b in range(h):
            total = _add(total, lg_sector(cyc, a, b, chat, qm), ea)
    return {k: v * Om(F(1, h)) for k, v in total.items()}


def to_twistor(s: Ser) -> dict[tuple[int, int], Om]:
    """Convert to twistor_k3.Series keys (q in units 1/L, integer y)."""
    out = {}
    for (e, ell), c in s.items():
        assert (e * L).denominator == 1 and ell.denominator == 1, (e, ell)
        out[(int(e * L), int(ell))] = c
    return out


def index(s: Ser) -> dict[Fraction, Om]:
    """phi(tau, 0) as {q-exponent: coefficient}."""
    out: dict = defaultdict(Om)
    for (e, _ell), c in s.items():
        out[e] = out[e] + c
    return {e: v for e, v in out.items() if not v.iszero()}


# --------------------------------------------------------------------- R150: the 6A witness

WITNESS_PERM = (0, 2, 1, 4, 3, 5)  # x2 <-> x3, x4 <-> x5 (0-based 1 <-> 2, 3 <-> 4)
WITNESS_PHASES = (0, 0, 1, 0, 2, 0)  # omega on x3, omega^2 on x5


def perm_power(perm, phases, k):
    """(perm, phases)^k as a monomial map x_i -> omega^{n_i} x_{perm[i]}."""
    p, n = tuple(range(len(perm))), (0,) * len(perm)
    for _ in range(k):
        # first (p, n), then (perm, phases): x_i -> w^{n_i} x_{p_i} -> w^{n_i + phases_{p_i}} ...
        n = tuple((n[i] + phases[p[i]]) % 3 for i in range(len(perm)))
        p = tuple(perm[p[i]] for i in range(len(perm)))
    return p, n


def witness_vs_6a(k: int, qmax: int, eps: Om | None = None) -> bool:
    """Is the LG twining genus of witness^k equal to the localisation genus phi_{6A^k}?"""
    p, n = perm_power(WITNESS_PERM, WITNESS_PHASES, k)
    lg = to_twistor(lg_orbifold_twining(p, n, qmax, eps))
    ref = phi("6A", 0, k, qmax * L).t
    return lg == ref


def epsilon_scan(qmax: int = 2) -> dict[int, list[bool]]:
    """For eps = omega^j, j = 0, 1, 2: does witness^k match 6A^k for k = 1..5?"""
    out = {}
    for j in range(3):
        eps = root6(2 * j)
        out[j] = [witness_vs_6a(k, qmax, eps) for k in range(1, 6)]
    return out


# ---------------------------------------- R151: symmetries of the c = 3 cubic point (1)^3/Z_3


def det_exponent(perm, phases) -> Fraction:
    """g acts on d^n x (the right spectral-flow operator) by sgn(perm) omega^{sum n} = e^{2 pi i t};
    return t mod 1."""
    sg = 0
    for d, _ in cycles_of(tuple(perm), (0,) * len(perm)):
        sg += d - 1
    return (F(sg, 2) + F(sum(phases), 3)) % 1


def order(perm, phases) -> int:
    for k in range(1, 37):
        p, n = perm_power(perm, phases, k)
        if p == tuple(range(len(perm))) and len(set(n)) == 1:
            return k  # trivial modulo the diagonal J (which is gauged)
    raise ValueError


THIRD = F(1, 3)
Z6II = (F(1, 6), F(1, 3), F(-1, 2))


def torus_symmetry_table(qmax=THIRD):
    """For every k = (sigma, n) in S_3 x Z_3^3 (mod J): order, spectral-flow phase t
    (det k = e^{2 pi i t}), and the twisted Witten index phi_k(tau, 0) of the elliptic-curve
    Gepner point."""
    rows = {}
    for p in permutations(range(3)):
        for n in product(range(3), repeat=3):
            if n[0] != 0 and n == (n[0],) * 3:
                continue
            key = (p, n)
            idx = index(lg_orbifold_twining(p, n, qmax, geometric_eps(n)))
            val = idx.get(F(0), Om())
            rows[key] = (order(p, n), det_exponent(p, n), val)
    return rows


def lefschetz_torus(t: Fraction) -> int:
    """|1 - e^{2 pi i t}|^2 for t in (1/6)Z: 0, 1, 3, 4."""
    z = Om(1) - _phase(t)
    return int(z.norm())


# ------------------------------------------------- R151/R152: the c = 9 product K3 x E


def c9_index(k_perm, k_phases, qmax=THIRD) -> Om:
    """Twisted Witten index of K3 x E for h = (6A witness) x k: the product of the two indices."""
    a = index(lg_orbifold_twining(WITNESS_PERM, WITNESS_PHASES, qmax)).get(F(0), Om())
    b = index(lg_orbifold_twining(k_perm, k_phases, qmax, geometric_eps(k_phases))).get(F(0), Om())
    return a * b


def z6ii_splits(v=Z6II) -> list[tuple[int, int, int]]:
    """Ways to read the three-plane twist v as (K3 pair i, j; torus plane l) with the K3 pair
    symplectic, (theta, -theta) up to complex conjugation of a plane, for every power g^k:
    k v_i +- k v_j = 0 mod 1 for one sign and all k.  Empty: Z_6-II is not 'K3 x T^2'."""
    out = []
    for i, j, ell in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        for s in (1, -1):
            if all((k * (v[i] + s * v[j])) % 1 == 0 for k in range(1, 7)):
                out.append((i, j, ell))
    return out


def local_vectors_6a_times_rotation(r: Fraction) -> tuple[Fraction, Fraction, Fraction]:
    """Rotation vector of h = 6A x (rotation by r on E) at a common fixed point."""
    return (F(1, 6), F(-1, 6), F(r))


def same_up_to_signs(u, v) -> bool:
    """Equal multisets of {+-x mod 1} (each plane may be complex-conjugated)."""

    def canon(w):
        return sorted(min(x % 1, (-x) % 1) for x in w)

    return canon(u) == canon(v)


def right_ns_vacuum(v) -> Fraction:
    """Lowest GSO-surviving right-moving NS energy in the sector twisted by the right rotation
    v = (v_1, v_2, v_3) (light cone, D = 4): bosonised fermions on the SO(8) vector class,

        E_R = -1/2 + sum_i {v_i}(1 - {v_i})/2 + min_{r in Z^4, sum r odd} |r + (0, v)|^2 / 2.

    The lift of v matters (it fixes the action on spinors): pass k*v unreduced for g^k.
    Untwisted: E_R = 0 (psi_{-1/2}); Z_6-II: E_R = 0 in every sector (massless)."""
    from itertools import product as iprod

    bos = sum((F(x) % 1) * (1 - F(x) % 1) / 2 for x in v)
    w = (F(0), *map(F, v))
    best = None
    for r in iprod(range(-3, 4), repeat=4):
        if sum(r) % 2 == 0:
            continue
        e = sum((ri + wi) ** 2 for ri, wi in zip(r, w, strict=True)) / 2
        best = e if best is None or e < best else best
    return F(-1, 2) + bos + best


def left_vacuum(frame: dict[int, int]) -> Fraction:
    """-(1/24) sum m_d/d for a permutation of the 24 left bosons (P1 normalisation)."""
    return -sum(F(m, d) for d, m in frame.items()) / 24


def frame_power(frame: dict[int, int], k: int) -> dict[int, int]:
    """Cycle shape of g^k: a d-cycle splits into gcd(d,k) cycles of length d/gcd(d,k)."""
    from math import gcd

    out: dict[int, int] = defaultdict(int)
    for d, m in frame.items():
        g = gcd(d, k)
        out[d // g] += m * g
    return dict(out)


def level_matching(frame: dict[int, int], v) -> list[tuple[int, Fraction, Fraction, Fraction]]:
    """For k = 1..N-1: (k, E_L, E_R, n_k (E_L - E_R)), n_k the order of g^k, E_L from the left
    frame (P1 normalisation), E_R from right_ns_vacuum(k v).  Level matching of the lowest states
    (a necessary condition) needs the last entry in Z."""
    n = lcm(*frame.keys(), *[F(x).denominator for x in v])
    rows = []
    for k in range(1, n):
        fk = frame_power(frame, k)
        vk = [k * F(x) for x in v]
        nk = n // gcd(n, k)
        el, er = left_vacuum(fk), right_ns_vacuum(vk)
        rows.append((k, el, er, nk * (el - er)))
    return rows


# --------------------------------------------- R152: the channel (C) with labels from h


def _eig_labels_degree(perm, phases, deg: int):
    """Chiral ring of (1)^n: monomials x_S (S a deg-subset).  h permutes them with phases.  Return
    {label mod 6: list of eigenvectors} where an eigenvector is a dict {S: Om} and the label l
    means eigenvalue zeta_6^l."""
    from itertools import combinations

    n = len(perm)
    mons = list(combinations(range(n), deg))
    out: dict[int, list[dict]] = defaultdict(list)
    seen = set()
    for s0 in mons:
        if s0 in seen:
            continue
        # orbit of s0 under h: h x_S = (prod omega^{n_i}) x_{perm S}
        orbit, phs = [s0], [F(0)]
        while True:
            s = orbit[-1]
            ph = phs[-1] + sum(F(phases[i], 3) for i in s)
            t = tuple(sorted(perm[i] for i in s))
            if t == s0:
                total = ph
                break
            orbit.append(t)
            phs.append(ph)
        seen.update(orbit)
        d = len(orbit)
        # h^d x_{s0} = e^{2 pi i total} x_{s0}; eigenvalues mu with mu^d = e^{2 pi i total}
        for j in range(d):
            ang = (total + j) / d  # mu = e^{2 pi i ang}
            if (6 * ang).denominator != 1:
                continue  # not a sixth root: no Z_6 label
            mu_inv = _phase(-ang)
            # v = sum_m mu^{-m} h^m x_{s0} = sum_m mu^{-m} e^{2 pi i phs[m]} x_{orbit[m]}
            vec, c = {}, Om(1)
            for m in range(d):
                vec[orbit[m]] = c * _phase(phs[m])
                c = c * mu_inv
            out[int(6 * (ang % 1))].append(vec)
    return out


def _product_nonzero(u: dict, w: dict) -> bool:
    acc: dict = defaultdict(Om)
    for s, a in u.items():
        for t, b in w.items():
            if set(s) & set(t):
                continue  # x_i^2 = 0 in the chiral ring of x^3
            key = tuple(sorted(s + t))
            acc[key] = acc[key] + a * b
    return any(not v.iszero() for v in acc.values())


def channel_with_labels(perm, phases) -> bool:
    """(C) with the label grading given by h: some a (weight 1/6 = one x, label 1) and b (weight
    1/3 = x_i x_j, label 2) eigenvectors of h with a.b != 0 in the chiral ring.  Eigenspaces are
    spanned by the orbit vectors, so a bilinear product is nonzero iff some basis pair is."""
    e1 = _eig_labels_degree(perm, phases, 1)
    e2 = _eig_labels_degree(perm, phases, 2)
    return any(_product_nonzero(u, w) for u in e1.get(1, []) for w in e2.get(2, []))


def four_d_supercharges(v) -> int:
    """Number N of 4D supersymmetries kept by the right rotation v (one 4D chirality): spinor
    weights s in {+-1/2}^4 with an even number of minus signs and s.(0, v) in Z, halved."""
    w = (F(0), *map(F, v))
    count = 0
    for s in product((F(1, 2), F(-1, 2)), repeat=4):
        if sum(1 for x in s if x < 0) % 2:
            continue
        if (sum(a * b for a, b in zip(s, w, strict=True))).denominator == 1:
            count += 1
    return count // 2


RIGHT_OPTIONS = {
    "Z6-II": (F(1, 6), F(1, 3), F(-1, 2)),
    "6A x translation": (F(1, 6), F(-1, 6), F(0)),
    "6A x rotation 1/6": (F(1, 6), F(-1, 6), F(1, 6)),
}
