"""core-63 (R980-R987): E8 x E8 Z6-II gauge shifts inside the 6A frame (6A + P1 + energy bound).

Author: opus-5.5-high (2026-12-17), task #130. Note: notes/core-63.md. Only the primes 2 and 3.

Question. core-56 (R914) classified the 75 Spin(32)/Z2 Z6-II shift classes against the 6A frame
of the D = 4 theorem (R134) and found exactly one with 6A and P1 (V*). The E8 x E8 Z6-II route
was closed (R813, R956) for the level-1 SU(5)-in-su(6)_1 points of the lattice census, but the
SYMMETRIC E8 x E8 Z6-II shift orbifolds were never tested against the 6A frame itself. This
module does that test, then scans Wilson lines on the survivors (as core-57 did for V*).

What this module computes.

1. E8 x E8 Z6-II shift classes (R980). The gauge twist exp(2 pi i V.p) of the lattice VOA of
   E8 is an element of the (adjoint = simply connected) group E8 of order | 6; its conjugacy
   class is a Kac class: labels (s_0, ..., s_8) >= 0 with s_0 + sum a_i s_i = 6 (marks
   a = 2,3,4,6,5,4,3,2), representative V = sum s_i omega_i / 6 in the fundamental alcove.
   Since E8 is self-dual the twisted module is unique, so the orbifold only depends on the pair
   of Kac classes (and the E8 <-> E8 swap). Modular invariance: 6(V^2 - v^2) in 2Z (a class
   function, shown in the note).
2. Twisted left energies (R981): E_L(theta^k) = -1 + delta_k + h(kV) as in core-56 R911, with
   the E8 x E8 lattice.
3. Weyl re-framing in E8 (R982). exp(2 pi i V.H) is conjugate to an element n_w exp(2 pi i b.H)
   normalising another Cartan subalgebra on which it acts by w in W(E8). Because the shift is an
   INNER automorphism of e8 + e8, any re-framing is inner and keeps each E8 (the swap is outer),
   so the gauge shape is (shape of w_1 in E8_1) x (shape of w_2 in E8_2). We compute, for every
   W(E8) class of order | 6 (sampled to saturation, `weyl_class_reps`), every lift n_w e(b) of
   order | 6 with b in the w-fixed subspace F (all b modulo 6 (E8 cap F)), with explicit Tits
   lifts in the 248-dimensional adjoint representation (Frenkel-Kac cocycle), and identify its
   Kac class by its adjoint spectrum (`kac_spectrum_injective`: the spectrum separates all
   order-|6 Kac classes of E8).
4. 6A test: a pair (V_1, V_2) is a 6A gauge frame if some reachable shape S_1 x S_2 equals
   one of the 16-dimensional gauge targets of core-56 (generic T6 moduli or su(3)^3 point).
5. Wilson-line scan on the 6A + P1 classes (as core-57: order-3 W, order-2 W5, W6, integer or
   spinorial on each E8), basis-free SM detection (SU(5)-type Y from a lattice A4 chain
   colour - beta - weak), level-1 SU(5) blocks, flipped SU(5) x U(1)_X readings (R983-R986).
"""

from __future__ import annotations

import itertools
import math
import random
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np

from strings4d import core_fiftysix as c56

Fr = Fraction
HALF = Fr(1, 2)
N = 6
MARKS = (2, 3, 4, 6, 5, 4, 3, 2)          # Bourbaki labels a_1..a_8 of the highest root


# ------------------------------------------------------------------ E8 root data (D8 coordinates)

def simple_roots() -> list[tuple[Fr, ...]]:
    """Bourbaki simple roots of E8 in orthonormal (D8) coordinates."""
    h = HALF
    a1 = (h, -h, -h, -h, -h, -h, -h, h)
    e = [tuple(Fr(int(i == j)) for j in range(8)) for i in range(8)]

    def add(x, y, s=1):
        return tuple(p + s * q for p, q in zip(x, y, strict=True))
    out = [a1, add(e[0], e[1])]
    out += [add(e[i], e[i - 1], -1) for i in range(1, 7)]
    return out


SIMPLE = simple_roots()
CARTAN = [[int(sum(p * q for p, q in zip(a, b, strict=True))) for b in SIMPLE] for a in SIMPLE]


def _dot(x, y):
    return sum(p * q for p, q in zip(x, y, strict=True))


@cache
def roots() -> tuple[tuple[Fr, ...], ...]:
    out = []
    for i, j in itertools.combinations(range(8), 2):
        for si, sj in itertools.product((1, -1), repeat=2):
            v = [Fr(0)] * 8
            v[i], v[j] = Fr(si), Fr(sj)
            out.append(tuple(v))
    for signs in itertools.product((1, -1), repeat=8):
        if signs.count(-1) % 2 == 0:
            out.append(tuple(Fr(s, 2) for s in signs))
    return tuple(out)


@cache
def fundamental_weights() -> list[tuple[Fr, ...]]:
    """omega_i with omega_i . alpha_j = delta_ij (E8 is self-dual: coweights = weights)."""
    import sympy as sp
    A = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in a] for a in SIMPLE])
    Ainv = A.inv()                       # columns: omega_j  (A . omega_j = e_j)
    return [tuple(Fr(int(sp.fraction(Ainv[r, c])[0]), int(sp.fraction(Ainv[r, c])[1]))
                  for r in range(8)) for c in range(8)]


def root_coords(x) -> tuple[Fr, ...]:
    """Coordinates of x in the simple-root basis (x = sum c_i alpha_i): c_i = x . omega_i."""
    return tuple(_dot(x, w) for w in fundamental_weights())


# ------------------------------------------------------------------ Kac classes (R980)

@cache
def kac_labels() -> list[tuple[int, ...]]:
    """All (s_0, ..., s_8) >= 0 with s_0 + sum a_i s_i = 6."""
    out = []
    for s in itertools.product(*[range(N // a + 1) for a in MARKS]):
        rest = N - sum(a * x for a, x in zip(MARKS, s, strict=True))
        if rest >= 0:
            out.append((rest, *s))
    return out


def kac_shift(s) -> tuple[Fr, ...]:
    """Alcove representative V = sum_{i>=1} s_i omega_i / 6."""
    om = fundamental_weights()
    return tuple(sum(Fr(s[i + 1], N) * om[i][r] for i in range(8)) for r in range(8))


@cache
def _roots2() -> np.ndarray:
    return np.array([[int(2 * x) for x in a] for a in roots()], dtype=np.int64)


def adjoint_spectrum(V) -> tuple[int, ...]:
    """Multiplicities of exp(2 pi i j/6), j = 0..5, of exp(2 pi i V.H) on the 248 (6V must be
    in E8; exact integer arithmetic with V in units 1/12)."""
    u = [Fr(x) * 12 for x in V]
    assert all(t.denominator == 1 for t in u)
    d = (_roots2() @ np.array([int(t) for t in u], dtype=np.int64)) % 24    # 24 alpha.V mod 24
    assert not np.any(d % 4)
    c = np.bincount(d // 4, minlength=6)
    return (8 + int(c[0]), *(int(c[j]) for j in range(1, N)))


@cache
def kac_table() -> dict:
    """Kac label -> (V, adjoint spectrum, h(V), order)."""
    out = {}
    for s in kac_labels():
        V = kac_shift(s)
        order = N // math.gcd(N, *s)
        out[s] = {"V": V, "spec": adjoint_spectrum(V), "h": h_e8(V), "order": order}
    return out


def kac_spectrum_injective() -> bool:
    specs = [r["spec"] for r in kac_table().values()]
    return len(set(specs)) == len(specs)


@cache
def spectrum_to_kac() -> dict:
    return {r["spec"]: s for s, r in kac_table().items()}


def h_e8(x) -> Fr:
    """min over P in E8 of (1/2)(P + x)^2."""
    x = tuple(Fr(t) for t in x)
    return min(c56._min_dn(x), c56._min_dn(tuple(t + HALF for t in x)))


@cache
def kac_class_of(V) -> tuple[int, ...]:
    """Kac label of exp(2 pi i V.H) for any V with 6V in E8 (via the adjoint spectrum)."""
    return spectrum_to_kac()[adjoint_spectrum(V)]


# ------------------------------------------------------------------ adjoint rep with Tits lifts

def _eps_matrix() -> np.ndarray:
    """Frenkel-Kac cocycle on simple roots: eps(a_i, a_j) = -1 if i < j and connected or i = j."""
    e = np.ones((8, 8), dtype=int)
    for i in range(8):
        e[i, i] = -1
        for j in range(i + 1, 8):
            if CARTAN[i][j] == -1:
                e[i, j] = -1
    return e


class Adjoint:
    """e8 in a basis H_1..H_8 (orthonormal) + E_alpha (240 roots), integer root coordinates."""

    def __init__(self):
        self.roots = roots()
        self.rc = np.array([[int(c) for c in root_coords(a)] for a in self.roots])
        self.R = np.array([[float(t) for t in a] for a in self.roots])
        self.index = {tuple(r): i for i, r in enumerate(self.rc)}
        E = _eps_matrix()
        self.sign_log = (E == -1).astype(int)          # eps = (-1)^(a^T S b)
        self.dim = 248
        self.ad = [self._ad_root(i) for i in range(240)]

    def eps(self, a, b) -> int:
        return -1 if (a @ self.sign_log @ b) % 2 else 1

    def _ad_root(self, i: int) -> np.ndarray:
        """ad(E_alpha) as a 248 x 248 matrix (rows/cols: 8 Cartan, then 240 roots)."""
        M = np.zeros((248, 248))
        a = self.rc[i]
        ra = self.R[i]
        for k in range(8):                              # [E_a, H_k] = -a_k E_a
            M[8 + i, k] = -ra[k]
        for j in range(240):
            b = self.rc[j]
            s = tuple(a + b)
            if not any(s):                              # [E_a, E_-a] = eps(a,-a) a.H
                M[:8, 8 + j] = self.eps(a, b) * ra
            elif s in self.index:
                M[8 + self.index[s], 8 + j] = self.eps(a, b)
        return M

    def tits(self, i: int) -> np.ndarray:
        """n_i = exp(ad e) exp(-ad f) exp(ad e) with [e, f] = alpha_i^vee."""
        from scipy.linalg import expm
        a = np.array([int(j == i) for j in range(8)])
        ie = self.index[tuple(a)]
        jf = self.index[tuple(-a)]
        e = self.ad[ie]
        f = self.ad[jf] * self.eps(a, -a)
        Xe, Xf = expm(e), expm(-f)
        return Xe @ Xf @ Xe


@cache
def adjoint() -> Adjoint:
    return Adjoint()


@cache
def tits_generators() -> tuple:
    A = adjoint()
    return tuple(A.tits(i) for i in range(8))


# ------------------------------------------------------------------ Weyl group (root basis)

@cache
def root_tits(i: int) -> np.ndarray:
    """Tits lift exp(ad e) exp(-ad f) exp(ad e) of the reflection in root i (ad e nilpotent,
    (ad e)^3 = 0 on the adjoint of a simply-laced algebra)."""
    A = adjoint()
    a = A.rc[i]
    e = A.ad[i]
    f = A.ad[A.index[tuple(-a)]] * A.eps(a, -a)
    eye = np.eye(248)
    Xe = eye + e + e @ e / 2
    Xf = eye - f + f @ f / 2
    return Xe @ Xf @ Xe


@cache
def root_reflection(i: int) -> np.ndarray:
    """s_beta on root coordinates: x -> x - (beta . x) beta."""
    A = adjoint()
    b = A.rc[i]
    C = np.array(CARTAN)
    return np.eye(8, dtype=int) - np.outer(b, b @ C)


def root_permutation_type(M: np.ndarray) -> tuple:
    """Cycle type of w acting on the 240 roots (a class invariant)."""
    A = adjoint()
    img = A.rc @ M.T
    perm = [A.index[tuple(r)] for r in img]
    seen, cyc = set(), []
    for i in range(240):
        if i in seen:
            continue
        n, j = 0, i
        while j not in seen:
            seen.add(j)
            j = perm[j]
            n += 1
        cyc.append(n)
    return tuple(sorted(Counter(cyc).items()))


def weyl_class_reps(samples: int = 3000, per_sig: int = 3, seed: int = 63) -> list[dict]:
    """Elements of W(E8) of order | 6 (not the identity), as powers of products of r = 1..8
    reflections in random roots, de-duplicated by the signature (eigenvalue counts, cycle type
    on the 240 roots), up to `per_sig` representatives each. Every element of W(E8) is a
    product of <= 8 reflections (Carter 1972), so sampling to saturation finds every class."""
    rng = random.Random(seed)
    seen: dict = {}
    for r in range(1, 9):
        for _ in range(samples):
            word = tuple(rng.randrange(240) for _ in range(r))
            M = np.eye(8, dtype=int)
            for i in word:
                M = M @ root_reflection(i)
            n = mat_order(M, 120)
            for d in (2, 3, 6):
                if n % d:
                    continue
                p = n // d
                Mw = np.linalg.matrix_power(M, p)
                sig = (eig_counts(Mw), root_permutation_type(Mw))
                lst = seen.setdefault(sig, [])
                if len(lst) < per_sig and (word, p) not in lst:
                    lst.append((word, p))
    out = []
    for sig, reps in sorted(seen.items()):
        out.append({"eig": sig[0], "roots": sig[1], "reps": reps,
                    "shape": c56.Shape.from_eig(*sig[0])})
    return out

def reflection_matrices() -> list[np.ndarray]:
    """s_i on root coordinates (integer): s_i(x) = x - (x . a_i) a_i."""
    C = np.array(CARTAN)
    out = []
    for i in range(8):
        M = np.eye(8, dtype=int)
        M[i, :] -= C[i, :]                   # coefficient of a_i changes by -(x . a_i)
        out.append(M)
    return out


def word_matrix(word) -> np.ndarray:
    S = reflection_matrices()
    M = np.eye(8, dtype=int)
    for i in word:
        M = M @ S[i]
    return M


def mat_order(M: np.ndarray, cap: int = 60) -> int:
    P = np.eye(8, dtype=int)
    for k in range(1, cap + 1):
        P = P @ M
        if np.array_equal(P, np.eye(8, dtype=int)):
            return k
    raise ValueError("order too large")


def eig_counts(M: np.ndarray) -> tuple[int, int, int, int]:
    """(a1, a2, a3, a6) for an element of order | 6 from traces of powers."""
    tr = [int(round(np.trace(np.linalg.matrix_power(M, k)))) for k in range(6)]
    mult = []
    for j in range(6):
        s = sum(tr[k] * np.exp(-2j * np.pi * j * k / 6) for k in range(6)) / 6
        mult.append(int(round(s.real)))
    a1, a6, a3, a2 = mult[0], mult[1], mult[2], mult[3]
    assert mult[1] == mult[5] and mult[2] == mult[4]
    return (a1, a2, a3, a6)


def fixed_root_counts(M: np.ndarray, rc: np.ndarray) -> tuple[int, ...]:
    out = []
    for k in (1, 2, 3):
        P = np.linalg.matrix_power(M, k)
        out.append(int(np.sum(np.all(rc @ P.T == rc, axis=1))))
    return tuple(out)


# ------------------------------------------------------------------ integer linear algebra

def column_echelon(P: list[list[int]]) -> tuple[list[list[int]], list[list[int]], int]:
    """Unimodular U with P U = [H | 0] (H in column echelon form, rank r columns nonzero).
    Returns (PU, U, r). Plain integer column operations (exact)."""
    m, n = len(P), len(P[0])
    A = [row[:] for row in P]
    U = [[int(i == j) for j in range(n)] for i in range(n)]

    def colop(i, j, q):                     # col_j -= q col_i
        for M in (A, U):
            for row in M:
                row[j] -= q * row[i]

    def swap(i, j):
        for M in (A, U):
            for row in M:
                row[i], row[j] = row[j], row[i]
    r = 0
    for row in range(m):
        if r == n:
            break
        while True:
            nz = [j for j in range(r, n) if A[row][j] != 0]
            if not nz:
                break
            p = min(nz, key=lambda j: abs(A[row][j]))
            swap(r, p)
            done = True
            for j in range(r + 1, n):
                if A[row][j]:
                    colop(r, j, A[row][j] // A[row][r])
                    if A[row][j]:
                        done = False
            if done:
                r += 1
                break
    return A, U, r


def integer_solution(P: list[list[int]], rhs: list[int]):
    """(lambda_0, kernel basis) of P lambda = rhs over Z, or (None, kernel) if none."""
    A, U, r = column_echelon(P)
    n = len(P[0])
    z = [0] * n
    res = list(rhs)
    piv = []
    for col in range(r):
        piv.append(next(rr for rr in range(len(P)) if A[rr][col] != 0))
    for col in range(r):
        rr = piv[col]
        val = res[rr] - sum(A[rr][c] * z[c] for c in range(col))
        if val % A[rr][col]:
            kern = [[U[i][j] for i in range(n)] for j in range(r, n)]
            return None, kern
        z[col] = val // A[rr][col]
    sol = [sum(U[i][j] * z[j] for j in range(n)) for i in range(n)]
    if any(sum(P[i][j] * sol[j] for j in range(n)) != rhs[i] for i in range(len(P))):
        kern = [[U[i][j] for i in range(n)] for j in range(r, n)]
        return None, kern
    kern = [[U[i][j] for i in range(n)] for j in range(r, n)]
    return sol, kern


# ------------------------------------------------------------------ lifts of Weyl elements (R982)

def _cinv() -> np.ndarray:
    import sympy as sp
    return sp.Matrix(CARTAN).inv()


def lift_kac_classes(word, power: int = 1) -> dict:
    """Kac classes of every order-|6 lift n_w e(b) (b in the w-fixed subspace F, all b modulo
    6 (E8 cap F)) of w = (s_{beta_1} ... s_{beta_r})^power, `word` = indices of roots beta.
    Any lift n_w works: b runs over the whole w-fixed torus. Returns eig counts and Kac labels."""
    import sympy as sp
    A = adjoint()
    nw1 = np.eye(248)
    M1 = np.eye(8, dtype=int)
    for i in word:
        nw1 = nw1 @ root_tits(i)
        M1 = M1 @ root_reflection(i)
    nw = np.linalg.matrix_power(nw1, power)
    M = np.linalg.matrix_power(M1, power)
    a = eig_counts(M)
    C = np.array(CARTAN)
    rc = A.rc
    # n_w^6 = e(c): diagonal +-1 on root spaces
    n6 = np.linalg.matrix_power(nw, 6)
    d = np.diag(n6)[8:]
    off = np.abs(n6[8:, 8:] - np.diag(d)).max()
    assert off < 1e-8 and np.allclose(np.abs(d), 1)
    t = []
    for i in range(8):
        e = tuple(int(j == i) for j in range(8))
        t.append(Fr(0) if d[A.index[e]] > 0 else HALF)
    Ci = _cinv()
    c_rc = [sum(Fr(int(sp.fraction(Ci[r, j])[0]), int(sp.fraction(Ci[r, j])[1])) * t[j]
                for j in range(8)) for r in range(8)]
    Pm = (np.eye(8, dtype=int) - M).tolist()
    rhs = [sum(Fr(Pm[i][j]) * c_rc[j] for j in range(8)) for i in range(8)]
    assert all(x.denominator == 1 for x in rhs)
    lam0, kern = integer_solution(Pm, [int(x) for x in rhs])
    out = {"eig": a, "shape": c56.Shape.from_eig(*a), "kac": set(), "has_lift": lam0 is not None,
           "n_b": 0}
    if lam0 is None:
        return out
    K = np.array(kern, dtype=float).reshape(-1, 8)        # rows: kernel basis (root coords)
    base = np.array([float(x) for x in lam0]) - np.array([float(x) for x in c_rc])
    # traces of (n_w e(b))^k = n_w^k e(kb): Cartan tr(M^k) + fixed roots diag * e(k alpha.b)
    data = []
    P = np.eye(248)
    for k in range(1, 6):
        P = P @ nw
        Mk = np.linalg.matrix_power(M, k)
        fixed = np.where(np.all(rc @ Mk.T == rc, axis=1))[0]
        diag = np.array([P[8 + f, 8 + f] for f in fixed])
        data.append((int(round(np.trace(Mk))), rc[fixed] @ C, diag))   # alpha.b = rc C b_rc
    nk = K.shape[0]
    grid = np.array(list(itertools.product(range(6), repeat=nk)), dtype=float).reshape(6 ** nk, nk)
    B = (base[None, :] + (grid @ K if nk else 0.0)) / 6.0                    # b in root coordinates
    tr = [np.full(len(B), 248.0 + 0j)]
    for k, (trc, aC, diag) in enumerate(data, start=1):
        ph = np.exp(2j * np.pi * k * (B @ aC.T))
        tr.append(trc + ph @ diag)
    tr = np.array(tr)                                        # (6, nb)
    js = np.arange(6)
    F = np.exp(-2j * np.pi * np.outer(js, np.arange(6)) / 6)
    mult = (F @ tr) / 6
    assert np.abs(mult.imag).max() < 1e-6 and np.abs(mult.real - np.round(mult.real)).max() < 1e-6
    table = spectrum_to_kac()
    for col in np.round(mult.real).astype(int).T:
        out["kac"].add(table[tuple(int(x) for x in col)])
    out["n_b"] = len(B)
    return out


# ------------------------------------------------------------------ R980-R983: the census

ROOT = c56.ROOT
LIFTS = ROOT / "tests" / "data" / "core63_lifts.json"
BOUNDS = {1: Fr(-1, 6), 2: Fr(-1, 3), 3: Fr(-1, 2)}
V2_TWIST = sum(v * v for v in c56.TWIST)                 # 7/18


def shape_from_str(s: str) -> c56.Shape:
    sup = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "-0123456789")
    m, i = {}, 0
    while i < len(s):
        d = int(s[i])
        j = i + 1
        while j < len(s) and s[j] in "⁻⁰¹²³⁴⁵⁶⁷⁸⁹":
            j += 1
        m[d] = int(s[i + 1:j].translate(sup))
        i = j
    return c56.Shape(m)


@cache
def lifts_data() -> dict:
    import json
    return json.loads(LIFTS.read_text())


@cache
def reachable_e8() -> dict:
    """Kac label -> set of E8 Cartan shapes (order | 6) of Weyl elements with a lift conjugate
    to it (the identity frame 1^8 reaches every class)."""
    out = {s: {c56.Shape({1: 8})} for s in kac_labels()}
    for c in lifts_data()["classes"]:
        sh = c56.Shape.from_eig(*c["eig"])
        for rep in c["reps"]:
            for k in rep["kac"]:
                out[tuple(k)].add(sh)
    return out


def modular_ok(V1, V2) -> bool:
    x = 6 * (_dot(V1, V1) + _dot(V2, V2) - V2_TWIST)
    return x.denominator == 1 and x.numerator % 2 == 0


def energies(V1, V2) -> dict[int, Fr]:
    """E_L(theta^k) = -1 + delta_k + h(kV) (core-56 R911) on E8 x E8."""
    return {k: -1 + c56.delta(k) + h_e8(tuple(k * x for x in V1)) + h_e8(tuple(k * x for x in V2))
            for k in (1, 2, 3)}


def sixa_targets() -> dict[str, set]:
    return {"generic": {c56.gauge_target()}, "su3^3": c56.sixa_gauge_targets("su3^3")}


def pair_frames(s1, s2, targets) -> list[tuple]:
    """(S1, S2) with S1 x S2 in targets, S_i reachable for Kac class s_i."""
    R = reachable_e8()
    return sorted(((a, b) for a in R[s1] for b in R[s2] if a * b in targets), key=repr)


def unbroken_roots(V) -> int:
    return sum(1 for a in roots() if (_dot(a, V)).denominator == 1)


def shift_class_census() -> dict:
    """R980-R983: all E8 x E8 Z6-II gauge shift classes (unordered pairs of Kac classes with
    6(V^2 - v^2) in 2Z), their energies, P1 and 6A frames."""
    K = kac_labels()
    T = sixa_targets()
    rows = []
    for i, s1 in enumerate(K):
        for s2 in K[i:]:
            V1, V2 = kac_shift(s1), kac_shift(s2)
            if not modular_ok(V1, V2):
                continue
            E = energies(V1, V2)
            rows.append({
                "kac": (s1, s2), "V": V1 + V2, "E": E,
                "energy_ok": all(E[k] >= BOUNDS[k] for k in (1, 2, 3)),
                "p1": E[1] == BOUNDS[1],
                "sixa_generic": bool(pair_frames(s1, s2, T["generic"])),
                "sixa_su3": bool(pair_frames(s1, s2, T["su3^3"])),
                "roots": unbroken_roots(V1) + unbroken_roots(V2),
            })
    return {"n": len(rows), "rows": rows}


def frame_consistency() -> list:
    """R911-type check: every reachable (Kac class, shape) obeys h(kV) >= 1/3 + E_k(shape),
    k = 1, 2, 3 (twisted ground weight in the w frame). Returns the violations (expected: none)."""
    bad = []
    for s, shapes in reachable_e8().items():
        V = kac_shift(s)
        for sh in shapes:
            for k in (1, 2, 3):
                if h_e8(tuple(k * x for x in V)) < Fr(1, 3) + sh.vacuum(k):
                    bad.append((s, repr(sh), k))
    return bad


def nice_representatives(values=(0, 1, 2, 3, 4, 5, 6, -1, -2, -3)) -> dict:
    """Kac label -> the shortest shift with entries in (1/6) * values (D8 form, 6V in D8 or
    D8 + 2s) and as few distinct entries as possible. Integer arithmetic (units 1/12)."""
    R = np.array([[int(2 * x) for x in a] for a in roots()])          # 2 alpha
    table = spectrum_to_kac()
    best: dict = {}
    for ms in itertools.combinations_with_replacement(sorted(values), 8):
        u = np.array(ms) * 2                                            # units 1/12
        if (sum(ms)) % 2 and all(x % 6 == 0 for x in ms):
            pass
        six_v = [Fr(x) for x in ms]                                     # 6V
        if not (all(x.denominator == 1 for x in six_v) and sum(six_v) % 2 == 0):
            continue
        dots = (R @ u) % 24                                             # 2a . 12V / ... units
        # alpha . V = (2a . 12V) / 24 ; exponent j/6 <=> value 4j
        if np.any(dots % 4):
            continue
        c = Counter((dots // 4).tolist())
        spec = (8 + c[0], *(c[j] for j in range(1, 6)))
        s = table.get(spec)
        if s is None:
            continue
        key = (sum(x * x for x in ms), len(set(ms)))
        if s not in best or key < best[s][0]:
            best[s] = (key, tuple(Fr(x, 6) for x in ms))
    return {s: v for s, (k, v) in best.items()}


# ------------------------------------------------------------------ R983: 6A + P1 classes

@cache
def sixa_pair(k1: tuple, k2: tuple, point: str = "su3^3") -> bool:
    """Is the gauge twist with Kac classes (k1, k2) on E8 x E8 a 6A gauge frame?"""
    a, b = sorted((k1, k2))
    return bool(pair_frames(a, b, sixa_targets()[point]))


def sixa_p1_classes() -> list[dict]:
    """The census rows that are 6A frames (su(3)^3 point) and satisfy P1, with the nicest
    shift representative (both blocks), sorted (exact-6A-energy classes first)."""
    nice = nice_representatives()
    out = []
    for r in shift_class_census()["rows"]:
        if r["sixa_su3"] and r["p1"]:
            k1, k2 = r["kac"]
            V = nice[k1] + nice[k2]
            exact = all(r["E"][k] == BOUNDS[k] for k in (1, 2, 3))
            out.append({**r, "V": V, "exact": exact})
    out.sort(key=lambda r: (not r["exact"], r["kac"]))
    return out


@cache
def local_class(v: tuple) -> tuple:
    return (kac_class_of(v[:8]), kac_class_of(v[8:]))


def local_sixa(v: tuple, point: str = "su3^3") -> bool:
    return sixa_pair(*local_class(v), point)


# ------------------------------------------------------------------ R984: Wilson lines on E8 x E8

def _block_groups(V, lines) -> list[list[int]]:
    """Coordinates with equal columns (V and earlier lines, mod 1), never mixing the two E8."""
    g: dict = {}
    for i in range(16):
        key = (i // 8, tuple(x[i] % 1 for x in (V, *lines)))
        g.setdefault(key, []).append(i)
    return [g[k] for k in sorted(g, key=str)]


def _block_lifts(x: list, b: int, kind: str):
    """Lifts on block b (coordinates 8b..8b+7) of a residue vector: order 3, 3W in D8 (unique
    lift); order 2 integer ({0, 1/2}, even number of halves) or spinorial ({1/4, 3/4}, even
    number of 3/4): lifts W and W + e_first (e_first not in E8)."""
    part = x[8 * b:8 * b + 8]
    if kind == "w3":
        if sum(3 * t for t in part) % 2:
            i = max(j for j, t in enumerate(part) if t)
            part = list(part)
            part[i] -= 1
        return [tuple(part)]
    if kind == "w2":
        if sum(1 for t in part if t == HALF) % 2:
            return []
    else:
        if sum(1 for t in part if t == Fr(3, 4)) % 2:
            return []
    y = list(part)
    y[0] += 1
    return [tuple(part), tuple(y)]


def line_options_e8(V, lines, order: int):
    """Every Wilson line of the given order (3 or 2) on E8 x E8 up to permutations inside the
    column groups of (V, lines), with every lattice lift; order 2 allows integer or spinorial
    type independently on each E8."""
    groups = _block_groups(V, lines)
    if order == 3:
        kinds = [("w3", "w3")]
        vals = {"w3": (Fr(0), Fr(1, 3), Fr(2, 3))}
    else:
        kinds = list(itertools.product(("w2", "w2s"), repeat=2))
        vals = {"w2": (Fr(0), HALF), "w2s": (Fr(1, 4), Fr(3, 4))}
    for kb in kinds:
        per = [list(itertools.combinations_with_replacement(vals[kb[g[0] // 8]], len(g)))
               for g in groups]
        for choice in itertools.product(*per):
            x = [Fr(0)] * 16
            for g, vs in zip(groups, choice, strict=True):
                for i, v in zip(g, vs, strict=True):
                    x[i] = v
            l0 = _block_lifts(x, 0, kb[0])
            l1 = _block_lifts(x, 1, kb[1])
            for a, b in itertools.product(l0, l1):
                yield a + b


def _ev(x: Fr) -> bool:
    return x.denominator == 1 and x.numerator % 2 == 0


def _u12(v) -> np.ndarray:
    return np.array([int(Fr(x) * 12) for x in v], dtype=np.int64)


@cache
def _local_sixa_u(u: tuple, point: str) -> bool:
    return local_sixa(tuple(Fr(x, 12) for x in u), point)


def scan_class(V, point: str = "su3^3", stats: dict | None = None) -> list[tuple]:
    """(W, W5, W6) with modular invariance (core-47 rules), all 12 local theta twists 6A gauge
    frames, and the energy test (E_L >= 6A bounds with P1). Staged and vectorised (integer
    units 1/12): W up to the column symmetry of V; W5, W6 from the order-2 options of V (no
    further symmetry reduction; W5 <-> W6 identified)."""
    from strings4d import core_fortyseven as c47
    st = stats if stats is not None else {}
    v = _u12(V)
    S2 = list(line_options_e8(V, [], 2))
    A2 = np.array([_u12(x) for x in S2])
    st["w2_options"] = len(S2)
    m2 = ((A2 @ v) % 144 == 0) & (np.einsum("ij,ij->i", A2, A2) % 144 == 0)
    out = []
    ws = []
    for W in line_options_e8(V, [], 3):
        st["w3"] = st.get("w3", 0) + 1
        w = _u12(W)
        if (3 * (v @ w)) % 288 or (3 * (w @ w)) % 288:
            continue
        st["w3_mod"] = st.get("w3_mod", 0) + 1
        if not all(_local_sixa_u(tuple(v + j * w), point) for j in (1, 2)) \
                or not _local_sixa_u(tuple(v), point):
            continue
        st["w3_6a"] = st.get("w3_6a", 0) + 1
        ws.append((W, w))
    for W, w in ws:
        ok5 = m2 & ((A2 @ w) % 288 == 0)
        idx5 = []
        for i in np.nonzero(ok5)[0]:
            a = A2[i]
            if all(_local_sixa_u(tuple(v + j * w + a), point) for j in (0, 1, 2)):
                idx5.append(i)
        st["w5_6a"] = st.get("w5_6a", 0) + len(idx5)
        if not idx5:
            continue
        sel = np.array(idx5)
        G = (A2[sel] @ A2[sel].T) % 144 == 0                      # 2 W5.W6 even
        for x, i in enumerate(idx5):
            for y in range(x, len(idx5)):
                if not G[x, y]:
                    continue
                j = idx5[y]
                a, b = A2[i], A2[j]
                if not all(_local_sixa_u(tuple(v + jj * w + a + b), point) for jj in (0, 1, 2)):
                    continue
                st["frame"] = st.get("frame", 0) + 1
                m = c47.Model(V, W, S2[i], S2[j], lattice="e8e8")
                if not m.modular()["ok"]:
                    st["modular_fail"] = st.get("modular_fail", 0) + 1
                    continue
                E = {k: c56.left_energy(m, k) for k in (1, 2, 3)}
                if not (all(E[k] >= BOUNDS[k] for k in (1, 2, 3)) and E[1] == BOUNDS[1]):
                    st["energy_fail"] = st.get("energy_fail", 0) + 1
                    continue
                out.append((W, S2[i], S2[j]))
    st["survivors"] = len(out)
    return out


# ------------------------------------------------------------------ R985: SM detection (any frame)

class GenSM:
    """Level-1 SU(3) x SU(2) x U(1)_Y with SU(5)-type hypercharge, basis-free: colour = an A2
    component (c1, c2), weak = an A1 component (w), and a lattice root beta (not necessarily
    unbroken) closing the A4 chain c1 - c2 - beta - w. Y = -(2 c1 + 4 c2 + 6 beta + 3 w)/6
    (= -(5/6) omega_beta: Y.c1 = Y.c2 = Y.w = 0, Y.beta = -5/6, Y^2 = 5/6, k_Y = 5/3).
    Duck-typed for core_fiftyseven.sm_counts (labels, y)."""

    def __init__(self, c1, c2, beta, w):
        self.c1, self.c2, self.beta, self.w = c1, c2, beta, w
        self.simple = [c1, c2, w]
        self.y = tuple(-(2 * a + 4 * b + 6 * c + 3 * e) / 6
                       for a, b, c, e in zip(c1, c2, beta, w, strict=True))

    def labels(self, p) -> tuple:
        a, b, w = (int(_dot(p, r)) for r in self.simple)
        return (a, b, 0, w)


def sm_embeddings_gen(m) -> list[GenSM]:
    """Every level-1 SU(5)-type SM embedding (colour A2 component, weak A1 component, Y
    orthogonal to EVERY unbroken root), deduplicated by (components, Y)."""
    from strings4d import core_fortyseven as c47
    rts = c47.gauge_roots(m)
    comps = c47.components(m)
    a2 = [c for c in comps if len(c) == 2]
    a1 = [c for c in comps if len(c) == 1]
    lat = c47.c46.roots(m.lattice)
    out, seen = [], set()
    for col in a2:
        for c1, c2 in ((col[0], col[1]), (col[1], col[0])):
            for wc in a1:
                for w in (wc[0], tuple(-x for x in wc[0])):
                    for b in lat:
                        if _dot(b, c2) != -1 or _dot(b, c1) != 0 or _dot(b, w) != -1:
                            continue
                        e = GenSM(c1, c2, b, w)
                        if any(_dot(e.y, r) for r in rts):
                            continue
                        key = (tuple(col), tuple(wc), e.y)
                        if key in seen:
                            continue
                        seen.add(key)
                        out.append(e)
    return out


def gut_status_gen(m, e: GenSM) -> str:
    from strings4d import core_fortyseven as c47
    return "unbroken" if e.beta in set(c47.gauge_roots(m)) else "broken"


def _a4_path(comp: list[tuple]) -> list[tuple] | None:
    """A path of 4 simple roots (an A4 chain) in the Dynkin diagram of a component."""
    n = len(comp)
    adj = {i: [j for j in range(n) if j != i and _dot(comp[i], comp[j]) != 0] for i in range(n)}

    def ext(path):
        if len(path) == 4:
            return path
        for j in adj[path[-1]]:
            if j not in path and all(_dot(comp[j], comp[q]) == 0 for q in path[:-1]):
                r = ext(path + [j])
                if r:
                    return r
        return None
    for i in range(n):
        r = ext([i])
        if r:
            return [comp[q] for q in r]
    return None


def su5_level1_gen(m) -> list[dict]:
    """One level-1 SU(5) (A4 chain of simple roots) per unbroken simple component of rank >= 4
    that contains one; net 10 index (fam), 15 and 24 counts, other irreps."""
    from strings4d import core_fortyseven as c47
    from strings4d.lie_weights import cartan_a, decompose
    out = []
    for comp in c47.components(m):
        if len(comp) < 4:
            continue
        simple = _a4_path(comp)
        if simple is None:
            continue
        w: Counter = Counter()
        for st in c47.spectrum(m):
            w[((tuple(int(_dot(st["p"], r)) for r in simple),), ())] += st["mult"]
        cnt: Counter = Counter()
        for ((hw,), _), n in decompose(w, (4,)).items():
            cnt[c47.c46.rep_name(cartan_a(4), hw)] += n
        nt = c47.net(cnt)
        out.append({"rank": len(comp), "fam": abs(nt["fam"]), "n15": nt["n15"],
                    "n24": nt["n24"], "other": nt["other"]})
    return out


def evaluate(V, W, W5, W6) -> dict:
    """Scan record: group, anomaly, energies, local 6A counts, SM embeddings (family index, GUT
    status, Y.T), level-1 SU(5) blocks."""
    from strings4d import core_fiftyseven as c57
    from strings4d import core_fortyseven as c47
    m = c47.Model(V, W, W5, W6, lattice="e8e8")
    rec = {"V": [str(x) for x in V], "W": [str(x) for x in W], "W5": [str(x) for x in W5],
           "W6": [str(x) for x in W6], "group": c57.group_label(m),
           "anomaly_free": c47.anomalies_ok(m),
           "E_L": [str(c56.left_energy(m, k)) for k in (1, 2, 3)],
           "local_6a_generic": sum(local_sixa(c["Vh"], "generic") for c in m.classes(1)),
           "n_chiral": sum(st["mult"] for st in c47.spectrum(m))}
    T = c57.anomalous_T(m)
    sm = []
    for e in sm_embeddings_gen(m):
        idx = c57.net_index(c57.sm_counts(m, e))
        fn = c57.family_number(idx)
        sm.append({"gut": gut_status_gen(m, e), "y_dot_T": str(_dot(e.y, T)),
                   "q": fn["q"], "fam": fn["fam"], "exotic": fn["exotic"]})
    rec["sm"] = sm
    rec["gut1"] = su5_level1_gen(m)
    return rec


def summary(rows: list[dict]) -> dict:
    """Counts used in notes/core-63.md for one class: models, anomaly-free, groups, SM readings by
    |Q index| and GUT status, exact SM families, SU(5)_1 blocks by family number."""
    sm: Counter = Counter()
    g1: Counter = Counter()
    for r in rows:
        for x in r["sm"]:
            sm[f'{x["gut"]}:{abs(x["q"])}'] += 1
        for x in r["gut1"]:
            g1[x["fam"]] += 1
    return {"models": len(rows), "anomaly_free": sum(r["anomaly_free"] for r in rows),
            "groups": len({r["group"] for r in rows}),
            "all_local_6a_generic": sum(1 for r in rows if r["local_6a_generic"] == 12),
            "sm_readings": dict(sorted(sm.items())),
            "sm_exact_families": sorted({abs(x["fam"]) for r in rows for x in r["sm"]
                                         if x["fam"]}),
            "sm_three_family": sum(1 for r in rows for x in r["sm"] if x["fam"] in (3, -3)),
            "gut1_by_fam": {str(k): v for k, v in sorted(g1.items())},
            "gut1_fam3_clean": sum(1 for r in rows for x in r["gut1"]
                                   if x["fam"] == 3 and x["n15"] == 0 and not x["other"])}


# ------------------------------------------------------------------ R986: flipped SU(5) x U(1)_X

class FlipSM(GenSM):
    """SM inside an unbroken SU(5) (A4 chain s1-s2-s3-s4: colour s1, s2; weak s4) with the
    flipped hypercharge Y = -(1/5) Y_GG + u, u orthogonal to every unbroken root."""

    def __init__(self, s, u):
        super().__init__(s[0], s[1], s[2], s[3])
        ygg = self.y
        self.u = u
        self.y = tuple(-Fr(1, 5) * a + b for a, b in zip(ygg, u, strict=True))


def _commutant_basis(rts: list[tuple]) -> list[tuple]:
    import sympy as sp
    M = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in rts])
    out = []
    for v in M.nullspace():
        out.append(tuple(Fr(int(sp.fraction(x)[0]), int(sp.fraction(x)[1])) for x in v))
    return out


def flipped_search(V, W, W5, W6, max_subsets: int = 4096) -> list[dict]:
    """For every unbroken SU(5)_1 with |net 10 index| = 3: look for U(1)_X directions u
    (orthogonal to all unbroken roots, u.T = 0) such that u.p = s/5 (s = +-1, the two
    orientations) on a chosen set of 10-type multiplets with total multiplicity >= 3 (the
    families; min-norm u for each subset of 10 classes), then compute the net SM index with
    the flipped hypercharge (vev-independent). Returns candidates with k_Y = 2 Y^2, families
    and exotics; a clean three-family flipped model needs fam = +-3 and no exotics."""
    import sympy as sp

    from strings4d import core_fiftyseven as c57
    from strings4d import core_fortyseven as c47
    from strings4d.lie_weights import cartan_a, decompose
    m = c47.Model(V, W, W5, W6, lattice="e8e8")
    rts = c47.gauge_roots(m)
    U = _commutant_basis(rts)
    T = c57.anomalous_T(m)
    spec = c47.spectrum(m)
    out = []
    for comp in c47.components(m):
        if len(comp) < 4:
            continue
        s = _a4_path(comp)
        if s is None:
            continue
        w: Counter = Counter()
        for st in spec:
            q = tuple(_dot(st["p"], u) for u in U)
            w[((tuple(int(_dot(st["p"], r)) for r in s),), q)] += st["mult"]
        irr: Counter = Counter()
        for ((hw,), q), n in decompose(w, (4,)).items():
            irr[(c47.c46.rep_name(cartan_a(4), hw), q)] += n
        n10 = sum(n for (r, _), n in irr.items() if r == "10")
        n10b = sum(n for (r, _), n in irr.items() if r == "10b")
        if abs(n10 - n10b) != 3:
            continue
        G = sp.Matrix([[sp.Rational(_dot(a, b)) for b in U] for a in U])
        tq = sp.Matrix([sp.Rational(_dot(T, u)) for u in U])
        for name, sgn in (("10", 1), ("10b", -1)):
            classes = [(q, n) for (r, q), n in irr.items() if r == name]
            for size in range(1, len(classes) + 1):
                for sub in itertools.combinations(classes, size):
                    if sum(n for _, n in sub) < 3:
                        continue
                    # min-norm c with c.q = sgn/5 on the subset and u.T = 0 (c . tq = 0)
                    rows = [list(q) for q, _ in sub] + [list(tq)]
                    rhs = [sp.Rational(sgn, 5)] * len(sub) + [0]
                    A = sp.Matrix(rows)
                    b = sp.Matrix(rhs)
                    # minimise c^T G c subject to A c = b  (G positive definite on U)
                    try:
                        Gi = G.inv()
                        lam = (A * Gi * A.T).pinv() * b
                    except Exception:
                        continue
                    c = Gi * A.T * lam
                    if A * c != b:
                        continue
                    u = tuple(Fr(int(sp.fraction(sp.nsimplify(sum(c[i] * U[i][k]
                                                                    for i in range(len(U)))))[0]),
                                 int(sp.fraction(sp.nsimplify(sum(c[i] * U[i][k]
                                                                  for i in range(len(U)))))[1]))
                              for k in range(16))
                    e = FlipSM(s, u)
                    ky = 2 * _dot(e.y, e.y)
                    idx = c57.net_index(c57.sm_counts(m, e))
                    fn = c57.family_number(idx)
                    out.append({"rank": len(comp), "orient": name, "subset": len(sub),
                                "k_Y": str(ky), "fam": fn["fam"], "q": fn["q"],
                                "exotic": fn["exotic"], "y_dot_T": str(_dot(e.y, T))})
                    if len(out) > max_subsets:
                        return out
    return out
