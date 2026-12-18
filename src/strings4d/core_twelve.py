"""R315-R320: the 6A x Z6-II model of R302 -- its Gepner frame and its 4D N = 1 spectrum.

Author: opus-5.5-high (2026-12-16). Note: notes/core-12.md. Only the primes 2 and 3.

The model (R302, core_nine.REALIZED[("Z6II", 4)][(2, 2, 2, 2)]) is the light-cone heterotic
string on an even self-dual Gamma^{22,6} = B1 + B2 + B3 + B6 (glued), with an isometry g of order
6: g = 1 on B1 = A2(2) + D4(3) (rigid, purely left), -1 on B2, omega on B3 and zeta6 on B6. The
right-moving six-plane splits into three planes, one in each of B6, B3, B2, rotated by
v = (1/6, 1/3, -1/2): the Z6-II rotation. The left shape is 6A = 1^2 2^2 3^2 6^2.

Part A (R315-R316): the Gepner frame. At the Gepner point every right plane is spanned by an
A2(-1) of purely right-moving lattice vectors (SU(3)_1 currents). The lattice twist acts on it as
a rotation; we read it off, and compare with the 27 lifts of a plane rotation to the cover
(1)^3 of R303: on the physical torus fields (SU(3)_1 currents, the plane fermion psi, the
weight-1/3 fields of the 3 and 3bar) every lift acts as rotation x translation, and a rotation
with no fixed vector is conjugate to every rotation x translation by a right-moving translation
e^{2 pi i b.p_R}, which is a symmetry of the full heterotic theory. The lift of R303 is a choice of
Gepner frame, not a property of the model.

Part B (R317-R320): the massless spectrum at a generic point, by weight-resolved modular traces.
Z(k, l) = Tr_{H_k} g^l q^{L0} qbar^{Lbar0} is obtained, for gcd(k, l, 6) = 1, from Z(0, 1) or
Z(0, 5) by a word in S and T (as rootless_spectrum, R195), but each massless term is kept
separate by its B1 momentum p (the U(1)^6 charge) and its right-moving SO(8) weight r (r_0 is the
4D helicity in the R sector). Z(k, 0) for k = 2, 3, 4 (the plain count N0) is counted directly:
the NSV degeneracy D_k, the momenta of the g^k sector with zero right part, the left Fock space
and the right weights q + k v. The g-invariant number per (p, r) is (1/6) sum_l Z(k, l).

Conventions: lattice vectors are rows, g acts by x -> x g; the B1 basis is the atom basis of
A2(2) + D4(3) (core_nine.atom). theta[a, b] and the S, T laws are those of rootless_spectrum.
The R-sector GSO of Z(0, l) keeps the weights with an odd number of minus signs; we call the
fermions with r_0 = -1/2 left-handed.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d.core_h4 import vacuum
from strings4d.core_nine import REALIZED, assemble, atom, build, frame_of_key, model_checks
from strings4d.rootless_six_a import Disc
from strings4d.rootless_spectrum import Series, e, eta_series, frac, theta_series

F = Fraction
KEY = (2, 2, 2, 2)  # 6A
FRAME = frame_of_key(KEY)
V = (F(0), F(1, 6), F(1, 3), F(-1, 2))  # light-cone fermion first
LEFT_BOSONS = [F(1, 2)] * 2 + [F(1, 3)] * 4 + [F(1, 6)] * 2  # B2, B3, B6 left (complex)
RIGHT_BOSONS = [F(1, 6), F(1, 3), F(-1, 2)]  # B6, B3, B2 right planes
NLF = 8  # light-cone 2 + B1 6
NRF = 2  # light-cone 2
TWIST = "Z6II"  # core_sixteen loads a second instance of this module with the Z6-I data
RIGID = ("B1",)  # blocks with no right-moving part (listed first in the block order)


def _choice(key: tuple) -> dict:
    """The library blocks of the model for a left shape (core_nine.REALIZED)."""
    return REALIZED[(TWIST, 4)][key]

# ---------------------------------------------------------------------------- the model


@cache
def model(key: tuple = KEY) -> dict:
    """The explicit Z6-II model of R302 for a left shape: Gram, g (rows), block choice."""
    choice = _choice(key)
    m = build(choice)
    m["checks"] = model_checks(m, frame_of_key(key), 4, TWIST)
    return m


def b1_factors(key: tuple = KEY) -> list[sp.Matrix]:
    """The orthogonal factors of the rigid invariant lattice B1 (atom Gram matrices)."""
    return [atom(n)[0] for n in _choice(key)["B1"]]


# ------------------------------------------------------------- Part A: the Gepner frame


def a2_in_block(block: str, key: tuple = KEY) -> tuple[np.ndarray, np.ndarray]:
    """(Gram of the block, two rows u, w spanning an A2(-1): u.u = w.w = -2, u.w = 1) inside the
    right block (B6, B3: w = u g; B2: a second vector), in the block's atom basis."""
    from strings4d.core_ten import _block_candidates

    names = tuple(_choice(key)[block])
    gram_s, g_s = assemble({block: names})[block]
    gram = np.array(gram_s.tolist(), dtype=np.int64)
    g = np.array(g_s.tolist(), dtype=np.int64)
    sizes = [atom(n)[0].shape[0] for n in names]
    cands = _block_candidates(gram, sizes, -2)
    target = np.array([[-2, 1], [1, -2]])
    for u in cands:
        if block in ("B3", "B6"):
            ug = u @ g
            w = ug if block == "B3" else ug - u  # B6: u, ug at 60 degrees
            pair = [(u, w)]
        else:
            pair = [(u, w) for w in cands]
        for a, b in pair:
            uw = np.array([a, b])
            if np.array_equal(uw @ gram @ uw.T, target):
                return gram, uw
    raise ValueError(block)


def plane_rotation(block: str, key: tuple = KEY) -> dict:
    """The lattice twist on the A2(-1) of a right block: its 2x2 matrix in the basis (u, w), its
    order, its trace (2 cos 2 pi t) and whether it maps the A2(-1) to itself."""
    names = tuple(_choice(key)[block])
    _, g_s = assemble({block: names})[block]
    g = np.array(g_s.tolist(), dtype=np.int64)
    gram, uw = a2_in_block(block, key)
    sub = uw @ gram @ uw.T
    img = uw @ g
    coef = np.linalg.solve(sub.T.astype(float), (img @ gram @ uw.T).T.astype(float)).T
    mat = np.rint(coef).astype(int)
    ok = np.allclose(coef, mat) and np.array_equal(mat @ uw, img)
    order = next(n for n in range(1, 7) if np.array_equal(np.linalg.matrix_power(mat, n),
                                                          np.eye(2, dtype=int)))
    return {"gram": sub, "matrix": mat, "closed": bool(ok), "order": order,
            "trace": int(np.trace(mat))}


# The cover of one plane: x_i -> w^{n_i} x_{P(i)}; det = sign(P) w^{sum n}.
# Physical torus fields in the phi-basis (charges m in Z^3, momentum m / sqrt 3):
#   psi = (1, 1, 1); SU(3)_1 roots +-(3 e_i - (1, 1, 1)); weights of 3 / 3bar: e_i - e_j.


def _apply_cover(k, m):
    """k = (perm, phases) on the vertex operator of charge m: (phase exponent mod 3, image)."""
    perm, n = k
    img = [0, 0, 0]
    for i in range(3):
        img[perm[i]] = m[i]
    return sum(a * b for a, b in zip(n, m, strict=True)) % 3, tuple(img)


def cover_action_on_currents(k) -> dict:
    """Action of a cover lift on the torus N = 2 data: the phase of psi (as det exponent t, from
    k3_torus.det_exponent), and on the three roots beta_i = 3 e_i - (1, 1, 1) (whose sum
    X_G = E_b1 + E_b2 + E_b3 is the torus current dX-bar: G+ = psi X_G): the permutation they
    undergo and the common omega-phase. The phase on the roots depends only on sum(n)."""
    from strings4d.k3_torus import det_exponent

    betas = [tuple(3 * (i == j) - 1 for j in range(3)) for i in range(3)]
    phases, images = [], []
    for b in betas:
        ph, img = _apply_cover(k, b)
        phases.append(ph)
        images.append(betas.index(img))
    return {"t": det_exponent(*k), "root_phases": phases, "root_perm": tuple(images)}


def lift_survey(t: Fraction) -> dict:
    """All cover lifts of one plane with angle t (det k = e(t)): how many, whether each acts on
    the three roots beta_i with one common phase (so on X_G, the torus Cartan, as a scalar: a
    rotation of the torus) and permutes them by its own permutation, and how many distinct
    actions on the 3 + 3bar weights (translation classes) occur."""
    from strings4d.k3_torus import det_exponent

    lifts = [(tuple(p), tuple(n)) for p in itertools.permutations(range(3))
             for n in itertools.product(range(3), repeat=3)]
    lifts = [k for k in lifts if det_exponent(*k) % 1 == F(t) % 1]
    scalar = all(len(set(cover_action_on_currents(k)["root_phases"])) == 1 for k in lifts)
    return {"lifts": len(lifts), "rotation_on_torus_cartan": scalar,
            "translation_classes": len({translation_class(k) for k in lifts})}


def translation_class(k) -> tuple[int, ...]:
    """The action of a cover lift on the six weights e_i - e_j of 3 + 3bar, as (image index,
    phase) pairs; two lifts with the same det differ on the physical torus fields only here, by
    an order-3 translation (a character of the weight lattice) and the permutation of weights."""
    ws = [tuple(int(a == i) - int(a == j) for a in range(3)) for i in range(3) for j in range(3)
          if i != j]
    out = []
    for w in ws:
        ph, img = _apply_cover(k, w)
        out.append((ws.index(img), ph))
    return tuple(out)


def translation_removable(t: Fraction) -> dict:
    """A rotation R by t of the A2 torus has 1 - R invertible over R, so every translation T_a
    is removed by conjugation with T_b, b = (1 - R)^{-1} a (a right-moving translation, a
    symmetry of V_Gamma). det(1 - R) = |1 - e(t)|^2 also tells whether b stays an order-3 point
    (det prime to 3): then the conjugation stays inside the cover group."""
    c = 2 * math.cos(2 * math.pi * float(t))
    det = round(2 - c)  # |1 - e(t)|^2 = 2 - 2 cos 2 pi t
    return {"det(1-R)": det, "invertible": det != 0, "stays_order_3": det % 3 != 0}


# ---------------------------------------------------- Part B: weight-resolved traces


@cache
def disc_factor(gram_key: tuple) -> dict:
    gram = sp.Matrix(gram_key)
    d = Disc(gram)
    els = d.elements
    n = len(els)
    qv = [d.q(x) for x in els]
    smat = np.empty((n, n), dtype=complex)
    g = np.array(gram.tolist(), dtype=object)
    for i, x in enumerate(els):
        xv = np.array(x, dtype=object)
        row = xv @ g
        for j, y in enumerate(els):
            smat[i, j] = e(-(sum(a * b for a, b in zip(row, y, strict=True)) % 1))
    smat /= math.sqrt(n)
    return {"elements": els, "index": {x: i for i, x in enumerate(els)}, "S": smat,
            "T": np.array([e(q / 2) for q in qv]), "zero": els.index(tuple(F(0) for _ in els[0]))}


class Tr:
    """const * prod_f (sum_gamma A_f[gamma] Theta_{L_f + gamma}) * left bosons * right bosons *
    fermions; as rootless_spectrum.Trace with the invariant lattice split into orthogonal
    factors L_f (the Weil representation is a tensor product)."""

    def __init__(self, k, l, const, a, left, right, ferm, word=""):  # noqa: E741
        self.k, self.l, self.const, self.A = k, l, const, a
        self.left, self.right, self.ferm, self.word = left, right, ferm, word


def untwisted(l: int, gks: tuple) -> Tr:  # noqa: E741
    """Z(0, l), l prime to 6: only B1 momenta fixed (trivial standard-lift phase)."""
    a = []
    for gk in gks:
        dd = disc_factor(gk)
        vec = np.zeros(len(dd["elements"]), dtype=complex)
        vec[dd["zero"]] = 1
        a.append(vec)
    const = 1.0
    left, right = [], []
    for th in LEFT_BOSONS:
        b = frac(l * th)
        const *= -2 * math.sin(math.pi * b)
        left.append((F(0), b))
    for th in RIGHT_BOSONS:  # right movers are functions of t = -taubar: they see g^-1
        b = frac(-l * th)
        const *= -2 * math.sin(math.pi * b)
        right.append((F(0), b))
    eps = {(F(0), F(0)): 1, (F(0), F(1, 2)): -1, (F(1, 2), F(0)): -1, (F(1, 2), F(1, 2)): 1}
    ferm = [(c / 2, [(s, t - l * v) for v in V]) for (s, t), c in eps.items()]
    return Tr(0, l, const, a, left, right, ferm, f"Z(0,{l})")


def S(z: Tr, gks: tuple) -> Tr:
    const = z.const
    left, right = [], []
    for src, dst in ((z.left, left), (z.right, right)):
        for al, be in src:
            aa, bb = F(1, 2) + al, F(1, 2) + be
            const *= e(-aa * bb)
            dst.append((be, -al - 1))
    ferm = []
    for c, chars in z.ferm:
        cc = c
        new = []
        for a, b in chars:
            cc *= e(a * b)
            new.append((b, -a))
        ferm.append((cc, new))
    a_new = [disc_factor(gk)["S"].T @ v for gk, v in zip(gks, z.A, strict=True)]
    return Tr(z.l, -z.k, const, a_new, left, right, ferm, z.word + "S")


def T(z: Tr, gks: tuple, inverse: bool = False) -> Tr:
    sgn = -1 if inverse else 1
    const = z.const * e(sgn * F(-NLF, 24)) * e(sgn * F(NRF, 24))

    def th_shift(a, b, direction):
        if direction > 0:
            return e(-a * (a + 1) / 2), (a, a + b + F(1, 2))
        return e(a * (a + 1) / 2), (a, b - a - F(1, 2))

    left = []
    for al, be in z.left:
        ph, (a2, b2) = th_shift(F(1, 2) + al, F(1, 2) + be, sgn)
        const *= e(sgn * F(1, 24)) / ph
        left.append((a2 - F(1, 2), b2 - F(1, 2)))
    right = []
    for al, be in z.right:
        ph, (a2, b2) = th_shift(F(1, 2) + al, F(1, 2) + be, -sgn)
        const *= e(-sgn * F(1, 24)) / ph
        right.append((a2 - F(1, 2), b2 - F(1, 2)))
    ferm = []
    for c, chars in z.ferm:
        cc = c
        new = []
        for a, b in chars:
            ph, (a2, b2) = th_shift(a, b, -sgn)
            cc *= ph * e(sgn * F(1, 24))
            new.append((a2, b2))
        ferm.append((cc, new))
    a_new = []
    for gk, v in zip(gks, z.A, strict=True):
        tp = disc_factor(gk)["T"]
        a_new.append(v * (tp if not inverse else tp.conj()))
    return Tr(z.k, z.l + sgn * z.k, const, a_new, left, right, ferm,
              z.word + ("t" if inverse else "T"))


def apply_word(z: Tr, word: str, gks: tuple) -> Tr:
    for ch in word:
        z = S(z, gks) if ch == "S" else T(z, gks, inverse=(ch == "t"))
    return z


@cache
def words() -> dict[tuple[int, int], list[tuple[int, str]]]:
    """For every (k, l) mod 6 with gcd(k, l, 6) = 1, up to three shortest words (start, word)
    from Z(0, start), start in {1, 5}."""
    out: dict = {}
    frontier = [((0, s), s, "") for s in (1, 5)]
    seen = set()
    for _ in range(9):
        new = []
        for (k, l), st, w in frontier:  # noqa: E741
            out.setdefault((k, l), [])
            if len(out[(k, l)]) < 3:
                out[(k, l)].append((st, w))
            for ch, nk in (("S", (l % 6, (-k) % 6)), ("T", (k, (l + k) % 6)),
                           ("t", (k, (l - k) % 6))):
                if (nk, st, len(w) + 1, ch) in seen:
                    continue
                seen.add((nk, st, len(w) + 1, ch))
                if len(out.get(nk, [])) < 3:
                    new.append((nk, st, w + ch))
        frontier = new
    return out


def _boson_factor(al: F, be: F, cut: F) -> Series:
    th = theta_series(F(1, 2) + al, F(1, 2) + be, cut + 2)
    return eta_series(cut + 2) * th.inverse()


def _eta_power(n: int, cut: F) -> Series:
    s = Series({F(0): 1}, cut)
    for _ in range(n):
        s = s * eta_series(cut).inverse()
    return Series(s.t, cut)


ONE = F(1)
HALF = F(1, 2)


def left_series(z: Tr, cut: F = ONE) -> Series:
    s = _eta_power(NLF, cut + 3)
    for al, be in z.left:
        s = s * _boson_factor(al, be, cut + 2)
    return Series(s.t, cut)


def orientation(z: Tr) -> int:
    """+1 if the stored right fermion characteristics are (k V + s, -l V + t) with s, t in
    (1/2)Z, -1 if they are the reflected (-k V + s, l V + t). Right movers are functions of
    t = -taubar: Z_R(k, l) = theta[k V, -l V](t) is consistent with S and T only through
    theta[-a, -b] = theta[a, b], and S flips the stored sign. The weight labels r of a trace with
    orientation -1 are the negatives of the physical ones."""
    a = [x for x, _ in z.ferm[0][1]]
    b = [y for _, y in z.ferm[0][1]]
    for sgn in (1, -1):
        if all(((x - sgn * z.k * v) * 2).denominator == 1 and ((y + sgn * z.l * v) * 2)
               .denominator == 1 for x, y, v in zip(a, b, V, strict=True)):
            return sgn
    raise ValueError("characteristics do not match the sector")


def right_coefficients(z: Tr) -> dict[tuple, complex]:
    """q-bar^0 coefficient of the right movers, resolved by the SO(8) weight r (light-cone
    first): sum over spin terms c * e(r.b) * [eta^{-(NRF+4)} * bosons]_{-r^2/2}; r is returned
    with the physical orientation (see `orientation`)."""
    cut = F(2)
    base = _eta_power(NRF + 4, cut + 3)
    for al, be in z.right:
        base = base * _boson_factor(al, be, cut + 2)
    out: dict = {}
    for c, chars in z.ferm:
        ranges = [[a + n for n in range(math.floor(-a) - 3, math.floor(-a) + 4)]
                  for a, _ in chars]
        for r in itertools.product(*ranges):
            h = sum(x * x for x in r) / 2
            coef = base.coeff(-h)
            if abs(coef) < 1e-12:
                continue
            ph = e(sum(x * b for x, (_, b) in zip(r, chars, strict=True)))
            out[r] = out.get(r, 0) + c * ph * coef
    sgn = orientation(z)
    return {tuple(sgn * x for x in r): v for r, v in out.items() if abs(v) > 1e-9}


# ------------------------------------------------------------------- B1 momenta


@cache
def b1_dual_vectors(key: tuple = KEY, max_h: F = HALF) -> list[tuple]:
    """All p in B1* with p^2/2 <= max_h, as (factor coordinate tuples, h); coordinates are in
    the B1 atom basis (x with p = x . basis), so the class of p is x mod 1 per factor."""
    from strings4d.leech import short_vectors_exact

    per = []
    for gm in b1_factors(key):
        inv = gm.inv()
        gi = (gm.inv()).tolist()
        vecs = []
        for v in short_vectors_exact(gi, 2 * max_h):  # dual lattice: Gram G^{-1}
            x = tuple(sum(F(int(v[i])) * F(str(inv[i, j])) for i in range(len(v)))
                      for j in range(len(v)))
            h = sum(x[i] * int(gm[i, j]) * x[j] for i in range(len(x))
                    for j in range(len(x))) / 2
            vecs.append((x, h))
        per.append(vecs)
    out = []
    for combo in itertools.product(*per):
        h = sum(c[1] for c in combo)
        if h <= max_h:
            out.append((tuple(c[0] for c in combo), h))
    return out


def _class(gk: tuple, x: tuple) -> int:
    dd = disc_factor(gk)
    return dd["index"][tuple(a % 1 for a in x)]


def resolved(z: Tr, gks: tuple, key: tuple = KEY) -> dict[tuple, complex]:
    """Massless coefficient of Z(k, l) resolved by (p, r): p in B1* (factor coordinates)."""
    ls = left_series(z)
    rc = right_coefficients(z)
    out = {}
    for xs, h in b1_dual_vectors(key):
        lc = ls.coeff(-h)
        if abs(lc) < 1e-12:
            continue
        amp = z.const * lc
        for gk, x, a in zip(gks, xs, z.A, strict=True):
            amp *= a[_class(gk, x)]
        if abs(amp) < 1e-12:
            continue
        for r, v in rc.items():
            out[(xs, r)] = out.get((xs, r), 0) + amp * v
    return {k: v for k, v in out.items() if abs(v) > 1e-9}


def gram_keys(key: tuple = KEY) -> tuple:
    return tuple(tuple(tuple(int(x) for x in row) for row in g.tolist())
                 for g in b1_factors(key))


@cache
def trace(k: int, l: int, which: int = 0, key: tuple = KEY) -> dict:  # noqa: E741
    st, w = words()[(k % 6, l % 6)][which]
    gks = gram_keys(key)
    z = apply_word(untwisted(st, gks), w, gks)
    assert (z.k % 6, z.l % 6) == (k % 6, l % 6)
    return resolved(z, gks, key)


# ------------------------------------------------------------- direct counts N0(k)


@cache
def model_basis(key: tuple = KEY) -> dict:
    """The glued model with its basis: rows of `basis` are the Gamma basis vectors in block
    coordinates (blocks in the order B1, B2, B3, B6 of the choice, atom bases)."""
    from strings4d.core_nine import _Form, equivariant_anti_isometry, glue_plan
    from strings4d.leech import _int_row_reduce

    choice = _choice(key)
    for op in (2, 4):
        bl = assemble(choice, op)
        names = list(bl)
        sizes = [bl[n][0].shape[0] for n in names]
        offs = dict(zip(names, np.cumsum([0, *sizes[:-1]]).tolist(), strict=True))
        total = sum(sizes)
        rows, ok = [], True
        for src, p, tgt in glue_plan(bl):
            pairs = equivariant_anti_isometry(_Form(*bl[src], p), _Form(*bl[tgt], p))
            if pairs is None:
                ok = False
                break
            for x, y in pairs:
                row = [F(0)] * total
                for i, v in enumerate(x):
                    row[offs[src] + i] = F(v, p)
                for i, v in enumerate(y):
                    row[offs[tgt] + i] = F(v, p)
                rows.append(row)
        if not ok:
            continue
        den = 1
        for row in rows:
            for v in row:
                den = math.lcm(den, v.denominator)
        gens = [[den * int(i == j) for j in range(total)] for i in range(total)]
        gens += [[int(v * den) for v in row] for row in rows]
        h, _, rank = _int_row_reduce(gens)
        basis = sp.Matrix(h[:total]) / den
        gtot = sp.diag(*[bl[n][0] for n in names])
        rtot = sp.diag(*[bl[n][1] for n in names])
        return {"basis": basis, "block_gram": gtot, "block_g": rtot, "offsets": offs,
                "sizes": dict(zip(names, sizes, strict=True)), "gram": basis * gtot * basis.T,
                "g": basis * rtot * basis.inv()}
    raise ValueError(key)


def sector_b1_momenta(k: int, key: tuple = KEY) -> list[tuple]:
    """Massless-candidate momenta of the g^k sector at a generic point: p in I_k* with zero
    component outside B1 (I_k = Gamma ∩ ker(g^k - 1)), i.e. p in (pi_B1 I_k)*. Returned as the
    B1 dual vectors of b1_dual_vectors that lie in that lattice."""
    from strings4d.lattice_lift import integer_kernel

    mb = model_basis(key)
    r = mb["g"]
    ik = integer_kernel(r**k - sp.eye(r.shape[0]))
    blockc = ik * mb["basis"]  # rows of I_k in block coordinates
    n1 = mb["sizes"]["B1"]
    proj = blockc[:, :n1]  # B1 components (rational)
    g1 = mb["block_gram"][:n1, :n1]
    out = []
    for xs, h in b1_dual_vectors(key):
        x = sp.Matrix([[c for part in xs for c in part]])
        vals = proj * g1 * x.T
        if all(sp.Rational(v).q == 1 for v in vals):
            out.append((xs, h))
    return out


def fock_counts(modes: list[F], max_level: F) -> dict[F, int]:
    """Number of states of a bosonic Fock space with creation operators at the given levels
    (each listed once per oscillator family, n + level for n >= 0), by total level."""
    levels = []
    for m in modes:
        x = m
        while x <= max_level:
            if x > 0:
                levels.append(x)
            x += 1
    counts = {F(0): 1}
    for lev in levels:
        new = dict(counts)
        for h, c in counts.items():
            j = 1
            while h + j * lev <= max_level:
                new[h + j * lev] = new.get(h + j * lev, 0) + c
                j += 1
        counts = new
    return counts


def left_fock(k: int) -> dict[F, int]:
    modes = [F(1)] * NLF
    for th in LEFT_BOSONS:
        ph = frac(k * th)
        modes += [F(1), F(1)] if ph == 0 else [ph, 1 - ph]
    return fock_counts(modes, F(1))


def right_states(k: int) -> dict[tuple, int]:
    """Massless right-moving states of the g^k sector: weights r = q + k V, q in Z^4 with odd
    sum (NS) or in (Z + 1/2)^4 with odd sum (R; for entries +-1/2: an odd number of minus
    signs), times the right Fock multiplicity at level 1/2 - E_bos - r^2/2."""
    modes = [F(1)] * NRF
    ebos = F(0)
    for th in RIGHT_BOSONS:
        ph = frac(k * th)
        if ph == 0:
            modes += [F(1), F(1)]
        else:
            modes += [ph, 1 - ph]
            ebos += ph * (1 - ph) / 2
    fock = fock_counts(modes, F(1))
    out = {}
    for ns in (True, False):
        base = [F(n) for n in range(-4, 5)] if ns else [F(2 * n + 1, 2) for n in range(-4, 4)]
        for q in itertools.product(base, repeat=4):
            if ns and sum(q) % 2 != 1:
                continue
            if not ns and sum(q) % 2 != 1:
                continue
            rr = tuple(a + k * v for a, v in zip(q, V, strict=True))
            lev = F(1, 2) - ebos - sum(x * x for x in rr) / 2
            if lev in fock:
                out[rr] = fock[lev]
    return out


def n0(k: int, key: tuple = KEY) -> dict[tuple, int]:
    """Signed direct count of the massless states of H_k at a generic point, by (p, r): D_k x
    left Fock x right states; R states (r_0 half-integral) count -1 (as in the traces)."""
    d = model(key)["checks"]["D"][k - 1] if k % 6 else 1
    ev = vacuum(frame_of_key(key), k)
    lf = left_fock(k)
    rs = right_states(k)
    out = {}
    for xs, h in sector_b1_momenta(k, key):
        nl = lf.get(-ev - h, 0)
        if not nl:
            continue
        for r, nr in rs.items():
            sgn = -1 if r[0].denominator == 2 else 1
            out[(xs, r)] = sgn * d * nl * nr
    return out


# ------------------------------------------------------------------ the projection


def _close(a: dict, b: dict, tol: float = 1e-8) -> bool:
    return all(abs(a.get(x, 0) - b.get(x, 0)) < tol for x in set(a) | set(b))


@cache
def invariant_states(k: int, key: tuple = KEY) -> dict[tuple, int]:
    """Signed number of g-invariant massless states of H_k (k = 1..5) at a generic point, by
    (p, r): (1/6) sum_l Z(k, l), with Z(k, l) = N0 for gcd(k, l) > 1 (g^k = e(L0 - Lbar0) = 1 on
    massless states). Checks the T-relations Z(k, l) = Z(k, l + k) on massless states, and that
    every count is an integer."""
    ls = [l for l in range(6) if math.gcd(math.gcd(k, l), 6) == 1]  # noqa: E741
    z = {l: trace(k, l, 0, key) for l in ls}  # noqa: E741
    for l in ls:  # noqa: E741
        if (l + k) % 6 in z:
            assert _close(z[l], z[(l + k) % 6]), (k, l)
    full = {}
    base = n0(k, key) if len(ls) < 6 else z[0]
    for l in range(6):  # noqa: E741
        full[l] = z.get(l, base)
    out = {}
    for x in set().union(*full.values()):
        val = sum(full[j].get(x, 0) for j in range(6)) / 6
        assert abs(val.imag) < 1e-8 and abs(val.real - round(val.real)) < 1e-8, (k, x, val)
        if round(val.real):
            out[x] = round(val.real)
    return out


def b1_gram(key: tuple = KEY) -> sp.Matrix:
    return sp.diag(*b1_factors(key))


def charge_vector(xs: tuple, key: tuple = KEY) -> tuple:
    """U(1)^6 charges q_a = p . e_a of a B1 dual vector with factor coordinates xs."""
    x = sp.Matrix([[c for part in xs for c in part]])
    q = x * b1_gram(key)
    return tuple(F(int(sp.Rational(v).p), int(sp.Rational(v).q)) for v in q)


@cache
def chiral_fermions(key: tuple = KEY) -> list[tuple]:
    """Left-handed Weyl fermions of the twisted sectors, as U(1)^6 charge vectors (with
    multiplicity): R states with r_0 = -1/2 (charge q) and the CPT images of the r_0 = +1/2
    states (charge -q); each fermion appears once in each list, so the two lists must agree."""
    minus, plus = [], []
    for k in range(1, 6):
        for (xs, r), n in invariant_states(k, key).items():
            if r[0].denominator != 2:
                continue
            assert n < 0  # fermions count with -1
            q = charge_vector(xs, key)
            (minus if r[0] < 0 else plus).extend([q] * (-n))
    neg = sorted(tuple(-c for c in q) for q in plus)
    assert sorted(minus) == neg, "CPT"
    return sorted(minus)


def anomalies(key: tuple = KEY) -> dict:
    """U(1)^6 anomalies over the left-handed fermions: c_a = Tr Q_a (mixed gravitational) and
    T_abd = Tr Q_a Q_b Q_d (cubic), with charges q_a = p . e_a. Green-Schwarz with one axion
    needs T_abd = (kappa/3)(c_a M_bd + c_b M_ad + c_d M_ab), M = G^-1 the inverse B1 metric
    (the gauge kinetic metric of these level-one U(1)s); kappa is returned when c != 0."""
    fs = chiral_fermions(key)
    n = len(fs[0])
    c = [sum(q[a] for q in fs) for a in range(n)]
    ginv = b1_gram(key).inv()
    t = {}
    for a, b, d in itertools.combinations_with_replacement(range(n), 3):
        t[(a, b, d)] = sum(q[a] * q[b] * q[d] for q in fs)
    # factorization: T_abd = (kappa/3)(c_a M_bd + c_b M_ad + c_d M_ab), M = G^{-1}
    kappas = set()
    ok = True
    for (a, b, d), val in t.items():
        s = (c[a] * ginv[b, d] + c[b] * ginv[a, d] + c[d] * ginv[a, b]) / 3
        s = F(int(sp.Rational(s).p), int(sp.Rational(s).q))
        if s == 0:
            ok = ok and val == 0
        else:
            kappas.add(val / s)
    if len(kappas) > 1:
        ok = False
    return {"n_fermions": len(fs), "trQ": c, "cubic_zero": all(v == 0 for v in t.values()),
            "factorizes": ok, "kappa": kappas.pop() if len(kappas) == 1 else None,
            "trQ_zero": all(x == 0 for x in c)}


# ----------------------------------------------------------- the Gepner point: gauge group


@cache
def gepner_planes(key: tuple = KEY) -> sp.Matrix:
    """Rows (Gamma coordinates) of the three A2(-1) spanning the right planes at the Gepner
    point, in the order B6, B3, B2."""
    mb = model_basis(key)
    n = mb["basis"].shape[0]
    rows = []
    for b in ("B6", "B3", "B2"):
        _, uw = a2_in_block(b, key)
        o = mb["offsets"][b]
        for v in uw:
            x = [0] * n
            for i, a in enumerate(v):
                x[o + i] = int(a)
            rows.append(x)
    out = sp.Matrix(rows) * mb["basis"].inv()
    assert all(v.is_integer for v in out)
    return out


@cache
def gepner_roots(key: tuple = KEY) -> dict:
    """Left lattice Gamma_L = Gamma ∩ (right planes)^perp at the Gepner point and its roots
    (Gamma coordinates), with the root components (number of roots, rank)."""
    from strings4d.core_h4 import root_components
    from strings4d.lattice_lift import integer_kernel
    from strings4d.leech import lll_gram, short_vectors_exact

    gm = model_basis(key)["gram"]
    kl = integer_kernel(gm * gepner_planes(key).T)
    gl = kl * gm * kl.T
    t, red = lll_gram([[F(int(x)) for x in row] for row in gl.tolist()])
    tb = sp.Matrix(t) * kl
    roots = [tuple(int(a) for a in sp.Matrix([v]) * tb)
             for v in short_vectors_exact(red, 2) if any(v)]
    return {"basis": kl, "gram": gl, "det": int(gl.det()), "roots": roots,
            "components": root_components(gl)}


@cache
def current_algebra(key: tuple = KEY) -> dict:
    """The left weight-one current algebra at the Gepner point: Cartan (the 22 left
    directions, as the span of Gamma_L) + root vectors e^a, with the Frenkel-Kac cocycle
    eps(a, b) = (-1)^{a U b}, U = triu(G, 1) + diag(G)/2 (that of lattice_lift.StandardLift),
    and the standard lift sigma(e^a) = (-1)^{q(a)} e^{g a}. Returns structure constants as a
    function and sigma as a matrix on the basis (h_1..h_22, e^{a_1}, ...)."""
    from strings4d.lattice_lift import StandardLift

    m = model_basis(key)
    gm, r = m["gram"], m["g"]
    gr = gepner_roots(key)
    kl = gr["basis"]
    roots = gr["roots"]
    idx = {a: i for i, a in enumerate(roots)}
    nh = kl.shape[0]
    n = nh + len(roots)
    gmi = np.array(gm.tolist(), dtype=np.int64)
    u = np.triu(gmi, 1) + np.diag(np.diag(gmi) // 2)
    lift = StandardLift(r, gm)
    ri = np.array(r.tolist(), dtype=np.int64)
    # Cartan coordinates: h in span(kl); g acts on kl rows by x -> x r, expressed back in kl
    klf = np.array(kl.tolist(), dtype=float)
    kr = np.array((kl * r).tolist(), dtype=float)
    gh = np.linalg.lstsq(klf.T, kr.T, rcond=None)[0].T  # rows: images in kl coordinates
    sig = np.zeros((n, n), dtype=complex)
    sig[:nh, :nh] = gh.T  # column convention: sigma acts on coordinate columns
    for a in roots:
        img = tuple(int(x) for x in np.array(a) @ ri)
        sig[nh + idx[img], nh + idx[a]] = (-1) ** lift.q(a)
    # root coordinates in kl basis (for [e^a, e^-a] = eps(a,-a) a)
    rootc = np.linalg.lstsq(klf.T, np.array(roots, dtype=float).T, rcond=None)[0].T
    glf = np.array(gr["gram"].tolist(), dtype=float)

    def eps(a, b):
        return (-1) ** int(np.array(a) @ u @ np.array(b) % 2)

    return {"n": n, "nh": nh, "roots": roots, "idx": idx, "sigma": sig, "eps": eps,
            "rootc": rootc, "gram_l": glf}


def ad_matrices(key: tuple = KEY) -> list[np.ndarray]:
    """ad(x) for every basis element x of the current algebra (column convention)."""
    ca = current_algebra(key)
    n, nh, roots, idx = ca["n"], ca["nh"], ca["roots"], ca["idx"]
    glf, rootc, eps = ca["gram_l"], ca["rootc"], ca["eps"]
    ads = []
    for i in range(nh):  # [h_i, e^a] = (h_i . a) e^a
        m = np.zeros((n, n), dtype=complex)
        for j in range(len(roots)):
            m[nh + j, nh + j] = glf[i] @ rootc[j]
        ads.append(m)
    for j, a in enumerate(roots):
        m = np.zeros((n, n), dtype=complex)
        for i in range(nh):  # [e^a, h_i] = -(h_i . a) e^a
            m[nh + j, i] = -(glf[i] @ rootc[j])
        for k, b in enumerate(roots):
            s = tuple(x + y for x, y in zip(a, b, strict=True))
            if s in idx:
                m[nh + idx[s], nh + k] = eps(a, b)
            elif not any(s):
                m[:nh, nh + k] = eps(a, b) * rootc[j]
        ads.append(m)
    return ads


def fixed_subalgebra(key: tuple = KEY, seed: int = 7) -> dict:
    """The sigma-invariant subalgebra g0 (the 4D gauge algebra at the Gepner point): its
    dimension, its rank (centralizer of a generic element), and its roots grouped into simple
    components by the relation 'a + b is a root' (component: number of roots, rank)."""
    ca = current_algebra(key)
    sig = ca["sigma"]
    n = ca["n"]
    w, vecs = np.linalg.eig(sig)
    fix = vecs[:, np.abs(w - 1) < 1e-8]
    q, _ = np.linalg.qr(fix)
    dim = q.shape[1]
    ads = ad_matrices(key)
    rng = np.random.default_rng(seed)
    x = q @ (rng.normal(size=dim) + 1j * rng.normal(size=dim))
    adx = sum(c * a for c, a in zip(x, ads, strict=True))
    # restrict ad x to g0
    m0 = np.linalg.lstsq(q, adx @ q, rcond=None)[0]
    ev = np.linalg.eigvals(m0)
    rank = int(np.sum(np.abs(ev) < 1e-7))
    return {"dim": dim, "rank": rank, "n": n, "eigs": ev, "basis": q, "ads": ads}


def _ad_of(vec: np.ndarray, ads: list[np.ndarray]) -> np.ndarray:
    return np.tensordot(vec, np.array(ads), axes=(0, 0))


@cache
def gauge_algebra(key: tuple = KEY, seed: int = 7) -> dict:
    """Structure of g0: a Cartan subalgebra h0 (centralizer of a generic element of g0), the
    roots of g0 as functionals on h0, and their simple components (number of roots, rank,
    number of distinct root lengths, number of long roots). Floating point (tolerance 1e-6) on
    an exact algebra."""
    fs = fixed_subalgebra(key, seed)
    q, ads = fs["basis"], fs["ads"]
    rng = np.random.default_rng(seed + 1)
    x = q @ (rng.normal(size=q.shape[1]) + 1j * rng.normal(size=q.shape[1]))
    adx = _ad_of(x, ads)
    m0 = np.linalg.lstsq(q, adx @ q, rcond=None)[0]
    w, v = np.linalg.eig(m0)
    cart = q @ v[:, np.abs(w) < 1e-7]  # Cartan subalgebra of g0 (as vectors of g_L)
    cart, _ = np.linalg.qr(cart)
    rootvec = q @ v[:, np.abs(w) >= 1e-7]
    adc = [_ad_of(cart[:, i], ads) for i in range(cart.shape[1])]
    alphas = []
    for j in range(rootvec.shape[1]):
        y = rootvec[:, j]
        alphas.append(np.array([(np.vdot(y, a @ y) / np.vdot(y, y)) for a in adc]))
    alphas = np.array(alphas)
    nroot = len(alphas)

    def find(vec):
        d = np.linalg.norm(alphas - vec, axis=1)
        i = int(np.argmin(d))
        return i if d[i] < 1e-6 else None

    adj = [[] for _ in range(nroot)]
    for i in range(nroot):
        for j in range(nroot):
            s = alphas[i] + alphas[j]
            if np.linalg.norm(s) < 1e-6 or find(s) is not None:
                adj[i].append(j)
    seen, comps = set(), []
    for i in range(nroot):
        if i in seen:
            continue
        stack, comp = [i], {i}
        while stack:
            a = stack.pop()
            for b in adj[a]:
                if b not in comp:
                    comp.add(b)
                    stack.append(b)
        seen |= comp
        comps.append(sorted(comp))
    # Killing form of g0 on h0, and root lengths alpha K^-1 alpha per component
    kil = np.array([[np.trace(a @ b) for b in adc] for a in adc])
    kinv = np.linalg.pinv(kil, rcond=1e-8, hermitian=False)  # g_L has a centre (ad = 0)
    out = []
    for comp in comps:
        sub = alphas[comp]
        rank = np.linalg.matrix_rank(sub, tol=1e-6)
        lens = sorted({round(float((x @ kinv @ x).real), 6) for x in sub})
        n_long = sum(1 for x in sub if abs((x @ kinv @ x).real - max(lens)) < 1e-6)
        out.append((len(comp), int(rank), len(lens), n_long))
    return {"dim": fs["dim"], "rank": fs["rank"], "n_roots": nroot, "components": sorted(out),
            "u1": fs["rank"] - sum(c[1] for c in out), "cartan": cart, "alphas": alphas,
            "comps": comps, "rootvec": rootvec}


# ------------------------------------------------------- the Gepner point: matter counts


def gepner_extra_momenta(k: int, key: tuple = KEY) -> list[tuple]:
    """Momenta of the g^k sector (k = 2, 3, 4) that are massless only at the Gepner point: p in
    I_k* orthogonal to the three right A2(-1), with a nonzero component outside B1 and
    p^2/2 <= -E_L. Returned as (B1 factor coordinates of the B1 component, p^2/2)."""
    from strings4d.lattice_lift import integer_kernel
    from strings4d.leech import lll_gram, short_vectors_exact

    mb = model_basis(key)
    gm, r = mb["gram"], mb["g"]
    n = gm.shape[0]
    ik = integer_kernel(r**k - sp.eye(n))
    gi = ik * gm * ik.T
    dual = gi.inv() * ik  # rows: dual basis of I_k (Gamma-coordinate rationals)
    pr = gepner_planes(key)
    # p = c . dual, c in Z^rank; p_R = 0 <=> c . (dual gm pr^T) = 0
    cons = dual * gm * pr.T
    den = 1
    for v in cons:
        den = math.lcm(den, sp.Rational(v).q)
    kern = integer_kernel(cons * den)  # integer c with p_R = 0
    basis = kern * dual
    gram = basis * gm * basis.T
    ev = -vacuum(frame_of_key(key), k)
    t, red = lll_gram([[F(str(x)) for x in row] for row in gram.tolist()])
    tb = sp.Matrix(t) * basis
    n1 = mb["sizes"]["B1"]
    binv = mb["basis"]
    out = []
    for v in short_vectors_exact(red, 2 * ev):
        if not any(v):
            continue
        p = sp.Matrix([v]) * tb
        blockc = p * binv  # block coordinates
        nrig = sum(mb["sizes"][b] for b in RIGID)
        if all(x == 0 for x in blockc[nrig:]):
            continue  # rigid part only: already in the generic count
        h = (p * gm * p.T)[0] / 2
        x1 = blockc[:n1]
        parts, o = [], 0
        for g1 in b1_factors(key):
            m = g1.shape[0]
            parts.append(tuple(F(int(sp.Rational(a).p), int(sp.Rational(a).q))
                               for a in x1[o:o + m]))
            o += m
        out.append((tuple(parts), F(int(sp.Rational(h).p), int(sp.Rational(h).q))))
    return out


@cache
def gepner_twisted_extra(k: int, key: tuple = KEY) -> dict[tuple, int]:
    """Signed g-invariant massless states of H_k added at the Gepner point, by (p_B1, r): each
    extra momentum is moved by g (orbit 2 for k = 2, 4 on B2; 3 for k = 3 on B3) while g^k = 1
    on massless states, so 1/2 (resp. 1/3) of D_k x left Fock x right states survive."""
    d = model(key)["checks"]["D"][k - 1]
    orbit = {2: 2, 4: 2, 3: 3}[k]
    lf = left_fock(k)
    rs = right_states(k)
    ev = -vacuum(frame_of_key(key), k)
    out: dict = {}
    for xs, h in gepner_extra_momenta(k, key):
        nl = lf.get(ev - h, 0)
        for r, nr in rs.items():
            sgn = -1 if r[0].denominator == 2 else 1
            val = F(sgn * d * nl * nr, orbit)
            if val:
                out[(xs, r)] = out.get((xs, r), 0) + val
    assert all(v.denominator == 1 for v in out.values())
    return {x: int(v) for x, v in out.items() if v}


def untwisted_gepner_counts(key: tuple = KEY) -> dict:
    """Untwisted massless content at the Gepner point: dim g0 (vector multiplets) and the
    numbers of chiral multiplets dim E(e(V_j)), E = sigma-eigenspace of the left currents
    paired with psi^j (j = 1, 2, 3); also at a generic point (oscillators only)."""
    ca = current_algebra(key)
    w = np.linalg.eigvals(ca["sigma"])
    lab = [round((np.angle(x) / (2 * np.pi)) % 1 * 6) % 6 for x in w]
    gen = {0: 6, 1: 2, 5: 2, 2: 4, 4: 4, 3: 4}  # oscillators: B1, B6, B3, B2 eigenvalues
    out = {"vectors": lab.count(0), "generic_vectors": gen[0]}
    for j, v in ((1, V[1]), (2, V[2]), (3, V[3])):
        e6 = int(round(6 * (v % 1))) % 6
        out[f"chiral_{j}"] = lab.count(e6)
        out[f"generic_chiral_{j}"] = gen[e6]
    return out


def untwisted_weights(j: int, key: tuple = KEY, seed: int = 11) -> dict:
    """h0-weights of the untwisted chiral matter E_j (sigma-eigenspace e(V_j)) at the Gepner
    point, evaluated on a generic element of the Cartan h0 of g0: is the weight multiset symmetric
    under w -> -w (E_j self-conjugate, i.e. vector-like), and how many weights vanish on each
    simple factor (singlets) or on all of h0 (gauge singlets)."""
    ca = current_algebra(key)
    ga = gauge_algebra(key)
    fs = fixed_subalgebra(key)
    ads = fs["ads"]
    lam = e(V[j])
    w, vecs = np.linalg.eig(ca["sigma"])
    sp_ = vecs[:, np.abs(w - lam) < 1e-8]
    q, _ = np.linalg.qr(sp_)
    rng = np.random.default_rng(seed)
    cart = ga["cartan"]
    x = cart @ (rng.normal(size=cart.shape[1]) + 1j * rng.normal(size=cart.shape[1]))
    m = np.linalg.lstsq(q, _ad_of(x, ads) @ q, rcond=None)[0]
    ev = np.linalg.eigvals(m)
    vals = sorted(ev, key=lambda z: (round(z.real, 6), round(z.imag, 6)))
    sym = all(np.min(np.abs(np.array(vals) + v)) < 1e-6 for v in vals)
    return {"dim": q.shape[1], "self_conjugate": bool(sym),
            "singlets": int(np.sum(np.abs(ev) < 1e-7))}
