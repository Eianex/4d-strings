"""R360-R364, R398: right-moving angles without spacetime supersymmetry (N = 0 allowed).

Author: opus-5.5-high (2026-12-16). Note: notes/nosusy-angles.md. Only the primes 2 and 3.

Owner direction (2026-12-16): worldsheet supersymmetry stays, spacetime supersymmetry is not an
experimental fact and must not be imposed.  core-10/12/13 selected the right twist of the 6A
model by "angles sum to 0 mod 1" (N = 1).  Here we drop that and keep only conditions that do
not need spacetime SUSY:

* the right twist is a rotation v = (v1, v2, v3) of the three internal right planes with
  6 v_j in Z (primes 2 and 3 only); unrotated planes are free, so v rotates n_rot planes and
  fits in D <= 10 - 2 n_rot;
* the lift to the right fermions (bosonised: a shift by (0, v) of the SO(8) weight lattice) has
  order M = the least multiple of the bosonic order N_b with M v in the D4 root lattice (even
  coordinate sum).  For N_b odd the lift is chosen to keep M = N_b.  M = 2 N_b means
  g^{N_b} = (-1)^F: the orbifold group is Z_M and contains (-1)^F, its sectors k >= N_b carry
  the opposite GSO (spin-statistics is the GSO of the parent theory, kept by the orbifold);
* level matching of the twisted left vacuum (frame shape on the 24 transverse bosons) against
  every right energy of every GSO class in every sector k = 1, .., M - 1 (core_nine.census,
  with M sectors in place of 6);
* for explicit lattices: core_nine.model_checks (even self-dual Gamma^{26-D,10-D}, isometry,
  characteristic polynomial, momentum level matching, square-free degeneracies), with the
  vacuum check redone over the M sectors.

Spacetime supersymmetry is only *reported*: Q = real supercharges out of 16 kept in the
untwisted sector (core_ten.supercharges); in D = 4, N = Q / 4.  For M = 2 N_b the untwisted
gravitini are all projected out (g^{N_b} = (-1)^F), so N_untw = 0; twisted-sector gravitini are
not computed here (flagged).

Tachyons are only flagged: a twisted sector whose right GSO-allowed energies include a value
< 0 that the left vacuum (< 0) can match is a candidate tachyon (sibling agent computes them).
"""

from __future__ import annotations

import itertools
from fractions import Fraction
from functools import cache
from math import gcd, lcm

from strings4d import core_nine
from strings4d.core_h4 import order_of, vacuum
from strings4d.core_nine import SIX_A, frame_from_mults, right_energies, shape_str
from strings4d.core_ten import supercharges

F = Fraction
ANGLES = (F(0), F(1, 6), F(1, 3), F(1, 2))  # one per plane, up to sign (reflections)
SIX_A_KEY = (2, 2, 2, 2)


# ------------------------------------------------------------------ R360: the right twists


def all_twists() -> list[tuple[Fraction, ...]]:
    """All right twists up to permutation and sign of each plane: multisets of three angles in
    {0, 1/6, 1/3, 1/2} (20 of them)."""
    return [tuple(sorted(t, reverse=True)) for t in itertools.combinations_with_replacement(
        ANGLES, 3)]


def bosonic_order(v) -> int:
    o = 1
    for x in v:
        o = lcm(o, F(x).denominator)
    return o


@cache
def lift(v: tuple) -> tuple[tuple[Fraction, ...], int]:
    """(lifted v, M): v_j -> v_j - 1 on some planes to minimise the spinor order M."""
    nb = bosonic_order(v)
    best = None
    for shift in itertools.product((0, 1), repeat=len(v)):
        w = tuple(F(x) - s for x, s in zip(v, shift, strict=True))
        m = nb if sum(nb * x for x in w) % 2 == 0 else 2 * nb
        if best is None or m < best[1]:
            best = (w, m)
    return best


def n_rot(v) -> int:
    return sum(1 for x in v if F(x) % 1)


def d_max(v) -> int:
    return 10 - 2 * n_rot(v)


def susy_n(v) -> int:
    """Untwisted-sector real supercharges Q (of 16); 0 whenever M = 2 N_b."""
    w, m = lift(v)
    if m != bosonic_order(v):
        return 0
    return supercharges(tuple(v))


def n4(v) -> int:
    """4D N (untwisted sector): Q / 4."""
    return susy_n(v) // 4


@cache
def right_table(v: tuple, upto: int) -> dict[int, frozenset]:
    w, _ = lift(v)
    return {k: frozenset(right_energies(w, k)) for k in range(1, upto)}


def group_order(frame: dict[int, int], v: tuple) -> int:
    """Order of the orbifold group: lcm of the left order and the right spinor order M."""
    return lcm(order_of(frame), lift(v)[1])


def level_matches(frame: dict[int, int], v: tuple) -> bool:
    """Vacuum level matching in all nontrivial sectors k = 1, .., T - 1, T = group_order."""
    t = group_order(frame, v)
    tab = right_table(v, t)
    for k in range(1, t):
        nk = t // gcd(t, k)
        el = vacuum(frame, k)
        if any((nk * (el - e)).denominator != 1 for e in tab[k]):
            return False
    return True


def census(v: tuple, dim: int) -> list[tuple[int, int, int, int]]:
    """Order-6 left shapes (cyclotomic multiplicities a1, a2, a3, a6), a1 >= D - 2, that level
    match v (complete: a1 + a2 + 2 a3 + 2 a6 = 24).  Returned as frame keys (m1, m2, m3, m6)."""
    if dim > d_max(v):
        return []
    out = []
    for a6 in range(13):
        for a3 in range(13):
            for a2 in range(25):
                a1 = 24 - a2 - 2 * a3 - 2 * a6
                if a1 < max(dim - 2, 0):
                    continue
                fr = frame_from_mults(a1, a2, a3, a6)
                if order_of(fr) == 6 and level_matches(fr, v):
                    out.append(tuple(fr[d] for d in (1, 2, 3, 6)))
    return out


def twist_table() -> list[dict]:
    """R360: every twist with its orders, SUSY count and whether 6A level matches."""
    out = []
    for v in all_twists():
        w, m = lift(v)
        out.append({"v": v, "lift": w, "Nb": bosonic_order(v), "M": m, "Q": susy_n(v),
                    "n_rot": n_rot(v), "Dmax": d_max(v), "sixA": level_matches(SIX_A, v),
                    "susy_angles": supercharges(tuple(v)) > 0})
    return out


def six_a_dimensions() -> dict[tuple, list[int]]:
    """R361: for every 6A-level-matching twist with at least one rotated plane, the D in 3..10
    allowed by the left (a1 = 8 >= D - 2) and the right (D <= 10 - 2 n_rot)."""
    return {r["v"]: list(range(3, min(r["Dmax"], 10) + 1))
            for r in twist_table() if r["sixA"] and r["n_rot"]}


# --------------------------------------------------------- R362: census of shapes by twist


@cache
def shape_census_counts(dim: int = 4) -> dict[tuple, int]:
    """{v: number of level-matching order-6 left shapes in dimension D}."""
    return {v: len(census(v, dim)) for v in all_twists() if n_rot(v) and dim <= d_max(v)}


# ------------------------------------------------------------- R363: explicit 6A lattices


def twist_name(v) -> str:
    return "NS(" + ",".join(f"{F(x).numerator}/{F(x).denominator}" if x else "0"
                             for x in v) + ")"


def register(v) -> str:
    """Register v in core_nine.TWISTS (generic block signatures) and return its name."""
    name = twist_name(v)
    core_nine.TWISTS.setdefault(name, tuple(F(x) for x in v))
    return name


def lattice_checks(m: dict, frame: dict[int, int], dim: int, v: tuple) -> dict:
    """core_nine.model_checks for the generic twist, with the vacuum check over the M sectors."""
    name = register(v)
    c = core_nine.model_checks(m, frame, dim, name)
    c["vacuum_M"] = level_matches(frame, v)
    c["momenta_ok"] = all(s["momenta_ok"] for s in _sectors(m, frame, dim, name))
    keys = ("even_unimodular", "signature", "isometry", "order6", "charpoly", "even_power",
            "rootless", "vacuum_M", "momenta_ok")
    c["ok"] = all(c[k] for k in keys) and all(c["D"])
    return c


def _sectors(m, frame, dim, name):
    # model_checks already returned per-sector data only through "D"; recompute momenta here
    import sympy as sp

    from strings4d.lattice_lift import integer_kernel

    gm, r = m["gram"], m["g"]
    one = sp.eye(gm.shape[0])
    out = []
    for k in range(1, 6):
        nk = 6 // gcd(6, k)
        ker = integer_kernel(r**k - one)
        if not ker.shape[0]:
            out.append({"momenta_ok": True})
            continue
        inv = (ker * gm * ker.T).inv()
        out.append({"momenta_ok": all((nk * inv[i, i] / 2).q == 1 for i in range(inv.shape[0]))
                    and all((nk * inv[i, j]).q == 1 for i in range(inv.shape[0])
                            for j in range(i))})
    return out


def realize_six_a(v: tuple, dim: int, tries: int = 40) -> dict | None:
    """First library model of 6A with right twist v in dimension D (rootless, as core_nine)."""
    name = register(v)
    from strings4d.core_h4 import cyclotomic_multiplicities

    a = cyclotomic_multiplicities(SIX_A)
    mults = (a[1], a[2], a[3], a[6])
    for choice in core_nine.search_blocks(mults, dim, limit=tries, twist=name):
        m = core_nine.build(choice)
        if m is None:
            continue
        c = lattice_checks(m, SIX_A, dim, v)
        if c["ok"]:
            return {"choice": choice, "checks": c}
    return None


# ------------------------------------------------------------ R364: obvious tachyon flags


def tachyon_flags(frame: dict[int, int], v: tuple) -> list[tuple[int, Fraction, Fraction]]:
    """Sectors k (1 <= k < M) where the right side has a GSO-allowed state with E_R < 0 and the
    left vacuum E_L <= E_R could reach it: (k, E_L, min E_R).  Only a flag: momenta, oscillators
    and the projection are not computed."""
    w, _ = lift(v)
    bos = lcm(order_of(frame), bosonic_order(v))
    out = []
    for k in range(1, group_order(frame, v)):
        if k % bos == 0:  # g^k = (-1)^F: bosons untwisted, E_L - E_R in Z + 1/2 for the NS vacuum
            continue
        el = vacuum(frame, k)
        er = min_right_energy(w, k)
        if er < 0 and el <= er:
            out.append((k, el, er))
    return out


def min_right_energy(w: tuple, k: int) -> Fraction:
    """Lowest right-moving energy (not mod 1) in the k-th sector over the GSO-allowed classes."""
    ww = (F(0), *(k * x for x in w))
    bos = sum((x % 1) * (1 - x % 1) / 2 for x in ww[1:])
    best = None
    for r in itertools.product(range(-3, 4), repeat=4):
        if sum(r) % 2:
            e = F(-1, 2) + bos + sum((a + b) ** 2 for a, b in zip(r, ww, strict=True)) / 2
            best = e if best is None else min(best, e)
    for s in itertools.product((F(1, 2), F(-1, 2), F(3, 2), F(-3, 2), F(5, 2), F(-5, 2)),
                               repeat=4):
        if sum(1 for x in s if x < 0) % 2 == 0:
            e = F(-1, 2) + bos + sum((a + b) ** 2 for a, b in zip(s, ww, strict=True)) / 2
            best = min(best, e)
    return best


__all__ = ["SIX_A", "shape_str"]


# ------------------------------------------- R363 data: explicit rootless 6A lattices found
# Library choices found by realize_six_a (deterministic search order, tries=40); each passes
# lattice_checks.  Keys: (right twist v, D).  N = 0 models are the candidates for the tachyon
# analysis (sibling agent): build with core_nine.build(choice).

def _v(*xs):
    return tuple(F(x) for x in xs)


REALIZED_SIX_A = {
    # D = 4
    (_v("1/6", "1/6", 0), 4): {"B1": ("U", "U", "D4"), "B2": ("D4(3)",), "B3": ("E8(2)",),
                               "B6": ("A2(2)", "A2(2)", "A2(-2)", "A2(-2)")},
    (_v("1/2", "1/6", 0), 4): {"B1": ("A2(-1)", "A2(2)", "A2(2)", "A2(2)"),
                               "B2": ("A2(2)", "A2(2)", "A2(-2)"), "B3": ("A2xD4",),
                               "B6": ("A2(-1)", "A2(2)", "A2(2)")},
    (_v("1/3", "1/6", "1/6"), 4): {"B1": ("A2(2)", "D4(3)"), "B2": ("A2(2)", "A2(2)"),
                                   "B3": ("A2", "A2(-1)", "A2(2)", "A2(2)", "A2(2)"),
                                   "B6": ("A2(-2)", "A2(-2)", "D4")},
    (_v("1/2", "1/3", "1/6"), 4): {"B1": ("A2(2)", "D4(3)"), "B2": ("A2(-2)", "D4"),
                                   "B3": ("A2", "A2", "A2", "A2(-1)", "A2(2)"),
                                   "B6": ("A2(-1)", "D4")},
    (_v("1/2", "1/2", "1/3"), 4): {"B1": ("A2(2)", "D4(3)"), "B2": ("D4", "D4(-1)"),
                                   "B3": ("A2", "A2", "A2", "A2(-1)", "A2(2)"),
                                   "B6": ("D4",)},
    (_v("1/3", 0, 0), 4): {"B1": ("A2(-2)", "A2(-2)", "E6"), "B2": ("A2(2)", "A2(2)"),
                           "B3": ("A2(2)", "A2(-2)", "E6"), "B6": ("A2(2)", "A2(2)")},
    (_v("1/3", "1/3", 0), 4): {"B1": ("A2(-1)", "A2(2)", "D4"), "B2": ("A2(2)", "A2(2)"),
                               "B3": ("A2(-2)", "A2(-2)", "E8"), "B6": ("A2(2)", "A2(2)")},
    (_v("1/2", "1/2", 0), 4): {"B1": ("A2(-1)", "A2(2)", "A2(2)", "A2(2)"),
                               "B2": ("A2(-2)", "A2(-2)", "D4"), "B3": ("A2xD4",),
                               "B6": ("A2(2)", "A2(2)")},
    (_v("1/3", "1/3", "1/3"), 4): {"B1": ("A2(2)", "D4(3)"), "B2": ("A2(2)", "A2(2)"),
                                   "B3": ("A2(-1)", "A2(-1)", "A2(2)", "A2(-2)", "E6"),
                                   "B6": ("A2(2)", "A2(2)")},
    # D = 6
    (_v("1/3", 0, 0), 6): {"B1": ("A2(-1)", "A2(2)", "A2(2)"), "B2": ("A2(2)", "A2(2)"),
                           "B3": ("A2(2)", "A2(-2)", "E6"), "B6": ("A2(2)", "A2(2)")},
    (_v("1/6", "1/6", 0), 6): {"B1": ("D4(3)",), "B2": ("D4(3)",), "B3": ("A2xD4",),
                               "B6": ("A2(-1)", "A2(-1)", "A2(2)", "A2(2)")},
    (_v("1/2", "1/6", 0), 6): {"B1": ("D4(3)",), "B2": ("A2(-1)", "D4"), "B3": ("A2xD4",),
                               "B6": ("A2(-2)", "D4")},
}


def realized_checks(v: tuple, dim: int) -> dict:
    m = core_nine.build(REALIZED_SIX_A[(tuple(v), dim)])
    return lattice_checks(m, SIX_A, dim, tuple(v))


# -------------------------------------------- R362: the order doubling of the lattice lift


def minus_signature(frame: dict[int, int], v: tuple) -> tuple[int, int]:
    """Signature of the (-1)-eigenlattice of g^3 (left: Phi2 and Phi6 directions of the shape;
    right: 2 per plane with 3 v_j half-odd)."""
    from strings4d.core_h4 import cyclotomic_multiplicities

    a = cyclotomic_multiplicities(frame)
    right = sum(2 for x in v if (3 * F(x)) % 1 == F(1, 2))
    return a[2] + 2 * a[6], right


def first_build(v: tuple, dim: int) -> dict | None:
    """First glued library lattice (no checks) for 6A with right twist v."""
    name = register(v)
    for choice in core_nine.search_blocks((8, 4, 4, 2), dim, limit=10, twist=name):
        m = core_nine.build(choice)
        if m is not None:
            return m
    return None


# ----------------------------------------- R364: strict localisation L without spacetime SUSY


ORIENTED = tuple(F(i, 6) for i in range(6))


def l_census(n: int = 3) -> dict[tuple, dict]:
    """Oriented plane spectra (one angle per Gepner plane, any sum) that contain 1/6 and 1/3
    (necessary for L) with core_ten's census: {t: {L, Q, M}}."""
    from strings4d.core_ten import spectrum_census

    out = {}
    for rest in itertools.combinations_with_replacement(ORIENTED, n - 2):
        t = tuple(sorted((F(1, 6), F(1, 3), *rest)))
        if t in out:
            continue
        r = spectrum_census(t)
        out[t] = {"L": r["L"], "Q": r["Q"], "T": r["T"], "M": lift(t)[1],
                  "Nb": bosonic_order(t)}
    return out
