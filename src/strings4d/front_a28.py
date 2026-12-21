"""Front A-28: Z6-I with the triality lock, counted as a whole (not per fixed point).

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-28.md (R2220-R2227). Issue #605.
Primes 2 and 3 only.

Setting (front-a-27, front-b-35): heterotic string with a 6A-shaped left twist w on a rank-24
even unimodular N, right twist Z6-I (spacetime plane K = A2, right lattice E6) or Z6-II, U(1)^6
charges in I = N^w ∩ K^perp. Sector k has charges in I* + k h (h the shift). Massless charged
states of the 1/6 sector have charge norm exactly 1/3 (the ladder, R1801); theta^2 states have a
left momentum P = p + y of norm 2/3, p in I (gauge charge), y in the (-1)-eigenspace J of w.

Four ingredients:

* ``sm_norm``: the smallest charge norm of a Standard-Model state when SU(3), SU(2), U(1)_Y sit
  at levels (k3, k2, kY) with Cartan inside I (a level-k weight has 1/k of its level-1 norm;
  hypercharge contributes 2 Y^2 / kY). With k2 = k3 = k and kY = 5k/3, the 10 of SU(5) (Q, u^c,
  e^c) costs 6/(5k) and the 5bar (d^c, L) 4/(5k). The 1/6 sector holds only norm 1/3, so a quark
  there needs k >= 18/5 (R2220).
* ``d2_exponents``: D_2 = 3^(2 + nu - c_J/2) with nu = v_3(D_1) and c_J in {0, 2} the 3-rank of
  disc(J); so v_3(D_2) > v_3(D_1) always (R2222).
* ``orbit_charges``: the U(1)^6 charge c = (1/l) sum_j w^j alpha of every w-orbit of roots of N
  orthogonal to K (the only candidates for untwisted gauge bosons, R1840); ``has_level6_su3``
  looks for an SU(3) at level 6 (an A2 of norm-1/3 charges) before any shift projection (R2225).
* ``a2_12_z6i_model``: the Z6-I model on N(A2^12) with the M12 element of cycle type 1.2.3.6
  (niemeier_a2.PERM_6B) and spacetime plane the fixed A2 component, i.e. colour from the 6-cycle
  at level 6 (R2226).
"""

from __future__ import annotations

import json
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp

DATA = Path(__file__).resolve().parents[2] / "tests" / "data"
LEVELS = (2, 3, 6)                       # the levels the lock allows (3 | N, R2183)
THETA1_NORM = Fr(1, 3)                   # charge norm of every charged 1/6-sector state (R1801)
THETA2_NORM = Fr(2, 3)                   # |P|^2 of a charged theta^2 state (p^2 + y^2)

# Standard-Model fields as left-handed Weyl fermions: (coloured, SU(2) doublet, Y)
SM = {"Q": (True, True, Fr(1, 6)), "u^c": (True, False, Fr(-2, 3)),
      "d^c": (True, False, Fr(1, 3)), "L": (False, True, Fr(-1, 2)),
      "e^c": (False, False, Fr(1))}


# ================================================================ R2220: the size of a quark

def sm_norm(field: str, k3, k2, ky) -> Fr:
    """Smallest U(1)^6 charge norm of `field`: 2/(3 k3) for a colour (anti)triplet weight,
    1/(2 k2) for a doublet weight and 2 Y^2 / kY (level k = 2 |y|^2 for a charge q . y)."""
    col, dbl, y = SM[field]
    return (Fr(2, 3) / Fr(k3) if col else Fr(0)) + (Fr(1, 2) / Fr(k2) if dbl else Fr(0)) \
        + 2 * y * y / Fr(ky)


def equal_level_norms(k) -> dict[str, Fr]:
    """sm_norm at k2 = k3 = k, kY = 5k/3."""
    return {f: sm_norm(f, k, k, Fr(5 * k, 3)) for f in SM}


def theta1_fits(field: str, k3, k2, ky) -> bool:
    return sm_norm(field, k3, k2, ky) <= THETA1_NORM


def min_level_theta1() -> Fr:
    """Smallest k (k2 = k3 = k, kY = 5k/3) with Q (and u^c) inside the 1/6 sector: 6/(5k) <= 1/3."""
    return Fr(6, 5) / THETA1_NORM


# ================================================================ R2222: D_2 versus D_1

def v3(n: int) -> int:
    n, e = abs(int(n)), 0
    while n and n % 3 == 0:
        n, e = n // 3, e + 1
    return e


def nu(d_l: int, i: int) -> int:
    """v_3(D_1) for D_1 = 3 D_L / i (R1440)."""
    return 1 + v3(d_l) - v3(i)


def d2_exponents(d_l: int, i: int) -> tuple[int, int]:
    """The two possible v_3(D_2) = 2 + nu - c_J/2 (c_J = 0 or 2): (nu + 2, nu + 1)."""
    n = nu(d_l, i)
    return n + 2, n + 1


def c_j_from(d_l: int, i: int, d2: int) -> int:
    """c_J read back from an observed D_2 (must be 0 or 2)."""
    return 2 * (2 + nu(d_l, i) - v3(d2))


# ================================================================ R2224: the Z6-I count

def theta1_species_net(d1: int, d2: int, ks, theta2_anti: int = 0) -> int:
    """Net number of the species living in the 1/6 sector (Q, or u^c and d^c in the mirror
    labelling), summed over its distinct U(1)^6 weights at one SM weight: each contributes
    D_1 - D_2 k(p) (R1762), and theta^2 can only remove (its coloured states have the other
    triality)."""
    return sum(d1 - d2 * k for k in ks) - theta2_anti


def pure_fixed_point_solutions(d1s=(3, 6, 12, 15, 18, 21, 24, 36), d2s=(3, 9, 27)) -> list:
    """(D_1, D_2, ks) with theta1_species_net = 3 and every k = 0 and no theta^2 removal, among
    D_1 multiple of 3 (chirality) and D_2 a power of 3: only D_1 = 3, one weight."""
    out = []
    for d1 in d1s:
        for d2 in d2s:
            for m in range(1, 4):
                if theta1_species_net(d1, d2, [0] * m) == 3:
                    out.append((d1, d2, m))
    return out


def smallest_balances(d1: int, d2: int, kmax: int = 3, rmax: int = 3) -> list[tuple[int, int]]:
    """(k, r) with D_1 - D_2 k - r (D_2 / 3) = 3, r = theta^2 removal in units of D_2/3."""
    return [(k, r) for k in range(kmax + 1) for r in range(rmax + 1)
            if d1 - d2 * k - r * (d2 // 3) == 3]


# ================================================================ R2225: level-6 colour scan

def _roots(name: str) -> tuple[sp.Matrix, list[tuple[int, ...]]]:
    from strings4d.front_b22 import GLUE, positive_roots
    from strings4d.rigid_wilson_lines import cartan
    comps = GLUE[name][0]
    form = sp.diag(*[cartan(k, n) for k, n in comps])
    roots, off = [], 0
    for k, n in comps:
        for r in positive_roots(k, n):
            v = [0] * 24
            v[off:off + n] = r
            roots.append(tuple(v))
            roots.append(tuple(-x for x in v))
        off += n
    return form, roots


def orbit_charges(form: sp.Matrix, w: sp.Matrix, plane: sp.Matrix,
                  roots: list[tuple[int, ...]]) -> dict[tuple[int, Fr], list[tuple]]:
    """{(orbit length l, c^2): [c]} for the w-orbits of the roots orthogonal to `plane` (rows),
    c = (1/l) sum_j w^j alpha (row vectors, x -> x w), in the coordinates of `form`."""
    fm = np.array(form.tolist(), dtype=object)
    wm = np.array(w.tolist(), dtype=object)
    kk = np.array(plane.tolist(), dtype=object)
    inl = [r for r in roots
           if not plane.rows or not any(np.array(r, dtype=object) @ fm @ kk.T)]
    seen, out = set(), {}
    for r in inl:
        if r in seen:
            continue
        orb, x = [], np.array(r, dtype=object)
        while tuple(x) not in orb:
            orb.append(tuple(x))
            x = x @ wm
        seen.update(orb)
        s = sum(np.array(o, dtype=object) for o in orb)
        c = tuple(Fr(int(t), len(orb)) for t in s)
        cv = np.array(c, dtype=object)
        out.setdefault((len(orb), Fr(cv @ fm @ cv)), []).append(c)
    return out


def has_level6_su3(form: sp.Matrix, charges: dict) -> bool:
    """An A2 among the charges of norm 1/3: c1 . c2 = -1/6 and c1 + c2 again a charge."""
    fm = np.array(form.tolist(), dtype=object)
    third = [c for (_, n2), v in charges.items() if n2 == Fr(1, 3) for c in v]
    st = set(third)
    arr = [np.array(c, dtype=object) for c in third]
    return any(a @ fm @ b == Fr(-1, 6) and tuple(a + b) in st for a in arr for b in arr)


def blocks_from_labels(name: str, host: int, labels) -> tuple[sp.Matrix, ...]:
    """Root-coordinate blocks of a front_b22 census element from its class labels."""
    from strings4d import front_b22 as f22
    from strings4d.front_b22 import GLUE
    out = []
    for j, ((kind, n), lab) in enumerate(zip(GLUE[name][0], labels, strict=True)):
        cs = [c for c in f22.component_classes(kind, n, j == host) if c.label == lab]
        out.append(sp.Matrix(cs[0].matrix))
    return tuple(out)


def census_element(name: str, host: int, labels) -> tuple[sp.Matrix, sp.Matrix]:
    """(w, plane rows) of a census element in root coordinates."""
    from strings4d import front_b22 as f22
    blocks = blocks_from_labels(name, host, labels)
    h = f22.Hit(name, host, (), tuple(tuple(tuple(int(x) for x in r) for r in b.tolist())
                                      for b in blocks), 0, 0, 0, 0)
    u, v = f22.hit_plane(h)
    return f22.hit_element(h), sp.Matrix.vstack(u, v)


def census_model_profile(row: dict) -> dict:
    """Orbit-charge profile of one front_b29 census model (row of front_b29_z6i.json)."""
    name = row["lattice"]
    form, roots = _roots(name)
    w, plane = census_element(name, row["host"], row["classes"])
    ch = orbit_charges(form, w, plane, roots)
    return {"third": sum(len(v) for (_, n2), v in ch.items() if n2 == Fr(1, 3)),
            "two_thirds": sum(len(v) for (_, n2), v in ch.items() if n2 == Fr(2, 3)),
            "one": sum(len(v) for (_, n2), v in ch.items() if n2 == 1),
            "su3_level6": has_level6_su3(form, ch)}


def census_rows() -> list[dict]:
    return json.loads((DATA / "front_b29_z6i.json").read_text())["models"]


def census_level6_scan(rows=None) -> Counter:
    """Counter over (lattice, D_1, #norm-1/3 orbit charges, SU(3)_6 present)."""
    out = Counter()
    for r in rows if rows is not None else census_rows():
        p = census_model_profile(r)
        out[(r["lattice"], r["d1"], p["third"], p["su3_level6"])] += 1
    return out


def toy_a2_six_cycle() -> tuple[sp.Matrix, sp.Matrix, sp.Matrix, list]:
    """Control for has_level6_su3: A2^6 with w the cyclic permutation of the six components
    (orthogonal 6-orbits, c^2 = 2/6) and no plane."""
    from strings4d.front_b22 import positive_roots
    a2 = sp.Matrix([[2, -1], [-1, 2]])
    form = sp.diag(*([a2] * 6))
    w = sp.zeros(12, 12)
    for i in range(6):
        j = (i + 1) % 6
        w[2 * i:2 * i + 2, 2 * j:2 * j + 2] = sp.eye(2)
    roots = []
    for i in range(6):
        for r in positive_roots("A", 2):
            v = [0] * 12
            v[2 * i:2 * i + 2] = r
            roots += [tuple(v), tuple(-x for x in v)]
    return form, w, sp.zeros(0, 12), roots


# ================================================================ R2223: one net per coset

def uniformity_summary() -> dict:
    return json.loads((DATA / "front_a28_uniform.json").read_text())


# ================================================================ R2226: N(A2^12), colour = 6-cycle

def a2_12_z6i_model():
    """Z6-I model on N(A2^12): M12 element PERM_6B (cycles 1, 2, 3, 6), spacetime plane = the
    fixed A2 component 0, right lattice E6 with the Z6-I class C3C6C6."""
    from strings4d.front_b19 import GeneralGluedModel, z6i_twist
    from strings4d.niemeier_a2 import LEFT_FORM, element_6b, niemeier_a2_basis
    from strings4d.niemeier_e6 import E6_CARTAN
    u, v = sp.zeros(1, 24), sp.zeros(1, 24)
    u[0], v[1] = 1, 1
    return GeneralGluedModel(niemeier_a2_basis(), LEFT_FORM, element_6b(), u, v, E6_CARTAN,
                             z6i_twist())


def a2_12_report() -> dict:
    from strings4d import front_b25 as f25
    from strings4d.front_b19 import nsv
    from strings4d.niemeier_a2 import LEFT_FORM, PERM_6B, element_6b
    m = a2_12_z6i_model()
    roots = []
    from strings4d.front_b22 import positive_roots
    for i in range(12):
        for r in positive_roots("A", 2):
            v = [0] * 24
            v[2 * i:2 * i + 2] = r
            roots += [tuple(v), tuple(-x for x in v)]
    plane = sp.Matrix([[1, 0] + [0] * 22, [0, 1] + [0] * 22])
    ch = orbit_charges(LEFT_FORM, element_6b(), plane, roots)
    return {"perm": PERM_6B,
            "consistent": (m.is_even_unimodular() and m.preserved() and m.g_cubed_even()
                           and all(m.spin_quantised(k) for k in (1, 2, 3))),
            "D": tuple(int(nsv(m, k)) for k in (1, 2, 3)),
            "orbits": {f"{ln}:{n2}": len(v) for (ln, n2), v in sorted(ch.items())},
            "su3_level6": has_level6_su3(LEFT_FORM, ch),
            "chiral_cosets": len(f25.chiral_shifts(m))}


# ================================================================ engine read-out (slow tests)

def engine_rows(index: int, coset: int) -> Counter:
    """Exact-engine nets of one chiral coset of census model `index`, grouped by
    (family / opposite / other, charge norm, nets per sector pair (0), (1,5), (2,4), (3)), one of
    each pair +-p, oriented so the 1/6-sector entry of a family charge is positive."""
    from strings4d import front_a3 as fa
    from strings4d import front_b25 as f25
    row = census_rows()[index]
    blocks = blocks_from_labels(row["lattice"], row["host"], row["classes"])
    m = f25.z6_model_on_a2(row["lattice"], blocks, row["host"], "Z6-I")
    key, a = list(f25.chiral_shifts(m).items())[coset]
    orb = f25.orbifold(m, a, "Z6-I")
    spec = fa.spectrum(orb)
    b = sp.Matrix(orb.I.basis)
    gi = (b * orb.gram_l * b.T).inv()
    idx = f25.index_by_pair(spec)
    fam = set(f25.family_charges(spec))
    out, seen = Counter(), set()
    for ch, r in idx.items():
        if not any(r.values()) or not any(ch):
            continue
        neg = tuple(-x for x in ch)
        if neg in seen:
            continue
        seen.add(ch)
        tag = "fam" if ch in fam else ("fam" if neg in fam else "other")
        if neg in fam:
            ch, r = neg, {p: -n for p, n in r.items()}
        row_ = tuple(r.get(p, 0) for p in f25.PAIRS)
        flip = tuple(-x for x in row_)
        if tag == "other" and (sum(row_) < 0 or (sum(row_) == 0 and row_ < flip)):
            row_ = tuple(-x for x in row_)
        out[(tag, Fr((sp.Matrix([ch]) * gi * sp.Matrix(ch))[0]), row_)] += 1
    return out


__all__ = ["LEVELS", "SM", "a2_12_report", "a2_12_z6i_model", "c_j_from", "census_level6_scan",
           "census_model_profile", "d2_exponents", "engine_rows", "equal_level_norms",
           "has_level6_su3", "min_level_theta1", "nu", "orbit_charges",
           "pure_fixed_point_solutions", "sm_norm", "smallest_balances", "theta1_fits",
           "theta1_species_net", "toy_a2_six_cycle", "uniformity_summary"]
