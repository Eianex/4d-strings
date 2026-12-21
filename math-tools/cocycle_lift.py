"""Part 11: the cocycle lift of the shear and of the Δ(54) mirror on the twisted ground states of
the Leech 3-family model (class 1728), and the equal-action coincidence of part 10.

Setting (parts 7–10): `strings4d.z6ii_chirality.model(1728)`, twist g = 6A ⊕ Z6-II, family labels
M₁ = N₁/(1 − g)N₁* ≅ (ℤ/3)² with the symplectic form ⟨(a, b), (a', b')⟩ = ab' − a'b. The three
g-twisted ground states carry the Heisenberg group Δ(27) = ⟨X, Z⟩, U_(a,b) = X^a Z^b. The shear σ_S
acts on M₁ as the transvection S fixing the line H₀ = {(0, b)} (the Z-line) and on the ground
states as c·D, D = diag(1, 1, ω) (part 10). The scalar c is the cocycle lift.

**1. The class tensors (exact group theory; the dictionary is `heuristic`).** A Yukawa coupling of
three twisted fields is a sum over the classes c ∈ M₁ of the connecting vector,

    Y = Σ_c Θ_c 𝒯_c,

with Θ_c the classical instanton sum of the class (part 8) and 𝒯_c a tensor in T⊗T⊗T'. We impose
on the family (𝒯_c)_c:

* (R1) each 𝒯_c is Δ(27)-invariant (translations do not change the connecting vector);
* (R2) "position": there is a Lagrangian line L ⊂ M₁ such that for ℓ ∈ L the relative operator
  R_ℓ = U_ℓ ⊗ U_ℓ⁻¹ ⊗ 1 acts on 𝒯_c by ω^{⟨ℓ, c⟩}. In a symmetric orbifold L is the line of the
  space-group selection rule (the fixed-point label is conserved at zero connecting vector);
* (R3) equivariance: 𝒯_{S c} = χ · (D ⊗ D ⊗ D) 𝒯_c, with χ = c₁ c₁ c₄ the product of the lift
  scalars (invariant under the quantum ℤ6, since 1 + 1 + 4 ≡ 0 mod 6).

`class_tensor_solutions` solves (R1)–(R3) as a linear system (243 unknowns) for each line L and
each cube root χ, and reports whether the zero-class tensor 𝒯_0 (the unsuppressed, coincident
coupling) can be nonzero, and which coupling the sum Σ Θ_c 𝒯_c spans when Θ is constant on the
shear orbits (exactly what the lattice gives, part 10).

**2. The equal-action coincidence (`numerical`, exact lattice data, float enumeration ±1e-9).** On
the T1T1T4 connecting lattice R (no Φ2 component) the action form of part 8 is
Q = |E₃v|²₊ + |E₆v|²₊/3; we check Q(v) = |(1 − g)v|²₊ / 3 exactly, compute Aut(R, 3Q) with PARI
`qfauto`, and its orbits on the vectors with Q = 2.

**3. R-charges (`heuristic`).** From the right-moving plane angles of the Δ(54) elements (part 10)
and the H-momenta, the left-moving vacuum phases λ_k that make every allowed cubic coupling
(T1T1T4, T1T2T3, T2T2T2) carry exactly the phase of W, in the gauge λ₁ = λ₄ = 0.

Usage: python math-tools/cocycle_lift.py        (§1 instant; §2 ≈ 20 s; §3 ≈ 1–2 min, cypari2)
"""

from __future__ import annotations

import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # small SVDs; threads only thrash on a shared machine
from collections import Counter  # noqa: E402
from fractions import Fraction  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

W3 = np.exp(2j * np.pi / 3)
POINTS = [(a, b) for a in range(3) for b in range(3)]


# ------------------------------------------------------------------ 1. the class tensors

def heisenberg(conj: bool = False) -> dict:
    """X, Z, the shear's Weil operator D = diag(1, 1, ω) and the mirror P: e_i ↦ e_{−i}
    (complex conjugates for the 3̄ of the T2 sector)."""
    x = np.zeros((3, 3), complex)
    p = np.zeros((3, 3), complex)
    for i in range(3):
        x[(i + 1) % 3, i] = 1
        p[(-i) % 3, i] = 1
    z = np.diag([W3 ** i for i in range(3)])
    d = np.diag([1, 1, W3])
    if conj:
        x, z, d = x.conj(), z.conj(), d.conj()
    return {"X": x, "Z": z, "D": d, "P": p}


def u_op(c: tuple[int, int], h: dict) -> np.ndarray:
    return np.linalg.matrix_power(h["X"], c[0] % 3) @ np.linalg.matrix_power(h["Z"], c[1] % 3)


def symp(c: tuple[int, int], e: tuple[int, int]) -> int:
    return (c[0] * e[1] - e[0] * c[1]) % 3


def shear(c: tuple[int, int]) -> tuple[int, int]:
    """The transvection S fixing H₀ = {(0, b)}: D X D⁻¹ = X Z, D Z D⁻¹ = Z."""
    return (c[0] % 3, (c[1] + c[0]) % 3)


def lines() -> dict[str, tuple[int, int]]:
    return {"H0 (Z-line, fixed by the shear)": (0, 1), "X-line": (1, 0),
            "XZ-line": (1, 1), "XZ²-line": (1, 2)}


def y_d(d: int) -> np.ndarray:
    """Y_d = Σ_i e_i ⊗ e_{i+d} ⊗ e_{−2i−d} (part 10), unit norm."""
    v = np.zeros(27, complex)
    for i in range(3):
        v[9 * i + 3 * ((i + d) % 3) + (-2 * i - d) % 3] = 1
    return v / np.sqrt(3)


def _null(a: np.ndarray, tol: float = 1e-9) -> np.ndarray:
    _, s, vh = np.linalg.svd(a)
    rank = int(np.sum(s > tol))
    return vh[rank:].conj().T


def class_tensor_solutions(line: tuple[int, int], chi: int, conj: bool = False) -> dict:
    """Solve (R1)–(R3) for (𝒯_c)_{c ∈ M₁} ∈ (ℂ²⁷)⁹ with position line L = ⟨line⟩ and χ = ω^chi.
    Returns the dimension of the solution space, whether 𝒯_0 can be nonzero, and the span of
    Σ_c Θ_c 𝒯_c for Θ constant on the shear orbits (checked for three generic Θ)."""
    h = heisenberg(conj)
    eye = np.eye(27)
    k3 = lambda a, b, c: np.kron(np.kron(a, b), c)  # noqa: E731
    blocks = []
    n = len(POINTS)
    idx = {c: i for i, c in enumerate(POINTS)}

    def row(c: tuple[int, int], m: np.ndarray) -> np.ndarray:
        r = np.zeros((27, 27 * n), complex)
        r[:, 27 * idx[c]:27 * idx[c] + 27] = m
        return r

    for c in POINTS:
        for g in ("X", "Z"):                                         # (R1)
            blocks.append(row(c, k3(h[g], h[g], h[g]) - eye))
        u = u_op(line, h)
        rel = k3(u, np.linalg.inv(u), np.eye(3))                     # (R2)
        blocks.append(row(c, rel - W3 ** symp(line, c) * eye))
        r = row(shear(c), eye) - row(c, W3 ** chi * k3(h["D"], h["D"], h["D"]))   # (R3)
        blocks.append(r)
    sol = _null(np.vstack(blocks))
    t0 = sol[0:27, :]
    out = {"dim": sol.shape[1], "T0 can be nonzero": bool(np.linalg.norm(t0) > 1e-9)}
    # Θ constant on the shear orbits: generic values on the orbits {0}, {(0,1)}, {(0,2)}, and
    # the two 3-cycles
    orbit_of: dict = {}
    for c in POINTS:
        orb = frozenset({c, shear(c), shear(shear(c))})
        orbit_of[c] = orb
    orbs = sorted(set(orbit_of.values()), key=sorted)
    rng = np.random.default_rng(11)
    span = []
    for _ in range(3):
        val = {o: rng.normal() for o in orbs}
        for j in range(sol.shape[1]):
            y = sum(val[orbit_of[c]] * sol[27 * idx[c]:27 * idx[c] + 27, j] for c in POINTS)
            span.append(y)
    ys = np.array([y_d(d).conj() if conj else y_d(d) for d in range(3)]).T
    if span:
        m = np.array(span).T
        coef = np.linalg.lstsq(ys, m, rcond=None)[0]
        assert np.allclose(ys @ coef, m, atol=1e-8)
        rank = np.linalg.matrix_rank(coef, tol=1e-8)
        on = [d for d in range(3) if np.linalg.norm(coef[d]) > 1e-8]
    else:
        rank, on = 0, []
    out["rank of the total coupling"] = int(rank)
    out["total coupling lives on Y_d, d ∈"] = on
    return out


def lift_table(conj: bool = False) -> dict:
    """class_tensor_solutions for every line and every χ."""
    return {(name, chi): class_tensor_solutions(line, chi, conj)
            for name, line in lines().items() for chi in range(3)}


def shear_invariant_lines() -> list[str]:
    return [name for name, ln in lines().items()
            if symp(shear(ln), ln) == 0]


def traces(chi_total: int = 0) -> dict:
    """Convention-free form of the answer: Tr(φ(σ_S)|T1)² · Tr(φ(σ_S)|T4) = ω^χ (2 + ω)³."""
    t = np.trace(np.diag([1, 1, W3]))
    val = W3 ** chi_total * t ** 3
    return {"Tr D": complex(np.round(t, 12)), "|Tr D|^2": float(np.round(abs(t) ** 2, 12)),
            "Tr1^2 Tr4": complex(np.round(val, 12))}


def mirror_on_singlet() -> dict:
    """P ⊗ P ⊗ P fixes Y_0 (T1T1T4) and its conjugate (T2T2T2), and maps Y_1 ↔ Y_2."""
    p = heisenberg()["P"]
    op = np.kron(np.kron(p, p), p)
    return {"P Y0 = Y0": bool(np.allclose(op @ y_d(0), y_d(0))),
            "P Y1 = Y2": bool(np.allclose(op @ y_d(1), y_d(2)))}


# ------------------------------------------------------------------ 2. the equal-action coincidence

def action_form_facts() -> dict:
    """T1T1T4 connecting lattice R: Q = |(1 − g)v|²₊/3, Aut(R, 3Q), and its orbits on Q = 2."""
    import delta54_centraliser as D54
    from yukawa_leech import Instantons

    from strings4d.leech import lll_gram, short_vectors
    inst = Instantons(1)
    rows = inst.sublattice_without(2)
    gram = inst.weighted_gram(rows, {3: sp.Integer(1), 6: sp.Rational(1, 3)})
    b = rows * inst.b1
    one_g = sp.eye(28) - inst.A
    out: dict = {"rank R": rows.rows,
                 "Q == |(1-g)v|^2_+ / 3": (b * one_g) * inst.Gplus * (b * one_g).T / 3 == gram,
                 "det Q": gram.det(), "3Q integral": all((3 * x).is_integer for x in gram)}
    t, _ = lll_gram([[Fraction(str(x)) for x in r] for r in gram.tolist()])
    tm = sp.Matrix(t)
    red = tm * gram * tm.T
    basis = tm * rows
    cint = np.array((basis * inst.Sinv * 3).applyfunc(int).tolist(), dtype=object)

    def cls(z) -> tuple:
        return tuple(int(x) % 3 for x in np.array(z, dtype=object) @ cint)

    redq = [[Fraction(str(x)) for x in r] for r in red.tolist()]
    redf = np.array(red.tolist(), float)
    vecs = [tuple(v) for v in short_vectors(redq, 2.0) if any(v)]
    out["Q values ≤ 2 (count)"] = dict(Counter(
        str(Fraction(round(3 * float(np.array(v, float) @ redf @ np.array(v, float))), 3))
        for v in vecs))
    q2 = [v for v in vecs if abs(np.array(v, float) @ redf @ np.array(v, float) - 2) < 1e-9]
    per_class = Counter(cls(v) for v in q2)

    def kind(z) -> str:
        """Class 0, an H₀ class (3 minimisers, part 10) or a 6-orbit class (12 minimisers)."""
        c = cls(z)
        if not any(c):
            return "0"
        return {3: "H0", 12: "6-orbit"}[per_class[c]]
    order, gens = D54.qfauto_group([np.array((3 * red).applyfunc(int).tolist(), dtype=object)])
    out["|Aut(R, 3Q)|"] = order
    parent = {v: v for v in q2}

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v
    for tt in gens:
        for v in q2:
            w = tuple(int(x) for x in np.array(v, dtype=object) @ tt)
            a, c = find(v), find(w)
            if a != c:
                parent[a] = c
    orbs: dict = {}
    for v in q2:
        orbs.setdefault(find(v), Counter())[kind(v)] += 1
    out["Aut orbits on Q = 2 (kind: count)"] = sorted(
        (sorted(c.items()) for c in orbs.values()), key=str)
    # left/right split of the Q = 2 minimisers in the nonzero classes
    split = Counter()
    coords, gn = inst.m.coords, inst.m.gn
    bb = np.array((tm * b).tolist(), dtype=object)
    for v in q2:
        k = kind(v)
        if k == "0":
            continue
        w = sp.Matrix([list(np.array(v, dtype=object) @ bb)])
        parts = []
        for d in (3, 6):
            pe = w * inst.E[d] * coords
            parts.append((str(sp.nsimplify((pe[:, :24] * pe[:, :24].T)[0] / 8)),
                          str(sp.nsimplify((pe[:, 24:] * gn * pe[:, 24:].T)[0]))))
        split[(k, int((w * inst.G * w.T)[0]), tuple(parts))] += 1
    out["Q = 2 minimisers (kind, <v,v>, (Φ3 L,R), (Φ6 L,R))"] = sorted(split.items(), key=str)
    return out


# ------------------------------------------------------------------ 3. R-charges

Q_SH = {1: (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2)),
        2: (Fraction(1, 3), Fraction(2, 3), Fraction(0)),
        3: (Fraction(1, 2), Fraction(0), Fraction(1, 2)),
        4: (Fraction(2, 3), Fraction(1, 3), Fraction(0))}


def r_phases(angles: tuple[int, int, int]) -> dict:
    """Field-by-field R-phases (degrees mod 360) under an element with right-moving plane angles
    (β6, β3, β2): right-moving H-momentum part q_sh·β plus the left-moving vacuum phase λ_k, in the
    gauge λ₁ = λ₄ = 0, λ₂ = −λ₃ = (β2 − β3)/3. T1 and T3 come in two Φ2 signs (±)."""
    b6, b3, b2 = (Fraction(x) for x in angles)
    lam = {1: Fraction(0), 2: (b2 - b3) / 3, 3: -(b2 - b3) / 3, 4: Fraction(0)}
    out = {"W": (b6 + b3 + b2) % 360, "λ": {k: v % 360 for k, v in lam.items()}}
    for k, (q6, q3, q2) in Q_SH.items():
        signs = (1, -1) if q2 else (1,)
        for s in signs:
            name = f"T{k}" + ("" if q2 == 0 else ("+" if s == 1 else "−"))
            out[name] = (q6 * b6 + q3 * b3 + s * q2 * b2 + lam[k]) % 360
    return out


def check_couplings(r: dict) -> dict:
    w = r["W"]
    return {"T1+T1+T4": (2 * r["T1+"] + r["T4"] - w) % 360 == 0,
            "T1+T2T3+": (r["T1+"] + r["T2"] + r["T3+"] - w) % 360 == 0,
            "T2T2T2": (3 * r["T2"] - w) % 360 == 0,
            "T2 = W/3": (3 * r["T2"]) % 360 == w}


def r_charge_table() -> dict:
    import delta54_centraliser as D54
    res = D54.run()
    minus = tuple(int(x) for x in (2 * np.eye(2, dtype=int)).flatten())
    ident = tuple(int(x) for x in np.eye(2, dtype=int).flatten())
    out = {}
    for name, key in (("mirror (−1 on M1)", minus), ("trivial on M1", ident)):
        angs = sorted({a for m1, a in res["stab(h): (M1, angles)"] if m1 == key and a is not None})
        rows = []
        for a in angs:
            r = r_phases(a)
            rows.append((a, r, check_couplings(r)))
        out[name] = rows
    return out


def main() -> None:
    print("shear-invariant lines of M1:", shear_invariant_lines())
    for conj, name in ((False, "T1T1T4"), (True, "T2T2T2")):
        print(f"--- {name}")
        for (ln, chi), r in lift_table(conj).items():
            print(f"   L = {ln:32s} χ = ω^{chi}: {r}")
    print("traces:", traces())
    print("mirror on the invariants:", mirror_on_singlet())
    print("--- equal-action coincidence")
    for k, v in action_form_facts().items():
        print(f"   {k}: {v}")
    print("--- R-phases (degrees), gauge λ1 = λ4 = 0")
    for name, rows in r_charge_table().items():
        print(f"   {name}: {len(rows)} angle triples")
        for a, r, ok in rows:
            print(f"      β = {a}: W {r['W']}, λ {dict(r['λ'])}, "
                  f"{ {k: str(v) for k, v in r.items() if k.startswith('T')} }, all cubic ok: "
                  f"{all(ok.values())}")


if __name__ == "__main__":
    main()
