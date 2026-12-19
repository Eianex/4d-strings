"""Part 10 §3: the order-81 family group Δ(27) ⋊ ℤ3 of the Leech 3-family model, and the
R-charges of the superpotential under the Δ(54) elements.

Setting (parts 7–9): `strings4d.z6ii_chirality.model(1728)`, M₁ = N₁/(1 − g)N₁* ≅ (ℤ/3)². Part 9
found, in the full left/right-preserving centraliser C of g (|C| = 62 208), an element σ_S that
acts on M₁ by a transvection ("shear") S of order 3, touches only the left movers, is trivial on
the gauge lattice and fixes the chiral shift; and elements σ_− that act on M₁ as −1 (the ℤ2 of
Δ(54)) but rotate the 4D supercharge or reverse orientation.

This script does three things.

1. **Group theory (exact, monomial matrices over ℤ[ω]).** In the three-dimensional Heisenberg
   (Schrödinger) representation of Δ(27) = ⟨X, Z⟩, a transvection of M₁ is implemented by a
   Weil operator D, unique up to a scalar (Schur). In the basis where the fixed line of S is
   diagonal, D = diag(1, 1, ω). We check: ⟨X, Z, D⟩ has order 81 and equals (ℤ3)³ ⋊ ℤ3 (all
   diagonal cube-root phases, with the cyclic shift), i.e. the wreath product ℤ3 ≀ ℤ3; adding the
   Δ(54) reflection P: e_i ↦ e_{−i} gives order 162.
2. **What the shear does to the couplings** (`numerical` group theory, `heuristic` dictionary).
   A T1·T1·T4 (resp. T2·T2·T2) coupling has 3 Δ(27) invariants Y_d (d = j − i, the difference of
   the two family labels) [part 7]. We compute the action of D ⊗ D ⊗ D on them: they split into
   eigenvectors with ℤ3 charges, which tells which combinations an exact order-81 symmetry allows
   (up to one overall cube root χ that needs the cocycle lift, not computed).
3. **The lattice side** (`numerical`, exact). The witnesses σ_S, σ_− act on the classes of
   M₁ (T1T1T4 connecting lattice) and M₂ (T2T2T2): we compute the permutations, check that the
   part-8 class data (minimal action, number of shortest vectors, partial theta sum) are constant
   on the orbits, and record the right-moving plane angles (β6, β3, β2) of every element of the
   stabiliser of h, hence the phase e^{i(β6+β3+β2)} of the superpotential.

Usage: python math-tools/delta81_couplings.py      (≈ 3 min: qfauto + two class enumerations)
"""

from __future__ import annotations

import sys
from collections import Counter, deque
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

# ------------------------------------------------------------------ 1. group theory, exact
# A monomial 3×3 matrix with cube-root entries is (perm, exps): column i ↦ ω^{exps[i]} e_{perm[i]}.

Mono = tuple[tuple[int, int, int], tuple[int, int, int]]


def mono_mul(a: Mono, b: Mono) -> Mono:
    """a·b (apply b first)."""
    pa, ea = a
    pb, eb = b
    return (tuple(pa[pb[i]] for i in range(3)), tuple((eb[i] + ea[pb[i]]) % 3 for i in range(3)))


ID: Mono = ((0, 1, 2), (0, 0, 0))
X: Mono = ((1, 2, 0), (0, 0, 0))                      # e_i ↦ e_{i+1}
Z: Mono = ((0, 1, 2), (0, 1, 2))                      # e_i ↦ ω^i e_i
D: Mono = ((0, 1, 2), (0, 0, 1))                      # Weil operator of the shear: ω^{i(i−1)/2}
P: Mono = ((0, 2, 1), (0, 0, 0))                      # e_i ↦ e_{−i}: the Δ(54) reflection
W: Mono = ((0, 1, 2), (1, 1, 1))                      # the centre ω·1


def generate(gens: list[Mono]) -> set[Mono]:
    seen, todo = {ID}, deque([ID])
    while todo:
        a = todo.popleft()
        for g in gens:
            b = mono_mul(g, a)
            if b not in seen:
                seen.add(b)
                todo.append(b)
    return seen


def mono_inv(a: Mono) -> Mono:
    return next(b for b in generate([a]) if mono_mul(a, b) == ID)


def conj(a: Mono, b: Mono) -> Mono:
    return mono_mul(mono_mul(a, b), mono_inv(a))


def group_facts() -> dict:
    d27 = generate([X, Z])
    g81 = generate([X, Z, D])
    g162 = generate([X, Z, D, P])
    diag = {a for a in g81 if a[0] == (0, 1, 2)}
    return {
        "|Δ(27)|": len(d27), "|⟨Δ(27), D⟩|": len(g81), "|⟨Δ(27), D, P⟩|": len(g162),
        "D normalises Δ(27)": all(conj(D, a) in d27 for a in (X, Z)),
        "D X D⁻¹ = (centre)·X·Z^k, k ≠ 0": any(
            conj(D, X) == mono_mul(c, mono_mul(X, zk)) for c in generate([W])
            for zk in (Z, mono_mul(Z, Z))),
        "D Z D⁻¹ = Z": conj(D, Z) == Z,
        "D ∉ Δ(27)": D not in d27,
        "diagonal subgroup = all (ℤ3)³ phases": len(diag) == 27,
        "P D P⁻¹ ∈ D·Δ(27)": mono_mul(conj(P, D), mono_inv(D)) in d27,
    }


# ------------------------------------------------------------------ 2. the coupling invariants

def mono_matrix(a: Mono, conj_rep: bool = False) -> np.ndarray:
    w = np.exp(2j * np.pi / 3)
    m = np.zeros((3, 3), dtype=complex)
    for i in range(3):
        m[a[0][i], i] = w ** (-a[1][i] if conj_rep else a[1][i])
    return m


def invariant_space(conj_rep: bool) -> np.ndarray:
    """Columns: an orthonormal basis of the Δ(27)-invariants in V⊗V⊗V (V = 3 or 3̄)."""
    rows = []
    for g in (X, Z):
        m = mono_matrix(g, conj_rep)
        rows.append(np.kron(np.kron(m, m), m) - np.eye(27))
    a = np.vstack(rows)
    _, s, vh = np.linalg.svd(a)
    null = vh[np.sum(s > 1e-9):].conj().T
    return null


def y_d(d: int) -> np.ndarray:
    """Y_d = Σ_i e_i ⊗ e_{i+d} ⊗ e_{−2i−d} (the T1T1T4 invariant with label difference d)."""
    v = np.zeros(27, dtype=complex)
    for i in range(3):
        j, l_ = (i + d) % 3, (-2 * i - d) % 3
        v[9 * i + 3 * j + l_] = 1
    return v / np.sqrt(3)


def shear_on_invariants(conj_rep: bool = False, fixed: str = "Z") -> dict:
    """Matrix of D⊗D⊗D on the three invariants. fixed = "Z": D fixes Z (diagonal, the fixed line
    of S is diagonal); fixed = "X": the Fourier-conjugate D' = F D F⁻¹, which fixes X."""
    w = np.exp(2j * np.pi / 3)
    dm = mono_matrix(D, conj_rep)
    if fixed == "X":
        f = np.array([[w ** (i * j) for j in range(3)] for i in range(3)]) / np.sqrt(3)
        dm = f @ dm @ np.linalg.inv(f)
    op = np.kron(np.kron(dm, dm), dm)
    basis = np.array([y_d(d) for d in range(3)]).T if not conj_rep else invariant_space(True)
    if conj_rep:
        basis = np.array([y_d(d).conj() for d in range(3)]).T
    inv = invariant_space(conj_rep)
    assert np.linalg.matrix_rank(np.hstack([inv, basis]), tol=1e-8) == 3
    mat = np.linalg.lstsq(basis, op @ basis, rcond=None)[0]
    assert np.allclose(basis @ mat, op @ basis, atol=1e-9)
    ev = np.linalg.eigvals(mat)
    charges = sorted(int(round(np.angle(e) / (2 * np.pi / 3))) % 3 for e in ev)
    return {"matrix": np.round(mat, 9), "charges (ω^k)": charges,
            "Y_d eigenvectors": bool(np.allclose(mat, np.diag(np.diag(mat)), atol=1e-9))}


def mass_patterns() -> dict:
    """Singular values of M_ij = Σ_l Y_{ijl} v_l with the T4 vacuum value v = e_0, for the shear
    singlet Y_0 and for the doublet a·Y_1 + b·Y_2 with |a| = |b| = 1 (the two members are exchanged
    by the Δ(54) reflection, so their sizes agree). Basis: the one where D is diagonal."""
    def masses(y: np.ndarray) -> list[float]:
        t = (y * np.sqrt(3)).reshape(3, 3, 3)
        m = t[:, :, 0]
        return sorted(float(round(x, 9)) for x in np.linalg.svd(m, compute_uv=False))
    w = np.exp(2j * np.pi / 3)
    return {"singlet Y_0": masses(y_d(0)),
            "doublet Y_1 + Y_2": masses(y_d(1) + y_d(2)),
            "doublet Y_1 + ω Y_2": masses(y_d(1) + w * y_d(2))}


# ------------------------------------------------------------------ 3. the lattice side

def _class_action(inst, data: dict, sigma: np.ndarray) -> dict:
    """Permutation of the classes of M_k (keys of `class_minima`) induced by σ (Γ coords)."""
    G = inst.G
    to_n = G * inst.b1.T * inst.g1.inv()                   # Γ coords -> N_k coords
    s = sp.Matrix(sigma.tolist())
    den = data["den"]
    out = {}
    for cls, v in data["classes"].items():
        w = v["rep"] * inst.b1 * s * to_n
        assert all(x.is_integer for x in w)
        key = tuple(int(x * den) % den for x in (w * inst.Sinv))
        out[cls] = key
    return out


def orbits(perms: list[dict]) -> list[list]:
    keys = list(perms[0])
    seen, out = set(), []
    for k in keys:
        if k in seen:
            continue
        orb, todo = {k}, [k]
        while todo:
            a = todo.pop()
            for p in perms:
                b = p[a]
                if b not in orb:
                    orb.add(b)
                    todo.append(b)
        seen |= orb
        out.append(sorted(orb))
    return out


def lattice_side() -> dict:
    import delta54_centraliser as D54
    from yukawa_leech import Instantons
    res = D54.run()
    ws, wm = res["witness transvection"], res["witness -1"]
    out: dict = {"|C|": res["|C|"]}
    for k, ks in ((1, (1, 1, 4)), (2, (2, 2, 2))):
        inst = Instantons(k)
        data = inst.class_minima(ks)
        ps = _class_action(inst, data, ws)
        pm = _class_action(inst, data, wm)
        cl = data["classes"]
        zero = next(c for c in cl if cl[c]["Q"] == 0)
        fixed_s = [c for c in cl if ps[c] == c]
        orb_s = orbits([ps])
        orb_all = orbits([ps, pm])

        def const(orbs: list[list], cl=cl) -> bool:
            return all(len({(cl[c]["Q"], cl[c]["count"], round(cl[c]["theta"], 9))
                            for c in o}) == 1 for o in orbs)
        line = [c for c in cl if c != zero and cl[c]["count"] == 3]
        out[f"M{k}"] = {
            "classes": len(cl), "shear fixed classes": len(fixed_s),
            "shear fixes H0 pointwise": set(fixed_s) == set(line) | {zero},
            "shear orbit sizes": sorted(len(o) for o in orb_s),
            "⟨shear, −1⟩ orbit sizes": sorted(len(o) for o in orb_all),
            "data constant on shear orbits": const(orb_s),
            "data constant on ⟨shear, −1⟩ orbits": const(orb_all),
            "−1 maps class c to −c": all(
                pm[c] == tuple((-x) % data["den"] for x in c) for c in cl),
            "orbit data": sorted((len(o), str(cl[o[0]]["Q"]), cl[o[0]]["count"]) for o in orb_all),
        }
    # R-charges: right-moving plane angles over Stab(h)
    pairs = res["stab(h): (M1, angles)"]
    minus = tuple(int(x) for x in (2 * np.eye(2, dtype=int)).flatten())
    by_m1: dict = {}
    for m1, ang in pairs:
        by_m1.setdefault(m1, Counter())[ang if ang is None else tuple(ang)] += 1
    out["angles of Δ(54) (−1) elements"] = sorted(
        a for a in by_m1.get(minus, {}) if a is not None)
    out["W phases (β6+β3+β2) of −1 elements"] = sorted(
        {sum(a) % 360 for a in by_m1.get(minus, {}) if a is not None})
    ident = tuple(int(x) for x in np.eye(2, dtype=int).flatten())
    out["W phases of elements trivial on M1"] = sorted(
        {sum(a) % 360 for a in by_m1.get(ident, {}) if a is not None})
    out["angles of elements trivial on M1"] = sorted(
        a for a in by_m1.get(ident, {}) if a is not None)
    return out


# R-charges (right-moving H-momenta, standard Z6-II with v = (1/6, 1/3, −1/2) on (Φ6, Φ3, Φ2)) of
# the bosons of the left-chiral ground states, plane by plane; the Φ2 entry of T1/T3 is ±1/2.
Q_SH = {1: (sp.Rational(1, 6), sp.Rational(1, 3), sp.Rational(1, 2)),
        2: (sp.Rational(1, 3), sp.Rational(2, 3), 0),
        3: (sp.Rational(1, 2), 0, sp.Rational(1, 2)),
        4: (sp.Rational(2, 3), sp.Rational(1, 3), 0)}


def r_sums() -> dict:
    """Per-plane sums of the boson R-charges of each coupling (W needs (1, 1, 1))."""
    return {ks: tuple(sum(Q_SH[k][p] for k in ks) for p in range(3))
            for ks in ((1, 1, 4), (1, 2, 3), (2, 2, 2))}


def main() -> None:
    print("group:", group_facts())
    for conj_rep, name in ((False, "T1T1T4 (3·3·3)"), (True, "T2T2T2 (3̄·3̄·3̄)")):
        for fixed in ("Z", "X"):
            r = shear_on_invariants(conj_rep, fixed)
            print(f"{name}, shear fixes {fixed}: charges {r['charges (ω^k)']}, "
                  f"Y_d eigenvectors: {r['Y_d eigenvectors']}\n{r['matrix']}")
    print("mass patterns (T4 vacuum value along e_0):", mass_patterns())
    print("R-charge sums per plane (Φ6, Φ3, Φ2):", r_sums())
    for k, v in lattice_side().items():
        print(k, ":", v)


if __name__ == "__main__":
    main()
