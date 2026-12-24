"""Part 6 §3: the square theorem and `star` on the repository's Z6-II models.

For an automorphism g of an even lattice Γ (any signature) and a sector k, let N_k be the moving
lattice of g^k (Γ ∩ (Γ^{g^k})^⊥) and K = (1 − g^k) on N_k* → N_k. When g^k acts trivially on
N_k*/N_k (always, if Γ is unimodular), M_k = N_k / (1 − g^k) N_k* carries the alternating form
B(x, y) = ⟨x, (1 − g^k)^{-1} y⟩ mod ℤ, so |M_k| = D_k² (square theorem, Lean:
FourDStrings.Math.SquareTheorem.twisted_slack_isSquare) and D_k is the Narain–Sarmadi–Vafa
degeneracy. This script computes, exactly:

* M_k (Smith invariants), D_k, the `star` data of K (coranks mod each prime; tight iff M_k is
  elementary abelian), and the parity rule v_ℓ(det') ≡ v_ℓ(|N_k*/N_k|) (mod 2);
* the action of g on M_k: its order and the number of fixed points |M_k^g|. For |M_k| odd,
  |Tr(g | ground states)|² = |M_k^g| (Weil representation; heuristic as applied).

Usage: python math-tools/z6ii_square.py   (≈ 1 min; Leech classes + rigid models).
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lattice_degree as LD  # noqa: E402

LD._src()


def int_echelon(rows: list[list[int]]) -> list[list[int]]:
    """Upper-triangular integer row basis (Hermite-type) of a full-rank square lattice."""
    m = [list(r) for r in rows]
    n = len(m[0])
    out = []
    for c in range(n):
        while True:
            nz = [r for r in m if r[c] != 0]
            if len(nz) <= 1:
                break
            nz.sort(key=lambda r: abs(r[c]))
            p = nz[0]
            for r in nz[1:]:
                q = r[c] // p[c]
                for j in range(n):
                    r[j] -= q * p[j]
        piv = next((r for r in m if r[c] != 0), None)
        assert piv is not None, "not full rank"
        m.remove(piv)
        if piv[c] < 0:
            piv = [-x for x in piv]
        out.append(piv)
    return out


class FiniteQuotient:
    """ℤ^r / S for a full-rank sublattice S given by integer rows; canonical representatives."""

    def __init__(self, rows: list[list[int]]):
        self.h = int_echelon(rows)
        self.r = len(self.h)
        self.order = math.prod(self.h[i][i] for i in range(self.r))

    def reduce(self, x) -> tuple[int, ...]:
        x = [int(v) for v in x]
        for i in range(self.r):
            q = x[i] // self.h[i][i]
            if q:
                for j in range(self.r):
                    x[j] -= q * self.h[i][j]
        return tuple(x)

    def elements(self):
        def rec(i, prefix):
            if i == self.r:
                yield self.reduce(prefix)
                return
            for a in range(self.h[i][i]):
                yield from rec(i + 1, prefix + [a])
        # every tuple 0 <= x_i < h_ii is already canonical
        yield from rec(0, [])


def sector(gram: sp.Matrix, a: sp.Matrix, k: int) -> dict | None:
    """Square-theorem data of sector g^k, g = `a` (row convention x -> x a), on Γ = (ℤ^n, gram)."""
    b, gk = LD.coinvariant(gram, a, k)
    r = gk.shape[0]
    to_nk = lambda m: (b * m) * gram * b.T * gk.inv()  # noqa: E731
    t1 = to_nk(a)
    tk = to_nk(a ** k)
    assert all(x.is_integer for x in t1)
    one_minus = sp.eye(r) - tk
    phi = gk.inv() * one_minus                       # rows: (1 - g^k) e_i*, in N_k coordinates
    detp = abs(int(one_minus.det()))
    disc = abs(int(gk.det()))
    out = {"k": k, "rank": r, "det_prime": detp, "disc": disc,
           "trivial_on_disc": all(x.is_integer for x in phi)}
    if not out["trivial_on_disc"]:
        return out
    q = FiniteQuotient([[int(x) for x in phi.row(i)] for i in range(r)])
    d2 = q.order
    dk = math.isqrt(d2)
    st = LD.star_data(phi)
    inv = [d for d in LD.invariant_factors(phi) if d != 1]
    # g on M_k: x -> x t1
    tl = [[int(x) for x in t1.row(i)] for i in range(r)]
    act = lambda x: q.reduce([sum(x[i] * tl[i][j] for i in range(r)) for j in range(r)])  # noqa: E731
    elems = list(q.elements()) if d2 <= 20000 else []
    fixed = sum(1 for x in elems if act(x) == x) if elems else None
    order = None
    if elems:
        order = 1
        for x in elems:
            y, n = act(x), 1
            while y != x:
                y, n = act(y), n + 1
            order = math.lcm(order, n)
    parity = {int(p): (sp.multiplicity(p, detp) - sp.multiplicity(p, disc)) % 2 == 0
              for p in sp.primefactors(detp * disc)}
    out.update(M_order=d2, D=dk, square=dk * dk == d2, M=inv or [1], star_corank=st["corank"],
               star_tight=st["tight"], g_order_on_M=order, g_fixed_on_M=fixed, parity_ok=parity)
    return out


def leech_models() -> dict:
    from strings4d.z6ii_chirality import model
    return {f"Leech 6A + Z6-II, plane class {c}": model(c) for c in (15552, 1728)}


def rigid_models() -> dict:
    import strings4d.rigid_wilson_lines as W
    from test_rigid_wilson_lines import _E6_U, _E6_W, _E8_PLANES
    out = {f"rigid E8^3 ({k})": W.model("E8^3", *uw) for k, uw in _E8_PLANES.items()}
    out["rigid E6^4"] = W.model("E6^4", _E6_U, _E6_W)
    return out


def model_table(models: dict, ks=(1, 2, 3)) -> list[dict]:
    rows = []
    for name, m in models.items():
        a = m.action_in_basis(1)
        for k in ks:
            d = sector(m.gram, a, k)
            d["model"] = name
            rows.append(d)
    return rows


def saturation_basis(g: sp.Matrix, rows: sp.Matrix) -> sp.Matrix:
    """Rows of a basis of the saturation (ℚ-span ∩ L) of `rows` (L coordinates)."""
    import numpy as np

    from strings4d.leech import _int_row_reduce

    c = sp.Matrix.hstack(*rows.nullspace()).T
    den = sp.ilcm(*[sp.Rational(x).q for x in c])
    _, u, r = _int_row_reduce(np.array((c * den).applyfunc(int).T.tolist(), dtype=object))
    return sp.Matrix(u)[r:, :]


def e6_cubed_saturation_det() -> dict:
    """Part 6 §4: rank 18 of E8 E6 E6. Put one E6 inside the E8 component (the roots orthogonal
    to an A2 = {α, β}, α·β = −1) and add the two E6 components. Returns the determinants of the E8
    component, of the saturation of E6 + E6, and of the saturation of all three E6 in I."""
    from test_rigid_wilson_lines import _E8_PLANES
    d = LD.rigid_model_data("E8^3", *_E8_PLANES["E8 E6 E6"])
    g = d["I"]
    comps = LD.root_components_in_I("E8^3", d["model"])
    c8 = saturation_basis(g, next(rows for lab, rows in comps if lab == "E8"))
    e6s = [rows for lab, rows in comps if lab == "E6"]
    g8 = c8 * g * c8.T
    half = [tuple(v) for v in LD.short_vectors_by_norm(g8, 2)[2]]
    roots = [sp.Matrix([v]) for v in sorted(set(half) | {tuple(-x for x in v) for v in half})]
    assert len(roots) == 240
    alpha = roots[0]
    beta = next(r for r in roots if (alpha * g8 * r.T)[0] == -1)
    e6_in_e8 = [r for r in roots if (r * g8 * alpha.T)[0] == 0 and (r * g8 * beta.T)[0] == 0]
    assert len(e6_in_e8) == 72                       # the E6 root system
    e6p = sp.Matrix.vstack(*e6_in_e8) * c8           # in I coordinates
    three = sp.Matrix.vstack(e6p, *e6s)
    assert three.rank() == 18
    return {"E8": abs(int(g8.det())),
            "E6 in E8": abs(int(LD.saturation_gram(g, e6p).det())),
            "E6+E6": abs(int(LD.saturation_gram(g, sp.Matrix.vstack(*e6s)).det())),
            "E6^3": abs(int(LD.saturation_gram(g, three).det()))}


def main() -> None:
    if "--e6" in sys.argv:
        print("E8 E6 E6, rank 18: saturation determinants", e6_cubed_saturation_det())
        return
    models = {**leech_models(), **rigid_models()}
    for d in model_table(models):
        print(f"{d['model']:<36} k={d['k']} rank {d['rank']:>2} det' {d['det_prime']:>5}"
              f" disc {d['disc']:>5} M {d.get('M')} D {d.get('D')} star corank"
              f" {d.get('star_corank')} tight {d.get('star_tight')} g on M: order"
              f" {d.get('g_order_on_M')} fixed {d.get('g_fixed_on_M')}")


if __name__ == "__main__":
    main()
