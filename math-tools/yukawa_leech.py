"""Part 8 §1: Yukawa selection rules and classical instanton factors in the Leech 3-family model.

Setting: `strings4d.z6ii_chirality.model(1728)`, Γ even unimodular of signature (22, 6) with
Gram G in the basis `coords`, g = 6A ⊕ Z6-II (row convention c ↦ c·A), chiral shift h = a·b₁/6.

**Eigen-planes.** On Γ ⊗ Q the twist g has minimal polynomial Φ1 Φ2 Φ3 Φ6 (Φ1 = x − 1,
Φ2 = x + 1, Φ3 = x² + x + 1, Φ6 = x² − x + 1). The moving lattice N₁ = Γ ∩ (Γ^g)^⊥ splits
rationally into the Φ2 (eigenvalue −1, 6 dims), Φ3 (ω, ω², 10 dims) and Φ6 (e^{±iπ/3}, 6 dims)
parts. The projectors E_d = e_d(g) are polynomials in g with rational coefficients (CRT).

**Classical action** (`heuristic`, standard for symmetric orbifolds; Dixon–Friedan–Martinec–Shenker,
Nucl. Phys. B282 (1987) 13; Hamidi–Vafa, Nucl. Phys. B279 (1987) 465; Burwick–Kaiser–Müller,
Nucl. Phys. B355 (1991) 689). A coupling of twisted fields of sectors g^{k₁}, g^{k₂}, g^{k₃}
(k₁ + k₂ + k₃ ≡ 0 mod 6) sees, on an eigen-plane of g with eigenvalue e^{2πiθ}, the three twist
angles θ_r = k_r θ mod 1. When they sum to 1 (or 2: then use 1 − θ_r), the worldsheet instanton
is a triangle with angles πθ_r, and a side of length |v| opposite the third vertex gives

    S = 2π · A(θ) · |v|²₊,     A(θ) = sin πθ₁ sin πθ₂ / (2 sin πθ₃),

where |v|²₊ = p_L² + p_R² is the majorant norm of the Narain vector v (α' = 2; this matches the
torus-modulus picture S = π Im τ |v|²₊ with Im τ = 2A, e.g. Im τ = √3/2 for Z3). When one angle is 0
the triangle is degenerate: θ₃ = 0 means the third field does not twist that plane, and the two
other labels must coincide there (a selection rule, v = 0 in that plane); θ₁ or θ₂ = 0 gives
area 0, no suppression.

Asymmetric caveat (`heuristic`): in this model the Φ3 plane has 8 left and 2 right dimensions, so
there is no Lagrangian "winding" sublattice; we use the Narain-covariant majorant weight on every
class of M₁ = N₁/(1 − g)N₁*. For the symmetric orbifold this over-counts (momentum classes become
phases after Poisson resummation), so the numbers below are the classical actions of the shortest
connecting vectors, not the full couplings.

Usage: python math-tools/yukawa_leech.py        (≈ 1–2 min, exact lattice data, float enumeration)
"""

from __future__ import annotations

import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lattice_degree as LD  # noqa: E402

LD._src()

X = sp.Symbol("x")
CYCLO = {1: X - 1, 2: X + 1, 3: X**2 + X + 1, 6: X**2 - X + 1}


# ------------------------------------------------------------------ angles and areas

def angles(ks: tuple[int, int, int], d: int) -> tuple[Fraction, Fraction, Fraction]:
    """Twist angles θ_r = k_r·θ mod 1 on the eigen-plane of g with eigenvalue e^{2πi/d}, reduced
    to sum 0 or 1 (an angle triple summing to 2 is replaced by 1 − θ_r)."""
    th = [Fraction(k, d) % 1 for k in ks]
    s = sum(th)
    if s == 2:
        th = [(1 - t) % 1 for t in th]
    return tuple(th)


def area_coefficient(th) -> float | None:
    """A(θ) = sin πθ₁ sin πθ₂ / (2 sin πθ₃) for the side between the first two vertices;
    None = selection rule (θ₃ = 0, the connecting vector must vanish in this plane);
    0 = degenerate triangle with no suppression (θ₁ or θ₂ = 0)."""
    t1, t2, t3 = (float(t) for t in th)
    if th[2] == 0:
        return None
    if th[0] == 0 or th[1] == 0:
        return 0.0
    if sum(th) != 1:
        raise ValueError(f"angles {th} do not close a triangle")
    return math.sin(math.pi * t1) * math.sin(math.pi * t2) / (2 * math.sin(math.pi * t3))


def exact_area(th) -> sp.Expr:
    """A(θ) as an exact algebraic number (θ₃ ≠ 0)."""
    t1, t2, t3 = (sp.Rational(t.numerator, t.denominator) for t in th)
    return sp.nsimplify(sp.sin(sp.pi * t1) * sp.sin(sp.pi * t2) / (2 * sp.sin(sp.pi * t3)))


def coupling_planes(ks: tuple[int, int, int]) -> dict[int, tuple]:
    """{d: (angles, A)} for the three moving eigen-plane types d = 2, 3, 6."""
    return {d: (angles(ks, d), area_coefficient(angles(ks, d))) for d in (2, 3, 6)}


# ------------------------------------------------------------------ the lattice side

def _crt_projectors(a: sp.Matrix) -> dict[int, sp.Matrix]:
    """E_d = e_d(A) with e_d ≡ 1 mod Φ_d and ≡ 0 mod Φ_{d'} (d' ≠ d), as rational matrices."""
    mp = sp.prod(CYCLO.values())
    out = {}
    for d, f in CYCLO.items():
        other = sp.Poly(sp.cancel(mp / f), X)
        inv = sp.invert(other.as_expr(), f, X)
        e = sp.Poly(sp.expand(other.as_expr() * inv), X).rem(sp.Poly(mp, X))
        mat = sp.zeros(a.rows)
        power = sp.eye(a.rows)
        for c in reversed(e.all_coeffs()):
            mat += c * power
            power = power * a
        out[d] = mat
    return out


class Instantons:
    """The moving lattice N_k of the class-1728 model, its eigen-plane projectors and
    M_k = N_k/(1 − g^k)N_k* (the labels of the g^k-twisted ground states)."""

    def __init__(self, k: int = 1, m=None):
        if m is None:
            from strings4d.z6ii_chirality import model
            m = model(1728)
        self.m = m
        self.G = m.gram
        self.A = m.action_in_basis(1)
        assert self.A ** 6 == sp.eye(28)
        self.E = _crt_projectors(self.A)
        assert sum(self.E.values(), sp.zeros(28)) == sp.eye(28)
        maj = sp.diag(sp.eye(24) / 8, m.gn)
        self.Gplus = m.coords * maj * m.coords.T            # majorant p_L² + p_R², Γ coords
        self.k = k
        self.b1, self.g1 = LD.coinvariant(self.G, self.A, k)  # N_k rows in Γ coords
        dual = self.g1.inv() * self.b1                       # N_k* rows (Γ ⊗ Q coords)
        img = dual * (sp.eye(28) - self.A ** k)              # (1 − g^k)N_k*
        self.S = img * self.G * self.b1.T * self.g1.inv()    # in N₁ coordinates
        assert all(x.is_integer for x in self.S)
        self.Sinv = self.S.inv()
        self.order_M1 = abs(self.S.det())

    def dims(self) -> dict[int, int]:
        return {d: int(e.rank()) for d, e in self.E.items()}

    def m1_class(self, c) -> tuple:
        """Class in M₁ of the N₁-coordinate vector c (injective: c S⁻¹ mod Z)."""
        v = sp.Matrix([list(c)]) * self.Sinv
        return tuple(x % 1 for x in v)

    def sublattice_without(self, d: int) -> sp.Matrix:
        """Rows (N₁ coordinates) of a basis of {λ ∈ N₁ : E_d λ = 0}."""
        from strings4d.leech import _int_row_reduce
        mat = self.b1 * self.E[d]                           # rank N_k × 28
        den = sp.ilcm(*[sp.Rational(x).q for x in mat])
        mi = np.array((mat * den).applyfunc(int).tolist(), dtype=object)
        _, u, r = _int_row_reduce(mi)
        return sp.Matrix(u[r:])

    def weighted_gram(self, rows: sp.Matrix, weights: dict[int, sp.Expr]) -> sp.Matrix:
        """Gram of Σ_d w_d |E_d λ|²₊ on the lattice spanned by rows (N₁ coords)."""
        vec = rows * self.b1
        out = sp.zeros(rows.rows)
        for d, w in weights.items():
            pe = vec * self.E[d]
            out += w * pe * self.Gplus * pe.T
        return out

    def class_minima(self, ks=(1, 1, 4), bound: float = 4.0) -> dict:
        """For the coupling g^{k₁} g^{k₂} g^{k₃}: on the lattice R of connecting vectors allowed by
        the selection-rule planes, the smallest classical action S = 2π Σ_d A_d |E_d v|²₊ in each
        class of M₁ hit by R, with the number of shortest vectors. Enumeration is complete up to
        `bound` in the scaled form Q = S / (2π A_ref)."""
        planes = coupling_planes(ks)
        rule = [d for d, (_, a) in planes.items() if a is None]
        weights = {d: a for d, (_, a) in planes.items() if a}
        ref = max(weights.values())
        assert len(rule) <= 1, "one selection-rule plane at most"
        rows = self.sublattice_without(rule[0]) if rule else sp.eye(self.b1.rows)
        dref = max(weights, key=weights.get)
        aref = exact_area(planes[dref][0])
        wq = {d: sp.radsimp(exact_area(planes[d][0]) / aref) for d in weights}
        assert all(w.is_rational for w in wq.values()), wq
        gram = self.weighted_gram(rows, wq)
        assert all(x.is_rational for x in gram)
        from strings4d.leech import lll_gram, short_vectors
        t, _ = lll_gram([[Fraction(str(x)) for x in row] for row in gram.tolist()])
        tm = sp.Matrix(t)
        red = tm * gram * tm.T
        vecs = short_vectors([[Fraction(str(x)) for x in row] for row in red.tolist()], bound)
        basis = tm * rows
        cmat = basis * self.Sinv                            # class map, rational
        den = int(sp.ilcm(*[sp.Rational(x).q for x in cmat]))
        cint = np.array((cmat * den).applyfunc(int).tolist(), dtype=object)
        redf = np.array(red.tolist(), dtype=float)
        best: dict = defaultdict(lambda: [math.inf, 0, None])
        theta: dict = defaultdict(float)
        zero = tuple([0] * cint.shape[1])
        vecs = [z for z in vecs if any(z)]
        best[zero] = [0.0, 1, [0] * red.rows]
        theta[zero] = 1.0
        for z in vecs:
            za = np.array(z, dtype=float)
            q = float(za @ redf @ za)
            cls = tuple(int(x) % den for x in np.array(z, dtype=object) @ cint)
            if q < best[cls][0] - 1e-9:
                best[cls] = [q, 1, z]
            elif abs(q - best[cls][0]) <= 1e-9:
                best[cls][1] += 1
            theta[cls] += math.exp(-2 * math.pi * float(ref) * q)
        out = {}
        for cls, (q, n, z) in best.items():
            v = sp.Matrix([z]) * basis * self.b1                  # Γ coordinates
            split = {}
            for d in (3, 6):
                pe = v * self.E[d] * self.m.coords                # 30 coords: 24 left, 6 right
                left = (pe[:, :24] * pe[:, :24].T)[0] / 8
                right = (pe[:, 24:] * self.m.gn * pe[:, 24:].T)[0]
                split[d] = (sp.nsimplify(left), sp.nsimplify(right))
            out[cls] = {"Q": sp.nsimplify(q), "count": n, "S": float(2 * math.pi * ref * q),
                        "theta": theta[cls], "split": split,
                        "rep": sp.Matrix([z]) * basis}            # N_k coords (part 10)
        return {"planes": planes, "rule_planes": rule, "rank": rows.rows, "ref": ref,
                "classes": out, "bound": bound, "den": den}


def shift_order(m=None) -> dict:
    """Order of the chiral shift h = a·b₁/6 modulo I* and whether −h ≡ h (needed for the Z2 of Δ(54)
    to come from −1 on the moving lattice)."""
    from strings4d.z6ii_chirality import invariant_basis, model, shift_cosets
    m = m or model(1728)
    a = next(a for key, a in sorted(shift_cosets(m).items()) if any(key))
    b1, g1 = invariant_basis(m, 1)
    pair = sp.Matrix([a]) * g1 / 6           # h·b_i
    order = next(n for n in range(1, 13) if all((n * x).is_integer for x in pair))
    return {"a": a, "h_pairings": list(pair), "order_mod_I*": order,
            "minus_h_equivalent": all((2 * x).is_integer for x in pair)}


# ------------------------------------------------------------------ the Z2 of Δ(54)

def gauge_lattice_automorphisms(gram: sp.Matrix) -> list[sp.Matrix]:
    """All isometries of a positive definite integral-or-rational lattice of small rank, as integer
    matrices T (rows = images of the basis rows), by backtracking over vectors of the basis norms.
    The input Gram should be LLL-reduced."""
    from strings4d.leech import short_vectors
    n = gram.rows
    gq = [[Fraction(str(x)) for x in row] for row in gram.tolist()]
    top = max(gq[i][i] for i in range(n))
    vecs = short_vectors(gq, float(top))
    gf = np.array([[float(x) for x in row] for row in gq])
    arr = [np.array(v, dtype=float) for v in vecs]
    by_norm: dict = defaultdict(list)
    for v, a in zip(vecs, arr, strict=True):
        by_norm[round(float(a @ gf @ a), 9)].append((v, a))
    out: list[sp.Matrix] = []

    def rec(i: int, chosen: list) -> None:
        if i == n:
            out.append(sp.Matrix([c[0] for c in chosen]))
            return
        for v, a in by_norm[round(float(gq[i][i]), 9)]:
            if all(abs(float(a @ gf @ c[1]) - float(gq[i][j])) < 1e-9
                   for j, c in enumerate(chosen)):
                chosen.append((v, a))
                rec(i + 1, chosen)
                chosen.pop()

    rec(0, [])
    return [t for t in out if abs(t.det()) == 1 and t * gram * t.T == gram]


def delta54_search(m=None) -> dict:
    """Is there σ ∈ O(Γ) with σ = τ on I = Γ^g and σ = ε·g^j on N₁ (ε = ±1, any j), fixing the
    chiral shift h mod I*? (A restricted family: a general σ in the centraliser of g may act on
    N₁ by other isometries; that larger search is open.) Such a σ commutes with g and acts on
    M₁ = N₁/(1 − g)N₁* as ε (g is trivial on M₁), so ε = −1 is the Z2 that extends Δ(27) to
    Δ(54) (X ↦ X⁻¹, Z ↦ Z⁻¹).

    Glue: Γ/(I ⊕ N₁) is the graph of a g-equivariant isomorphism I*/I → N₁*/N₁, and g fixes I,
    so g acts trivially on both discriminant groups. Hence τ ⊕ εg^j preserves Γ iff τ acts on
    I*/I as ε. The test is run on all of O(I) (exact rationals), and the first survivor is
    re-checked on the 28 basis vectors of Γ."""
    from strings4d.leech import _int_row_reduce, lll_gram
    from strings4d.z6ii_chirality import invariant_basis, model, shift_cosets
    m = m or model(1728)
    G, A = m.gram, m.action_in_basis(1)
    mm = np.array((A - sp.eye(28)).applyfunc(int).tolist(), dtype=object)
    _, u, r = _int_row_reduce(mm)
    ib = sp.Matrix(u[r:])                                     # I basis, Γ coords (rank 6)
    gi = ib * G * ib.T
    t, _ = lll_gram([[Fraction(str(x)) for x in row] for row in gi.tolist()])
    ib = sp.Matrix(t) * ib
    gi = ib * G * ib.T
    a = next(a for key, a in sorted(shift_cosets(m).items()) if any(key))
    b1, _ = invariant_basis(m, 1)
    h30 = sp.Matrix([a]) * b1 / 6
    hcoord = (h30 * m.form * (ib * m.coords).T) * gi.inv()   # h in I ⊗ Q, ib coordinates
    auts = gauge_lattice_automorphisms(gi)
    fr = lambda mat: [[Fraction(str(x)) for x in row] for row in mat.tolist()]  # noqa: E731
    dual = fr(gi.inv())
    gif = fr(gi)
    hv = [Fraction(str(x)) for x in hcoord]

    def mul(v, mat):
        return [sum(v[k] * mat[k][j] for k in range(len(v))) for j in range(len(mat[0]))]

    res = {"I_gram": gi, "|O(I)|": len(auts), "disc_eps": {1: 0, -1: 0}, "shift": 0,
           "both": {1: 0, -1: 0}, "witness": None}
    for tau in auts:
        tf = [[Fraction(int(x)) for x in row] for row in tau.tolist()]
        th = mul(hv, tf)
        diff = [p - q for p, q in zip(th, hv, strict=True)]
        shift = all(x.denominator == 1 for x in mul(diff, gif))
        res["shift"] += shift
        for eps in (1, -1):
            ok = all(all((x - eps * y).denominator == 1 for x, y in zip(mul(d, tf), d, strict=True))
                     for d in dual)
            res["disc_eps"][eps] += ok
            if ok and shift:
                res["both"][eps] += 1
                if eps == -1 and res["witness"] is None:
                    res["witness"] = tau
    if res["witness"] is not None:                            # independent check on Γ
        nb, gn1 = LD.coinvariant(G, A, 1)
        full = sp.Matrix.vstack(ib, nb)
        sig = sp.diag(res["witness"], -sp.eye(nb.rows))
        img = full.inv() * sig * full                         # Γ basis images, Γ coords
        res["witness_preserves_Gamma"] = all(x.is_integer for x in img)
        res["witness_commutes_with_g"] = img * A == A * img
    return res

def main() -> None:
    inst = Instantons()
    print("eigen-plane dimensions:", inst.dims(), " |M1| =", inst.order_M1)
    for ks in ((1, 1, 4), (1, 2, 3), (2, 2, 2)):
        print(f"coupling g^{ks}:")
        for d, (th, a) in coupling_planes(ks).items():
            kind = "selection rule (v = 0 here)" if a is None else (
                "no suppression" if a == 0 else f"A = {a:.6f}")
            print(f"   plane Φ{d}: angles {tuple(str(t) for t in th)}  {kind}")
    for k, ks in ((1, (1, 1, 4)), (2, (2, 2, 2))):
        inst = Instantons(k)
        res = inst.class_minima(ks)
        print(f"g^{ks}: |M{k}| = {inst.order_M1}, rank of connecting lattice {res['rank']}, "
              f"classes reached {len(res['classes'])}")
        for cls, v in sorted(res["classes"].items(), key=lambda kv: kv[1]["Q"]):
            print(f"   class {cls}: Q_min = {v['Q']}  count = {v['count']}  S = {v['S']:.4f}  "
                  f"e^-S = {math.exp(-v['S']):.3e}  Θ ≈ {v['theta']:.4e}  "
                  f"(Φ3 L,R; Φ6 L,R) = {v['split']}")
    print("shift:", shift_order(inst.m))
    d54 = delta54_search(inst.m)
    print("Δ(54) search: |O(I)| =", d54["|O(I)|"], " τ acting as ±1 on I*/I:", d54["disc_eps"],
          " τ fixing h mod I*:", d54["shift"], " both (ε = ±1):", d54["both"])


if __name__ == "__main__":
    main()
