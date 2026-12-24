"""Part 7 §1: the Δ(27) flavour test on the Leech 6A + Z6-II model of plane class 1728.

Setting (strings4d.leech_plane.GluedModel): Γ is the even unimodular Narain lattice of signature
(22, 6), with integer Gram G in the basis `coords`; the orbifold element is g' = g·exp(2πi h·p) with
g = 6A ⊕ Z6-II (row convention x ↦ x A) and the shift h in I ⊗ R, I = Γ^g.

**The translations.** T_μ acts on an untwisted state of momentum p ∈ Γ by e^{2πi μ·p}. It commutes
with g' iff (1 − g)μ ∈ Γ* = Γ (translations commute with the shift). For μ in the g-moving space
N₁ ⊗ R this means (1 − g)μ ∈ N₁, and T_μ is trivial on the untwisted sector iff μ ∈ N₁. So the
group is

    Q = (1 − g)⁻¹N₁ / N₁ ≅ N₁ / (1 − g)N₁,        |Q| = det′(1 − g) = 2⁶·3⁵.

**On the g^k-twisted ground states.** The untwisted zero modes e^λ (λ ∈ N_k, the g^k-moving
lattice) act on the D_k-dimensional ground-state space through the Heisenberg group of
M_k = N_k/(1 − g^k)N_k*. T_μ must satisfy T_μ e^λ T_μ⁻¹ = e^{2πi μ·λ} e^λ, so (Schur) it acts as the
Heisenberg element whose character is χ_k(μ) = (λ ↦ μ·λ mod 1) on N_k. This script computes:

* the Smith invariants of 1 − g on N₁ (the structure of Q);
* the images χ_k(Q) for k = 1, 2, 3 (as F₃- and F₂-ranks), and the kernel K = ker χ₁;
* the commutator phases ω_k(μ, ν) = ⟨μ, (g^k − g⁻ᵏ)ν⟩ mod 1 of T_μ, T_ν on the g^k sector, and the
  identity ω_k = k·ω₁ (so the centre acts as a power of the Z6 sector grading);
* the phases μ·p of K on the massless twisted momenta p (sectors g⁻², g⁻³).

Usage: python math-tools/delta27_flavour.py      (≈ 1 min, exact arithmetic)
"""

from __future__ import annotations

import itertools
import sys
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lattice_degree as LD  # noqa: E402

LD._src()


def _row_space_mod(vecs: list[list[int]], ell: int) -> list[list[int]]:
    """A basis (reduced echelon rows) of the F_ell row space of integer vectors."""
    m = [[x % ell for x in v] for v in vecs]
    basis: list[list[int]] = []
    piv_cols: list[int] = []
    for v in m:
        for b, c in zip(basis, piv_cols, strict=True):
            if v[c]:
                f = v[c]
                v = [(x - f * y) % ell for x, y in zip(v, b, strict=True)]
        c = next((i for i, x in enumerate(v) if x), None)
        if c is None:
            continue
        inv = pow(v[c], -1, ell)
        v = [(x * inv) % ell for x in v]
        for j, b in enumerate(basis):
            if b[c]:
                f = b[c]
                basis[j] = [(x - f * y) % ell for x, y in zip(b, v, strict=True)]
        basis.append(v)
        piv_cols.append(c)
    return basis


def _kernel_mod(images: list[list[int]], ell: int) -> list[list[int]]:
    """Basis of {c ∈ F_ell^n : Σ c_i images_i = 0} (images given as rows)."""
    n = len(images)
    aug = [list(row) + [1 if j == i else 0 for j in range(n)] for i, row in enumerate(images)]
    width = len(images[0])
    rows = [r[:] for r in aug]
    out = []
    # Gaussian elimination on the image part; rows that become zero there give the kernel
    r = 0
    for c in range(width):
        piv = next((i for i in range(r, n) if rows[i][c] % ell), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], -1, ell)
        rows[r] = [(x * inv) % ell for x in rows[r]]
        for i in range(n):
            if i != r and rows[i][c] % ell:
                f = rows[i][c]
                rows[i] = [(x - f * y) % ell for x, y in zip(rows[i], rows[r], strict=True)]
        r += 1
    for i in range(r, n):
        out.append([x % ell for x in rows[i][width:]])
    return out


class Flavour:
    """The translation group Q of a GluedModel and its action on the twisted ground states."""

    def __init__(self, m):
        self.m = m
        self.G = m.gram
        self.A = m.action_in_basis(1)
        self.N = {k: LD.coinvariant(self.G, self.A, k) for k in (1, 2, 3)}
        b1, g1 = self.N[1]
        self.T1 = b1 * self.A * self.G * b1.T * g1.inv()
        assert all(x.is_integer for x in self.T1)
        one = sp.eye(b1.rows) - self.T1
        self.smith = [d for d in LD.invariant_factors(one) if d != 1]
        p = one.inv()
        # generators of Q in N₁ coordinates, split into their 3- and 2-parts
        gens = [p.row(i) for i in range(p.rows)]
        n2 = 2 ** max(sp.multiplicity(2, d) for d in self.smith)
        n3 = 3 ** max(sp.multiplicity(3, d) for d in self.smith)
        assert n2 == 2 and n3 == 3, "this script assumes Q = (Z/2)^a × (Z/3)^b"
        q3 = [[int(x) for x in 3 * n2 * c] for c in gens]       # 3·(3-part), mod 3
        q2 = [[int(x) for x in 2 * n3 * c] for c in gens]       # 2·(2-part), mod 2
        assert all(x.is_integer for c in gens for x in 3 * n2 * c)
        assert all(x.is_integer for c in gens for x in 2 * n3 * c)
        self.basis3 = _row_space_mod(q3, 3)           # μ = (v/3)·B₁, v ∈ F₃^22
        self.basis2 = _row_space_mod(q2, 2)           # μ = (v/2)·B₁
        self.mu3 = [sp.Matrix([v]) * b1 / 3 for v in self.basis3]
        self.mu2 = [sp.Matrix([v]) * b1 / 2 for v in self.basis2]

    # --------------------------------------------------------------- characters and commutators
    def chi(self, mu: sp.Matrix, k: int) -> list:
        """χ_k(μ): the values μ·λ mod 1 on the basis of N_k."""
        bk, _ = self.N[k]
        return [x % 1 for x in mu * self.G * bk.T]

    def chi_matrix(self, k: int, ell: int) -> list[list[int]]:
        mus = self.mu3 if ell == 3 else self.mu2
        out = []
        for mu in mus:
            v = self.chi(mu, k)
            assert all((ell * x).is_integer for x in v)
            out.append([int(ell * x) % ell for x in v])
        return out

    def omega(self, mu: sp.Matrix, nu: sp.Matrix, k: int) -> sp.Rational:
        """Commutator phase (turns) of T_μ, T_ν on the g^k ground states: ⟨μ, (g^k − g^{-k})ν⟩."""
        ak, am = self.A ** k, self.A ** ((6 - k) % 6)
        return (mu * self.G * (ak - am).T * nu.T)[0] % 1

    def summary(self) -> dict:
        ranks = {(k, ell): LD.rank_mod(sp.Matrix(self.chi_matrix(k, ell)), ell)
                 if self.chi_matrix(k, ell) else 0 for k in (1, 2, 3) for ell in (2, 3)}
        joint = LD.rank_mod(sp.Matrix([a + b for a, b in zip(self.chi_matrix(1, 3),
                                                              self.chi_matrix(2, 3),
                                                              strict=True)]), 3)
        k_basis = _kernel_mod(self.chi_matrix(1, 3), 3)
        om = {k: [[self.omega(a, b, k) for b in self.mu3] for a in self.mu3] for k in range(1, 6)}
        grading = all((om[k][i][j] - k * om[1][i][j]) % 1 == 0
                      for k in range(1, 6) for i in range(len(self.mu3))
                      for j in range(len(self.mu3)))
        # the commutator form on Q₃ / K must be nondegenerate (Heisenberg of (Z/3)²)
        o1 = sp.Matrix([[int(3 * x) % 3 for x in row] for row in om[1]])
        return {"smith": self.smith, "Q3_rank": len(self.mu3), "Q2_rank": len(self.mu2),
                "chi_rank": ranks, "joint_rank_k12": joint, "K3_rank": len(k_basis),
                "omega_is_grading": grading, "omega1_rank_mod3": LD.rank_mod(o1, 3),
                "omega1_values": sorted({x for row in om[1] for x in row})}

    def kernel_mus(self) -> list[sp.Matrix]:
        """A basis of K₃ = ker(χ₁) ∩ Q₃, as μ vectors (Γ coordinates)."""
        out = []
        for c in _kernel_mod(self.chi_matrix(1, 3), 3):
            mu = sum((ci * mu for ci, mu in zip(c, self.mu3, strict=True)), sp.zeros(1, 28))
            out.append(mu)
        return out

    # --------------------------------------------------------------- phases on twisted momenta
    def _lift_matrix(self, k: int) -> tuple[sp.Matrix, sp.Matrix]:
        """(C_k, X_k): C_k = basis rows of Γ^{g^k} (Γ coordinates); X_k integer with
        X_k·(G C_kᵀ) = 1, so n = t X_k is a vector of Γ with pairings t against C_k."""
        import numpy as np

        from strings4d.leech import _int_row_reduce
        mm = np.array([[int(x) for x in row] for row in (self.A ** k - sp.eye(28)).tolist()],
                      dtype=object)
        _, u, r = _int_row_reduce(mm)
        ck = sp.Matrix(u[r:])
        mmat = self.G * ck.T
        h, u2, r2 = _int_row_reduce(mmat.tolist())
        hh = sp.Matrix(h)[:r2, :]
        assert r2 == ck.rows and abs(hh.det()) == 1   # Γ unimodular, Γ^{g^k} primitive
        x = hh.inv() * sp.Matrix(u2)[:r2, :]
        assert x * mmat == sp.eye(r2)
        return ck, x

    def momentum_phases(self, a, k: int) -> list[tuple[tuple, sp.Matrix, tuple]]:
        """[(charge q, p, phases)] for the massless momenta p of the g⁻ᵏ sector
        (strings4d.z6ii_spectrum.twisted_momenta, rebuilt to keep p). T_μ acts on the states of
        momentum p by e^{2πi μ·λ}, λ ∈ Γ any lift with π_fix(λ) = p − (shift): the twisted zero
        modes e^λ carry the glue class of p, and μ ∈ K pairs integrally with N_k, so μ·λ mod 1
        does not depend on the lift. phases = (μ·λ mod 1 for μ in K₃ basis, then Q₂ basis)."""
        import numpy as np

        from strings4d.leech import _int_row_reduce
        from strings4d.z6ii_chirality import LEFT_VACUUM, invariant_basis, shifted_vectors
        m = self.m
        b1, _ = invariant_basis(m, 1)
        h = -k * sp.Matrix([a]) * b1 / 6
        bk, gk = invariant_basis(m, k)
        dual = gk.inv() * bk
        right = dual[:, 24:]
        den = sp.ilcm(*[sp.Rational(x).q for x in right])
        ri = np.array([[int(x * den) for x in row] for row in right.tolist()], dtype=object)
        _, u, r = _int_row_reduce(ri)
        left = sp.Matrix(u[r:]) * dual
        gl = left * m.form * left.T
        c0 = (h * m.form * left.T) * gl.inv()
        target = -2 * LEFT_VACUUM[k]
        ck, xk = self._lift_matrix(k)
        assert ck * m.coords == bk
        mus = self.kernel_mus() + self.mu2
        out = []
        pts = [c * left for c, nn in shifted_vectors(gl, c0, target) if nn == target]
        if all(x.is_integer for x in c0):
            pts.append(sp.zeros(1, 30))
        for p in pts:
            q = tuple(sp.nsimplify(x) for x in b1 * m.form * p.T)
            t = (p - h) * m.form * bk.T
            assert all(x.is_integer for x in t)
            lam = t * xk
            assert lam * self.G * ck.T == t
            out.append((q, p, tuple((mu * self.G * lam.T)[0] % 1 for mu in mus)))
        return out


def sector_states(f: Flavour, a) -> dict[int, list[tuple[tuple, tuple]]]:
    """{s: [(charge q, K-phases)]} for the massless momenta of the sectors g^s, s = 1..5
    (g^s = conjugate of g^-s: charges and phases flip sign; g^3 = g^-3)."""
    base = {k: [(q, ph) for q, _, ph in f.momentum_phases(a, k)] for k in (1, 2, 3)}
    neg = lambda xs: [(tuple(-x for x in q), tuple((-x) % 1 for x in ph)) for q, ph in xs]  # noqa: E731
    return {1: neg(base[1]), 2: neg(base[2]), 3: base[3], 4: base[2], 5: base[1]}


def kernel_is_gauge(f: Flavour, a) -> list[tuple]:
    """For each generator μ of K₃ ∪ Q₂: (n, c) such that on every massless twisted state of
    sector g⁻ᵏ (k = 1, 2, 3), μ·λ ≡ n·q/ℓ + c_k (mod 1), q the U(1)^6 charge and ℓ the order of
    μ, i.e. T_μ acts as the gauge rotation exp(2πi ν·p), ν = Σ n_i b_i/ℓ, times a sector
    constant. Returns None for a generator with no such (n, c) (then it is a new selection rule)."""
    data = {k: [(q, ph) for q, _, ph in f.momentum_phases(a, k)] for k in (1, 2, 3)}
    nk = len(f.kernel_mus())
    out = []
    for j in range(nk + len(f.mu2)):
        ell = 3 if j < nk else 2
        found = None
        for n in itertools.product(range(ell), repeat=6):
            consts: dict = {}
            ok = True
            for k, sts in data.items():
                for q, ph in sts:
                    gq = sum(sp.Rational(ni, ell) * qi for ni, qi in zip(n, q, strict=True))
                    v = (ph[j] - gq) % 1
                    if consts.setdefault(k, v) != v:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                found = (n, consts)
                break
        out.append(found)
    return out


def coupling_census(states: dict, types=((1, 1, 4), (1, 2, 3), (2, 2, 2))) -> dict:
    """For each sector type (s₁, s₂, s₃), Σ s ≡ 0 mod 6: the number of momentum triples (unordered
    within equal sectors) that conserve the U(1)^6 charge, and how many of those also conserve
    the K-phases (the extra Z3^3 × Z2^6 rule). The sector g^5 has no left-chiral fields."""
    out = {}
    for ty in types:
        assert sum(ty) % 6 == 0
        lists = [list(enumerate(states[s])) for s in ty]
        gauge = both = 0
        for combo in itertools.product(*lists):
            idx = [i for i, _ in combo]
            if any(ty[j] == ty[j + 1] and idx[j] > idx[j + 1] for j in range(2)):
                continue
            q = [sum(x) for x in zip(*(st[0] for _, st in combo), strict=True)]
            if any(q):
                continue
            gauge += 1
            ph = [sum(x) % 1 for x in zip(*(st[1] for _, st in combo), strict=True)]
            if not any(ph):
                both += 1
        out[ty] = (gauge, both)
    return out


# ------------------------------------------------------------------ Δ(27) selection rules

def heisenberg_rep(n: int = 3, centre: int = 1):
    """The Heisenberg (Δ(27) for n = 3) generators on C^n with central character ω^centre:
    X e_i = e_{i+1}, Z e_i = ω^{centre·i} e_i (ZX = ω^centre XZ). Exact, ω = exp(2πi/3)."""
    w = sp.exp(2 * sp.pi * sp.I * centre / n)
    x = sp.zeros(n)
    z = sp.zeros(n)
    for i in range(n):
        x[(i + 1) % n, i] = 1
        z[i, i] = w ** i
    return x, z


def invariant_cubic_couplings(centres: tuple[int, int, int], twist=(0, 0)) -> list[tuple]:
    """The family index sets (i, j, l) allowed in Y_{ijl} φ_i ψ_j ξ_l for three Δ(27) triplets
    with central characters ω^{c₁}, ω^{c₂}, ω^{c₃} (c₁ + c₂ + c₃ ≡ 0 mod 3), the third one tensored
    with the character (a, b) ↦ ω^{a·twist₀ + b·twist₁}. Returns the orbits of allowed index triples
    under the cyclic shift: each orbit is one independent coupling."""
    assert sum(centres) % 3 == 0
    allowed = []
    for t in itertools.product(range(3), repeat=3):
        # Z-invariance: Σ c_r i_r + twist₁ ≡ 0 ; X acts by a cyclic shift (twisted by twist₀)
        if (sum(c * i for c, i in zip(centres, t, strict=True)) + twist[1]) % 3 == 0:
            allowed.append(t)
    orbits, seen = [], set()
    for t in allowed:
        if t in seen:
            continue
        orb = {tuple((x + s) % 3 for x in t) for s in range(3)}
        seen |= orb
        orbits.append(tuple(sorted(orb)))
    return orbits


def invariant_count(centres: tuple[int, ...]) -> int:
    """dim of the Δ(27)-invariants in the tensor product of triplets with central characters
    ω^{c_r} (exact, by averaging over the 27 group elements)."""
    import numpy as np
    w = np.exp(2j * np.pi / 3)
    tot = 0
    for a, b, c in itertools.product(range(3), repeat=3):
        prod = 1
        for cr in centres:
            # trace of ω^{c·cr} X^a Z^b on the triplet of centre cr: 3·[a = b = 0]
            prod *= (3 if a == 0 and b == 0 else 0) * w ** (c * cr)
        tot += prod
    n = tot / 27
    return round(n.real)


def main() -> None:
    from strings4d.z6ii_chirality import model, shift_cosets
    m = model(1728)
    f = Flavour(m)
    for key, val in f.summary().items():
        print(f"{key}: {val}")
    a = next(a for key, a in sorted(shift_cosets(m).items()) if any(key))
    print("chiral shift a =", a)
    for k in (2, 3):
        ph = f.momentum_phases(a, k)
        vals = sorted({v for _, _, v in ph})
        print(f"g^-{k}: {len(ph)} massless momenta, {len(vals)} distinct K-phase vectors")
    gauge = kernel_is_gauge(f, a)
    print("K₃ ∪ Q₂ generators acting as gauge × sector grading:", sum(x is not None for x in gauge),
          "of", len(gauge), [x[1] for x in gauge if x])
    for ty, (g, b) in coupling_census(sector_states(f, a)).items():
        print(f"type T{ty}: {g} gauge-invariant momentum triples, {b} also K-invariant")
    for cs in ((1, 1, 1), (1, 2, 0), (2, 2, 2)):
        print("centres", cs, "invariants", invariant_count(tuple(c for c in cs if c) or (0,)))


if __name__ == "__main__":
    main()
