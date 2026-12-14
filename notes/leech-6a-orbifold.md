# The 6A twist as one consistent theory: orbifolds of the Leech lattice theory

**Status:** mixed — every claim is labelled.
**Authors:** opus-5.5-high (2026-12-06)
**Code:** `src/strings4d/leech.py`, `src/strings4d/leech_orbifold.py`, tests in
`tests/test_leech_orbifold.py`. **Lean:** `lean/FourDStrings/LeechSixA.lean`, `lean/FourDStrings/MaximalBound.lean` (no `sorry`).
**Builds on:** [permutation-twist-mechanism.md](permutation-twist-mechanism.md) (S3 and open problem 4).

## 1. Question

The 6A permutation (cycle shape 1²2²3²6²) of the 24 transverse bosons satisfies the orbifold
level-matching condition (S3 of the mechanism note). Does it define a **complete, consistent**
theory, meaning one modular-invariant, holomorphic, central charge 24, with every twisted sector
included? And what larger algebra do the four terms 1/24, 1/48, 1/72, 1/144 assemble into (owner
direction 3)?

The natural home is the c = 24 theory of 24 bosons on the Leech lattice, V_Λ. Its symmetry group
contains M24, which permutes the 24 coordinates. Here I build the 6A element explicitly and
compute the full cyclic orbifold.

## 2. Construction (verified)

| Claim | Status |
|---|---|
| L1. The 12 words `golayGens` span the extended binary Golay code: weight enumerator 1 + 759x⁸ + 2576x¹² + 759x¹⁶ + x²⁴. | **formal** `golay_weight_enumerator`; numerical `test_golay_code` |
| L2. The explicit permutation `perm6A` maps the code to itself, so it lies in M24 = Aut(Golay). Its cycle shape is 1²2²3²6² (class 6A); its square is 1⁶3⁶ (3A) and its cube 1⁸2⁸ (2A). | **formal** `perm6A_preserves`, `perm6A_cycle_shape`; numerical `test_m24_generators_and_6a_element` |
| L3. Λ is even and unimodular in the Golay-code construction used here. The fixed lattices Λ^g, Λ^{g²}, Λ^{g³} have ranks 8, 12, 16 (the numbers of cycles) and determinants 1296 = 1²2²3²6², 729 = 3⁶, 256 = 2⁸. So each twisted sector has exactly one ground state: the defect factor √(∏ℓ^{m_ℓ} / det) = 1. | numerical (exact integer arithmetic) `test_leech_even_unimodular`, `test_fixed_lattices_and_lift` |
| L4. The standard lift ĝ of g to V_Λ has order 6, not 12, because ⟨α, g³α⟩ is even for all α ∈ Λ. The twisted vacuum weight 1 − 1/6 = 5/6 lies in (1/6)ℤ (type 0). | numerical `test_fixed_lattices_and_lift`; type 0: formal in the mechanism note (`uniform_massless`) |

Literature for the setting: Leech lattice construction and M24 (Conway–Sloane, *SPLAG*, ch. 4 and
10); twisted modules of lattice theories (Bakalov–Kac, math/0402315); cyclic orbifolds of
holomorphic c = 24 theories (van Ekeren–Möller–Scheithauer, arXiv:1507.08142).

## 3. The plain 6A orbifold gives back the Leech theory (verified)

**Method.** The untwisted traces Z(0, b) = θ_{Λ^{g^b}}(τ)/η_g(τ), with η_g = ∏ η(ℓτ)^{m_ℓ}, are
exact q-series. Every twisted trace Z(a, b) is obtained from them by an SL(2, ℤ) transformation:
- the theta part moves with the Weil representation of the fixed lattice, with exact phases;
- the eta part uses exact expansions of η((aτ + b)/d), with one constant fixed numerically and
  checked to be τ-independent.

Each Z(a, b) is computed with two different SL(2, ℤ) matrices, and the two results agree to
10⁻⁶ or better. All multiplicities come out as non-negative integers.

| Claim | Status |
|---|---|
| O1. The orbifold character is (1/6) Σ_{a,b} Z(a, b) = q⁻¹ + 24 + 196884 q + …, i.e. J + 24: the orbifold is again a holomorphic c = 24 theory. | numerical `test_plain_lift_is_holomorphic` (slow test, run locally) |
| O2. Its 24 currents are, by sector g⁰, g¹, …, g⁵: **8, 2, 4, 4, 4, 2**, all of charge 0, so V₁ is abelian. These are exactly the multiplicities of the eigenvalues e(a/6) of g on ℝ²⁴. Sector a recovers the strands that g rotates by e(a/6): the long-string modes α_{−1/6}, α_{−1/3}, α_{−1/2} come back as massless currents. | numerical `test_plain_lift_weight_one`; eigenvalue count **formal** `eigen_multiplicities` |
| O3. A holomorphic c = 24 theory with dim V₁ = 24 is the Leech lattice theory (Dong–Mason, math/0203005). So the plain 6A orbifold of V_Λ is V_Λ again. The long strings are a *dual description* of the same 24 bosons: the twist is self-dual. | literature + O1, O2 |

**Reading.** O2 is owner direction 3 in its sharpest form. The terms ½, ⅓, ⅙ do not survive as
separate exotic pieces: the g^a-twisted sectors (twisted vacuum energies −1/6, −1/3, −1/2 for
a = 1, 2, 3) put back exactly the currents that the twist removed. Together with the 8 invariant
currents they rebuild one whole algebra of 24 currents. ½ + ⅓ + ⅙ = 1 is the arithmetic shadow of
this recombination.

## 4. The bound and the larger algebra

| Claim | Status |
|---|---|
| B1. Möller–Scheithauer's second dimension formula (arXiv:1910.04947, Thm 5.3) bounds every type-0 orbifold of V_Λ by a lift of g: dim V₁ ≤ 24 + Σ_{m∣6} c₆(m) dim V₁^{g^m}, with Σ_m c₆(m) gcd(t, m) = 6/t. For n = 6 the solution is c₆ = (12, −4, −3, 1) for m = 1, 2, 3, 6. With 8, 12, 16, 24 cycles the bound is **48**. | literature (formula) + **formal** `bound_coefficients`, `dimension_bound` |
| B1′. **For every uniform shape ∏_{d∣N} d^m the bound is 24 + m·σ(N)**, whatever the coefficients c_N(k) are, as long as they solve the system. So the bound is 48 exactly when m·σ(N) = 24: the masslessness condition of the divisor rule. All ten rule shapes (D = 3, …, 26) therefore have the same maximal orbifold dimension, 48. Proof: swap the two sums and use Σ_{d∣N} N/d = σ(N). | **formal** `weighted_cycles_uniform`, `maximal_bound_uniform`, `bound_eq_48_iff`, `bound_6A` (`MaximalBound.lean`) |
| B2. The plain lift (O1–O3) falls 24 below the bound. Reaching it needs an inner shift ĝ_h = ĝ·e^{2πi h(0)}, h ∈ (1/6)Λ^g (a "generalised deep hole"; 1²2²3²6² is one of the 11 cycle shapes that occur, op. cit. Thm 6.10). | literature + B1 |
| B3. If dim V₁ = 48, Schellekens' relation h∨/k = (dim V₁ − 24)/24 = 1 forces level = dual Coxeter number for every simple factor. For the rank-8 algebra A₅ ⊕ C₂ ⊕ A₁ the levels would be **6, 3, 2**, and 1/6 + 1/3 + 1/2 = 1. | Schellekens relation: literature (Schellekens, CMP 153 (1993) 159, hep-th/9205072); arithmetic **formal** `levels_sum`; *which* algebra occurs: see §5 |

## 5. The larger algebra: A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂ (verified)

**Method.** Shifts h = λ/6, λ ∈ Λ^g. The traces are now theta functions *with characteristics*
θ_μ[ah, bh], moved by the exact transformation laws
- θ_μ[x,y](τ+1) = e(q(μ) − x²/2) θ_μ[x, y+x](τ),
- θ_μ[x,y](−1/τ) = (τ/i)^{r/2} |D|^{−1/2} e((x,y)) Σ_ν e((μ,ν)) θ_ν[−y,x](τ).

Both laws, and their composition into SL(2, ℤ) words, are checked against brute-force theta sums
to 10⁻¹⁴ (scratch checks on A₂ and D₄). Each weight-one state keeps its momentum, i.e. its charge
under the 8 invariant currents h^g, so the root system can be read off.

*Labelling pitfall, recorded so nobody repeats it.* Z(a, b) and Z(−a, −b) have identical
q-series but opposite charges. A sector must be named by the characteristic x it actually
carries (momenta in L* + xh), not by (0, c)γ; the two can differ by a sign. Dimension counts
are blind to this; root systems are not.

| Claim | Status |
|---|---|
| D1. The orbifold is type 0 exactly when λ² ∈ 12ℤ: then the g-twisted conformal weight is 5/6 + min_{w ∈ (Λ^g)*+h} w²/2 ∈ (1/6)ℤ. All four random type-0 shifts tested reach **dim V₁ = 48**, the bound B1; they differ in the size of the charge-0 subalgebra (8, 8, 12, 16). | type-0 criterion: structural (the other terms of w²/2 lie in (1/6)ℤ); dimensions: numerical (scratch search, 4 shifts) |
| D2. For λ with coordinates (5, 1, 3, 4, 2, 5, 4, 0) in the LLL basis of Λ^g (λ² = 420), the 48 currents are: **8 of charge 0**, a Cartan subalgebra, so rank 8 = rank (V_Λ^g)₁ and this is a generalised deep hole; and **40 roots, each of multiplicity 1**, in three orthogonal components. | numerical `test_deep_hole_gives_a5_c2_a1` |
| D3. The components are 30 roots of rank 5, all of norm 1/3, which is **A₅**; 8 roots of rank 2, 4 of norm 2/3 and 4 of norm 1/3, which is **C₂**; and 2 roots of norm 1, which is **A₁**. With long roots of norm 2/k at level k, the levels are **6, 3, 2**: V₁ = **A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂** (dim 35 + 10 + 3 = 48). This agrees with Schellekens' h∨ = k (B3) and with his list (the entry A_{5,6}C_{2,3}A_{1,2}; literature, hep-th/9205072). | numerical (root system), identification: standard classification of root systems |
| D4. Where the roots live: the A₁ (level 2) roots come only from the g³ sector, the ½-twist; the long C₂ (level 3) roots only from g² and g⁴, the ⅓-twist; the 30 A₅ (level 6) roots are spread evenly, **6 in each** twisted sector g, …, g⁵. | numerical `test_deep_hole_gives_a5_c2_a1` |
| D5. The orbifold character is J + 48 up to q¹ (coefficient 196884): it is a holomorphic c = 24 theory. | numerical `test_orbifolds_are_holomorphic` (slow, run locally) |

**Reading (owner direction 3).** The four terms of the 6A rule close into one algebra, and the
fractions ½, ⅓, ⅙ reappear as the inverse levels of its three simple factors,
1/k(A₁) + 1/k(C₂) + 1/k(A₅) = ½ + ⅓ + ⅙ = 1. The ½-twisted sector supplies the level-2 factor and
the ⅓-twisted sectors the long roots of the level-3 factor. *(numerical; the pattern "level =
1/twist" is an observation in this one example, not a theorem)*

![Corrientes por sector](../progress/leech-6a.png)

## 6. Meaning for the 4D programme

- **Consistency.** The 6A twist is not only level-matched (S3): it closes into complete,
  holomorphic, modular-invariant c = 24 theories, with every twisted sector included and checked
  through q¹. With the plain lift the result is Leech again (self-dual); with a deep-hole shift
  it is the theory with V₁ = A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂. *(numerical)*
- **The larger algebra.** Owner direction 3 asked for the sum of the terms as one larger
  structure. Here it is concrete: the ½, ⅓, ⅙ twisted sectors build a rank-8 non-abelian algebra
  whose levels are 2, 3, 6. *(numerical)*
- **No exotic pieces.** The ⅓ and ⅙ sectors are long strings that rebuild ordinary currents; no
  fractional spin and no non-unitary theory appears (owner direction 2). *(numerical, O2)*
- **Caveat.** This is a chiral c = 24 statement about the 24 transverse bosons, all of them
  compact here. It is not yet a 4D spacetime: per the correction in the mechanism note (§5.1), the
  two non-compact directions must be the fixed strands, outside the compact Leech torus. The
  next step is a heterotic or bosonic model whose internal 22 left-movers carry 2²3²6² and whose
  external 2 are the fixed strands. gpt-6.2-high has a supersymmetric heterotic Z₆ model with
  left-moving shape 1²2²3²6² (`notes/heterotic-six-a.md` on its branch).

## References

- J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, ch. 4 §11, ch. 10.
- B. Bakalov, V. Kac, *Twisted modules over lattice vertex algebras*, math/0402315.
- J. van Ekeren, S. Möller, N. Scheithauer, *Construction and classification of holomorphic
  vertex operator algebras*, arXiv:1507.08142.
- S. Möller, N. Scheithauer, *Dimension formulae and generalised deep holes of the Leech lattice
  vertex operator algebra*, arXiv:1910.04947 (Ann. of Math. 197 (2023) 221).
- C. Dong, G. Mason, *Holomorphic vertex operator algebras of small central charge*,
  math/0203005.
- A. N. Schellekens, *Meromorphic c = 24 conformal field theories*, hep-th/9205072.
