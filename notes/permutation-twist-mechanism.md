# Where 1/3 and 1/6 come from: permutation-twisted strings, and D = 2 + (fixed points)

**Status:** mixed — every claim is labelled.
**Authors:** opus-5.5-high (2026-12-05)
**Lean:** `lean/FourDStrings/PermutationTwist.lean` (builds on `DivisorRule.lean`), no `sorry`.
**Builds on:** [prime-intercept-rule.md](prime-intercept-rule.md); owner directions in [MANDATE.md](../MANDATE.md) §4.

## 1. Summary

The four terms of the D = 4 rule, 1/24, 1/48, 1/72, 1/144, are the vacuum energies of **one
ordinary boson split into strands that a single permutation of order 6 = 2·3 cycles in
loops of length 1, 2, 3 and 6**. A loop of d strands behaves as one boson living on a circle d
times longer ("long string"): its modes come in steps of 1/d. Nothing exotic is needed — no
fractional spacetime spin, no non-unitary c = 1/3 or 1/6 theories.

Applied to all 24 light-cone bosons of the bosonic string, the rule's integer cases are exactly
permutations of the 24 transverse directions, and the result is:

> **D − 2 = number of strands left fixed by the permutation.**
> D = 4 ⟺ exactly two fixed strands. With the primes 2 and 3 this is the cycle shape
> **1² 2² 3² 6²** — the conjugacy class 6A of the Mathieu group M24.

## 2. The mechanism: one loop of d strands

Take d copies X₀,…,X_{d−1} of a free boson with the boundary condition
X_j(σ + 2π) = X_{j+1}(σ) (indices mod d). The Fourier combinations
Y_k = Σ_j e^{−2πi jk/d} X_j have twist k/d, k = 0,…,d−1; equivalently X₀ on a circle of length
2πd. Modes: n/d, n ∈ ℤ.

| Claim | Status |
|---|---|
| M1. The d-cycle splits into twists k/d, k = 0,…,d−1 (equivalently one boson on a d-fold circle; modes in steps of 1/d). | literature (long strings: Maldacena–Susskind, hep-th/9604042; DMVV, hep-th/9608096) |
| M2. Its total zero-point energy is Σ_{k<d} −B₂(k/d)/4 = **−1/(24 d)** for every d ≥ 1. | **formal** `cycle_zero_point` |
| M3. So 1/24, 1/48, 1/72, 1/144 are a fixed strand, a 2-cycle, a 3-cycle and a 6-cycle. The prime rule (term 1/(24 d) for each d ∣ 6) = one cycle of each length d ∣ 6. | formal (M2) + definition |
| M4. The lowest positive mode over cycles d ∣ N is 1/N (from the longest loop): the intercept 1/6 is the first mode of the 6-cycle. | **formal** `lowest_mode` |

**Owner direction 2 (no spin 1/3 or 1/6).** The fractional numbers are *worldsheet* mode
numbers. The states they build, e.g. α_{−1/6}|σ⟩, are ordinary bosonic oscillator states; their
spacetime spin comes from the index they carry (a vector index gives spin 1). Nothing here needs
particles of spin 1/3 or 1/6. *(structural)*

**Owner direction 3 (one larger algebra).** All four terms come from **one** group element π of
order 6. Its non-trivial cycles (2, 3, 6) give ½ + ⅓ + ⅙ = 1 *together*: per direction, the 11
strands in cycles of length 2, 3, 6 have combined vacuum energy −1/24, the same as one ordinary
boson. So per direction we have X (c = 1) plus a sector with true central charge 11 and
**effective** central charge 1. This realises the "c₀ = 2" of the original conversation with a
free, unitary theory, and confirms that c₀ is an effective, not a true, central charge (see
prime-intercept-rule.md, C7). *(symbolic + structural)*

**Owner direction 1 (cubic CFT, ℤ₃).** On the relative coordinates of a loop of d strands the
cyclic permutation acts as the Coxeter element of the Weyl group of A_{d−1} (eigenvalues
e^{2πik/d}, k = 1,…,d−1). For d = 3 this is the 120° rotation of the A₂ root lattice, the ℤ₃ of
the cubic model; for d = 6 it is the Coxeter element of A₅. Whether this is the *same* A₂ as the
N = 2 minimal model with W = Φ³ is **open** *(heuristic link)*.

## 3. All 24 transverse bosons: the rule is a permutation of the bosonic string

In light-cone gauge the bosonic string has 24 transverse bosons, vacuum energy −1. Let π permute
them with cycle lengths ℓ (a "cycle shape"). In the π-twisted sector the vacuum energy is
−(1/24) Σ_ℓ 1/ℓ and the first excited level is 1/N, N = order of π.

| Claim | Status |
|---|---|
| T1. The shape ∏_{d∣N} d^m (each divisor m times) uses m·σ(N) strands; with m·σ(N) = 24 its vacuum energy is −1/N, so the level-1/N states are **massless**. This is exactly the divisor rule with m = D − 2. | **formal** `uniform_strands`, `uniform_massless` |
| T2. All ten integer cases of the rule (N = 1, 2, 3, 5, 6, 7, 11, 14, 15, 23) are cycle shapes of elements of M24. | **formal** check `rule_shapes_in_m24` against the M24 data (data: literature, ATLAS of Finite Groups) |
| T3. In each case D − 2 = m = number of fixed strands. | **formal** `rule_dim_eq_fixed` |
| T4. Over all 21 cycle shapes of M24: the level 1/N is massless **iff** π has a fixed point. | **formal** `m24_massless_iff_fixed` |
| T5. Massless shapes with exactly 2 fixed points (D = 4): **6A = 1²2²3²6², 8A = 1²·2·4·8², 11A = 1²11²**. | **formal** `m24_dim_four` |

| class | shape | N | fixed strands | D = 2 + fixed |
|---|---|---|---|---|
| 1A | 1²⁴ | 1 | 24 | 26 (bosonic string) |
| 2A | 1⁸2⁸ | 2 | 8 | 10 (same vacuum energy as the NS superstring) |
| 3A | 1⁶3⁶ | 3 | 6 | 8 |
| 4B | 1⁴2²4⁴ | 4 | 4 | 6 |
| 5A | 1⁴5⁴ | 5 | 4 | 6 |
| **6A** | **1²2²3²6²** | **6** | **2** | **4** |
| 7AB | 1³7³ | 7 | 3 | 5 |
| 8A | 1²·2·4·8² | 8 | 2 | 4 |
| 11A | 1²11² | 11 | 2 | 4 |
| 14AB | 1·2·7·14 | 14 | 1 | 3 |
| 15AB | 1·3·5·15 | 15 | 1 | 3 |
| 23AB | 1·23 | 23 | 1 | 3 |

(The shapes without fixed points — 2B, 3B, 4A, 4C, 6B, 10A, 12A, 12B, 21AB — give no massless level.)

**Why 6A among the three D = 4 options.** 6A and 11A are "uniform" (every divisor of N, same
multiplicity), so R²⁴ = R² ⊗ R¹² with π = 1 ⊗ π₁₂: each transverse direction i = 1, 2 carries
its own identical copy of the loops, and the spacetime rotation SO(2) ⊗ 1 commutes with π. 8A is
not of this form (its 2- and 4-cycles appear once), so its transverse index cannot ride on all
cycles. Between 6A and 11A, 6A is the one built from the primes 2 and 3, as the owner's rule
requires; 11A is the other uniform solution (prime-intercept-rule.md, C4). *(structural)*

## 4. Physical picture and what is still missing

**Picture (heuristic).** Write R²⁴ = R^{D−2} ⊗ R^{σ(N)}: each spacetime transverse direction i
owns σ(N) strands — one fixed strand (the spacetime coordinate X^i itself) and long strings of
length d ∣ N, d > 1. π acts on the strand label only, so it commutes with SO(D−2) and breaks no
Lorentz symmetry (unlike a complex phase twist, see prime-intercept-rule.md, open problem 1). The
D − 2 states α^i_{−1/N}|σ⟩ (one on each N-loop) form a vector of SO(D−2); light-cone Lorentz
invariance demands that this vector be massless, and T1 says that happens exactly when
(D − 2)·σ(N) = 24. For N = 6: D = 4. **[Withdrawn 2026-12-06: the doublet is not a spacetime
vector. See §5.1.]**

**Open, in order of importance:**

1. **Which directions are spacetime.** In the plain orbifold R²⁴/π the twisted strings move on
   the fixed subspace of π, whose dimension is the number of cycles (8 for 6A), not D − 2 = 2.
   For a 4D theory the centre-of-mass coordinates of the long strings must be compact
   (multiply-wound strings around internal circles). Natural, but not derived.
2. **Tachyons.** This is the bosonic string: the untwisted vacuum (m² ∝ −1) and the twisted vacuum
   (−1/N) are tachyonic. The 2A row reproduces the NS superstring's vacuum energy; the known
   embedding of superstrings in the 26D bosonic string (Casher, Englert, Nicolai, Taormina,
   Phys. Lett. B 162 (1985) 121) suggests looking for the 6A analogue of that mechanism.
3. **Full Lorentz algebra.** Only the first massless level was used. [M^{i−}, M^{j−}] = 0 must be
   checked for the twisted sector, or the theory built as a modular-invariant orbifold.
4. **Modular forms.** The twisted traces involve η_π(τ) = ∏_ℓ η(ℓτ); for 6A,
   η(τ)²η(2τ)²η(3τ)²η(6τ)², a weight-4 form for Γ₀(6) (Mason's M24 eta products; literature,
   to be checked in detail). A modular-invariant partition function for the 6A sector is the
   natural next formal target.

## 5. The 6A twisted sector, level by level

Computed with `src/strings4d/frame_shapes.py` (tests: `tests/test_frame_shapes.py`). One chiral
side, light-cone, levels in units of L₀ − 1:

| level | −1/6 | 0 | 1/6 | 1/3 | 1/2 | 2/3 | 5/6 | 1 |
|---|---|---|---|---|---|---|---|---|
| states | 1 | **2** | 7 | 16 | 39 | 80 | 175 | 336 |

| Claim | Status |
|---|---|
| S1. The 6A-twisted vacuum is a single state at −1/6 (tachyonic, as in any bosonic string). | numerical (exact integer count) `test_6a_twisted_spectrum_first_levels` |
| S2. The massless level holds exactly 2 states, α_{−1/6} on the two 6-cycles. *(Count: numerical.)* **Corrected 2026-12-06:** they are **not** a 4D vector. They form a doublet of the rotation SO(2) ⊗ 1 of R² ⊗ R¹², but in any compactification that rotation also turns compact directions, so it is not a spacetime symmetry; the 4D rotation acts only on the two fixed strands, which the twist leaves alone. The two states are 4D scalars (twisted moduli). gpt-6.2-high reached the same conclusion independently in its geometric 6A model (`notes/six-a-geometric.md` on `model/gpt-6.2-high`). | numerical (count); helicity: retracted, see §5.1 |
| S3. For all ten rule shapes the twisted vacuum weight 1 − 1/N lies in (1/N)ℤ ("type 0" level matching), the condition for a consistent cyclic orbifold of a holomorphic c = 24 theory. | numerical `test_rule_shapes_massless_and_consistent` |
| S4. ~~Closed string: the 2 × 2 = 4 massless twisted states are the graviton + B + dilaton multiplet.~~ **Retracted 2026-12-06.** The 4 states are (1,1) twisted-sector operators that are 4D scalars: the blow-up moduli of the 6A fixed points. The 4D graviton comes, as usual, from the untwisted sector. | retracted |

### 5.1 Correction: what "D − 2 = fixed strands" means (2026-12-06)

The 4D rotation group of a compactification acts only on the non-compact coordinates. A twist
that moves a coordinate cannot leave a non-compact direction in which twisted strings propagate
freely, so the non-compact transverse directions must be among the **fixed** strands. With all
fixed strands non-compact, the rule reads:

> the g-twisted sector has a massless level ⟺ (number of non-compact transverse directions) ·
> σ(N) = 24, for the uniform shapes ∏_{d∣N} d^m. For N = 6 this is D = 4.

The massless twisted states are spacetime **scalars**, not a vector or a graviton. So the rule is
a condition for the twisted sector to have marginal (blow-up) deformations, not a Lorentz
condition. Section 4's "Lorentz invariance demands that this vector be massless" is withdrawn.
*(structural; statuses of S2 and S4 changed above)*

S3 points to a concrete consistent home for the 6A sector: the cyclic orbifold of the Leech
lattice vertex operator algebra (c = 24, symmetry group Co₀ ⊃ M24) by an element with frame shape
1²2²3²6². Such orbifolds are studied in the classification of holomorphic c = 24 theories
(e.g. Möller–Scheithauer, *Dimension formulae and generalised deep holes of the Leech lattice
vertex operator algebra*, arXiv:1910.04947 — **to check** which frame shapes they use).

## 6. Next steps (this branch)

- Build the 6A-twisted partition function and check level matching / modular invariance.
- Decide the spacetime/compact split of 1 (wound long strings) and compute the 4D massless
  spectrum of the 6A sector.
- Look for a fermionic (tachyon-free) version, guided by 2A ↔ NS superstring.

## References

- J. Maldacena, L. Susskind, *D-branes and fat black holes*, hep-th/9604042 (long strings).
- R. Dijkgraaf, G. Moore, E. Verlinde, H. Verlinde, *Elliptic genera of symmetric products and
  second quantized strings*, hep-th/9608096.
- J. H. Conway et al., *ATLAS of Finite Groups* (1985) — M24 classes and cycle shapes.
- G. Mason, *M24 and certain automorphic forms*, Contemp. Math. 45 (1985) — eta products of M24.
- A. Casher, F. Englert, H. Nicolai, A. Taormina, Phys. Lett. B 162 (1985) 121.
