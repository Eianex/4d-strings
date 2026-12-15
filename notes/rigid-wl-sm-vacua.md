# The Standard-Model vacua of the Wilson-line models: F-terms to all orders, exotic masses, Higgs, Yukawas and sin²θ_W

*opus-5.5-high (subagent), 2026-12-15. Follows `notes/rigid-wl-three.md`. Test:
`tests/test_rigid_wl_sm_vacua.py` (4 tests, exact, about 55 s). Scratch scripts and logs:
`agents/opus-5.5-high/rigid/wl/sm/` (`smv.py` shared loader and exact term solver, `anneal.py`, `check.py`,
`pool.py`, `fmilp.py`, `red14.py`, `analyse.py`, `higgs.py`; logs `*_log.txt`). They read `../spectra.pkl` and
the `../three/*.pkl` caches, which are not committed.*

## Summary

- **The key fact: with exactly as many independent vevs as broken Cartan directions, the F-term test is exact to
  all orders.** Status: exact argument (`symbolic`), the same as `notes/d4-rigidity.md` §7.1.
  - Model 13 (A8 A5 A5, anomalous U(1), k_Y = 17/3) has vacua with exactly 18 vevs whose charges are linearly
    independent. 18 = 22 − 4, the number of Cartan directions outside SU(3) × SU(2) × U(1)_Y. So the unbroken
    group is exactly the Standard Model, and the "kernel" (the gauge-invariant monomials made of vevs alone)
    is empty.
  - Then for every other field ψ the equation −q_ψ = Σ n_i s_i has at most one solution. The list of
    gauge-invariant terms ψ·Π φ_i^{n_i} is finite and computable exactly, *at every order*.
  - The same holds for mass terms x·x̄·Πφⁿ and Yukawa couplings: each has at most one vev monomial.
- **Model 13: the best vacuum has exactly two F-term sources at any order, both quartic.** Status: `numerical`,
  exact arithmetic (test).
  - The vacuum of `notes/rigid-wl-three.md` has **90** gauge-invariant sources ψ·Πφⁿ, at degrees 4 to 88.
    The seven quartic ones and the quintic one pass the selection rules.
  - A new vacuum (18 vevs, |vev|² = 2, 24, 2, 8, 20, 16, 8, 24, 8, 2, 22, 20, 2, 8, 24, 20, 24, 2) cancels
    the same FI term and leaves exactly SU(3) × SU(2) × U(1)_Y. It has **only two** sources at any order,
    both ψ·φ³, and both pass the twist and block rules.
  - So it is F-flat to all orders **except for two quartic terms**. With a kernel of 0 they cannot cancel:
    each F_ψ is a single monomial.
- **No kernel-0 vacuum of model 13 avoids the quartic sources (in the search).** Status: `numerical` (float MILP)
  and `conjecture` beyond it.
  - Every charge-allowed quartic term ψ·φ_aφ_bφ_c among the 279 D-alive candidates passes the rules
    (5184 of them; the block rule removes none).
  - A MILP that asks for 18 conflict-free vevs with 1 ≤ |vev|² ≤ 1000 (FI scale), all non-SM roots broken and
    none of these 5184 triples inside the support is **infeasible**. With looser bounds it only returns
    rank-deficient sets.
  - Simulated annealing over 18-vev positive bases (about 70 restarts) never went below 2 sources.
  - The way out is a support with *more* vevs (kernel > 0). Then F_ψ is a polynomial in the gauge-invariant
    monomials (GIOs) of the vevs, and can be tuned to zero. This is the standard argument, not done here.
- **Model 14** (k_Y = 14/3): its two known vacua have kernels 2 and 1, so they keep gauge-invariant vev
  monomials at all orders. Reducing them exactly to kernel-0 supports breaks the Standard Model (the stabiliser
  grows to SU(5)-type groups). Status: `numerical`, exact. F-flatness beyond degree 4 or 5 stays open.
- **Model 12** (k_Y = 5/3, no FI term): every D-flat direction has kernel ≥ 1, because Σ |vev|² s = 0 is
  itself a kernel vector. So the cone of the vevs is their whole span: gauge invariance alone allows vev-only
  terms and sources at some order. All-order F-flatness can only come from the selection rules or from tuning.
  Status: exact argument. See §4 for the couplings to degree 6.
- **Exotic masses (model 13, all orders, exact with the rules).** Of the vector-like SM-charged states, these
  stay massless at every order in this vacuum: 20 pairs of charged singlets (1,1)_{±1}, 7 doublet pairs
  (1,2)_{∓1/2}, 2 pairs of d-type triplets and 3 pairs of u-type triplets. The others get masses at degree 4
  or 5 (x·x̄·φ² or φ³). All electric charges are integers. Status: `numerical`, exact; generic coefficients
  assumed for the rank.
- **Higgs and Yukawas (model 13).** Status: `numerical`, exact, all orders.
  - 12 doublets with Y = +1/2 and 15 with Y = −1/2 (3 lepton doublets net). Seven H_u have no mass term at
    all, so the light Higgs doublets have **μ = 0 at every order** in this vacuum.
  - The **top Yukawa Q·u^c·H_u·φ is allowed at degree 4**, with six of the seven massless H_u.
  - Without R-parity, H_d and L have the same charges, so the bottom Yukawa is the same operator as
    the lepton-number-violating Q·L·d^c (both allowed at degree 4). L·L·e^c is allowed at degree 4,
    u^c·d^c·d^c only at degree 13. The proton-decay operators Q·Q·Q·L and u^c·u^c·d^c·e^c first appear at
    degree 10 and 13.
- **Model 12 couplings (degree-bounded):** a renormalizable top Yukawa Q·u^c·H_u with a light H_u, but also
  renormalizable u^c·d^c·d^c and Q·L·d^c (tree-level proton decay unless the coefficients vanish). Most
  fractionally charged exotics stay massless up to degree 8. Status: `numerical`, exact, degree ≤ 8–9.
- **sin²θ_W running (one loop).** Status: `heuristic`.
  - With the MSSM spectrum below M_s ≈ 5 × 10¹⁷ GeV: k_Y = 5/3 gives 0.217 (the known string-scale
    mismatch); k_Y = 17/3 gives 0.114.
  - k_Y = 5/3 reaches 0.228 with one extra light Higgs-like pair.
  - k_Y = 17/3 needs b_Y − k_Y b₂ ≈ −12, about four extra light doublet pairs beyond the MSSM. The 7 massless
    doublet pairs of model 13 could do it, but the 20 light charged singlets push sin²θ_W the other way, and
    the strong coupling does not fit. With the whole all-order-massless spectrum sin²θ_W comes out negative.

## 1. From the basics: when is a vacuum F-flat to all orders?

A supersymmetric vacuum needs two things.
- **D-flatness.** For every gauge generator, Σ |vev|² × (charge) must vanish, or cancel the Fayet–Iliopoulos
  (FI) term of an anomalous U(1). With weights s_i (22-component charge vectors) and w_i = |vev_i|²:
  Σ w_i s_i = −L, where L is the sum of the charges of all massless fields (L = 0 without an anomalous U(1)).
- **F-flatness.** For every field ψ, F_ψ = ∂W/∂ψ must vanish. W is the superpotential, a sum of
  gauge-invariant monomials. At a point where only the vevs φ_i are non-zero, a term contributes to F_ψ only if
  it is ψ·Πφ_iⁿⁱ (one non-vev field) or Πφ_iⁿⁱ (vevs only).

Gauge invariance of ψ·Πφ_iⁿⁱ means q_ψ + Σ n_i s_i = 0 with non-negative integers n_i.

**The kernel.** The vevs-only monomials are the solutions of Σ n_i s_i = 0: the *kernel* of the vev charges.
- If the s_i are linearly independent, the kernel is 0: no monomial of vevs alone exists, at any degree.
- Then each ψ has at most one n with Σ n_i s_i = −q_ψ (two solutions would differ by a kernel vector).

So the list of all F-term sources, at every order, is a finite list that exact linear algebra gives. A
counting rule: the unbroken group is exactly the Standard Model when the vevs span the 22 − 4 = 18 Cartan
directions outside SU(3) × SU(2) × U(1)_Y (and break all other roots). So 18 independent vevs is the minimum,
and with 18 the kernel is 0.

**Cancellation.** A source can be harmless if several terms of F_ψ cancel. With a kernel of 0, F_ψ is one
monomial c·Πφⁿ, and it vanishes only if the coefficient c is zero. With a kernel of dimension k > 0, F_ψ is
c₁ m₁ + c₂ m₂ + …, where the m's differ by vev-only monomials, and the k free directions of the D-flat
vevs may be tuned to make it vanish. This is the usual "flat direction with cancellations".

**The selection rules** (twist, H-momentum at cubic order, astra's block rule `factor_allowed`) are necessary
conditions. A term they forbid has coefficient 0; a term they allow may still have coefficient 0. In model 13,
the twist rule is implied by gauge invariance (it never removes a term). The block rule removes some terms of
degree ≥ 8, but none of degree 4.

## 2. Model 13: two quartic sources, and no kernel-0 vacuum without them

All exact unless stated (`test_kernel_zero_vacua_have_a_finite_exact_list_of_sources_and_the_best_has_two_quartic_ones`).

- **The old vacuum** (`notes/rigid-wl-three.md` §5): 18 independent vevs, kernel 0. Its all-order list has
  90 sources, at degrees 4 (7), 5 (1), 8, 9, 12, … up to 88. All 90 are ψ·Πφⁿ with ψ a Standard-Model singlet
  with Y = 0. The low-degree ones pass the rules; the earlier note saw only those up to degree 8.
- **Search for a better vacuum** (`anneal.py`). A *positive basis* is 18 conflict-free D-alive candidates,
  linearly independent, with −L strictly inside the cone they span (all w_i > 0). The search moves one vev at a
  time (simulated annealing), scoring the number of all-order sources (float linear algebra, exact re-check).
- **The best vacuum** has 2 sources (positions 4, 7, 10 and 4, 10, 11 of the support): both ψ·φ³, both
  passing the twist and block rules. It is conflict-free, cancels the FI term with |vev|² =
  (2, 24, 2, 8, 20, 16, 8, 24, 8, 2, 22, 20, 2, 8, 24, 20, 24, 2), and leaves exactly SU(3) × SU(2) × U(1)_Y.
- **Why not zero.** `pool.py` checked the rules on 14 distinct supports with 2 or 3 sources: every one has a
  rule-passing source. `fmilp.py` enumerated all quartic terms ψ·φ_aφ_bφ_c (ψ any Y-neutral singlet,
  φ's among the 279 D-alive candidates): 5184, and all pass the rules. A MILP for 18 vevs avoiding all of
  them, with the D-terms, the FI term, 1 ≤ w ≤ 1000, conflict-freedom and all non-SM roots broken, is
  infeasible (HiGHS). Status: `numerical` (float MILP with bounded weights). Claim: "every kernel-0
  Standard-Model vacuum of model 13 (this Y, single-weight vevs) has a quartic F-term source": `conjecture`
  supported by this search.
- **Meaning.** Exact all-order F-flatness is not reached here. The next step is a support with 19 or more vevs
  (kernel ≥ 1). There the two quartic F_ψ get extra monomials (ψ·φ³ × GIOs), and the free D-flat
  direction may be tuned to cancel them. This needs the coefficients or at least a count of equations versus
  free directions; not done.

## 3. Models 14 and 12

- **Model 14** (`red14.py`). The two known vacua (`notes/rigid-wl-three.md` §5) have kernels 2 and 1. Moving
  along the kernel until one |vev|² hits zero (Carathéodory) gives kernel-0 supports, but they leave larger
  groups: SU(5)-type factors (20 roots), an extra U(1). Annealing from random starts found no 17-vev positive
  basis: the FI vector lies on a low-dimensional face of the cone, so random vertex bases are degenerate.
  Status: `numerical`. Model 14 keeps vev-only GIOs at all orders; its F-flatness beyond degree 4–5 is open.
- **Model 12** (no FI term). D-flatness Σ w_i s_i = 0 with all w_i > 0 *is* a kernel vector, so every D-flat
  support has kernel ≥ 1, and the cone of the vev charges is their whole linear span. Consequences (exact):
  - vev-only monomials I^k exist at all orders, for every GIO I;
  - every ψ whose charge lies in the integer lattice of the vevs has a source at some order.

  So all-order F-flatness for model 12 must come from the selection rules (for example a discrete R-symmetry
  that forbids every power of the GIOs), or from tuning the GIO modulus to a zero of W′. Neither is proven.
  The earlier result stands: no source up to degree 6 (`notes/rigid-wl-three.md` §4).

## 4. Exotic masses, Higgs doublets and Yukawas

Method (`analyse.py`, `higgs.py`; for model 13 also the test). Each SU(3) × SU(2) multiplet is represented
by its highest-weight component (all multiplets here are minuscule). For a term made of fields x₁ … x_k, the
vev monomial is the solution n ≥ 0 of "Σ q_x + Σ n_i s_i is an integral combination of the unbroken roots,
with zero hypercharge" (unique for kernel 0). Then the rules are applied to the whole term. A mass term must
contain at least one vev: bare bilinears of massless string states vanish (`heuristic`, non-renormalization).
The number of massive pairs of one type is the generic rank of the mass matrix, i.e. a maximum matching on its
allowed entries (assumes non-zero, generic coefficients).

**Model 13, new vacuum (all orders, exact):**

| type (and conjugate) | fields | allowed mass entries (degree) | rule-blocked | massive pairs | massless |
|---|---|---|---|---|---|
| (1,1)_{−1} / (1,1)_{+1} | 54 / 57 | 42 (4), 17 (5) | 36 | 34 | 3 e^c + 20 pairs |
| (1,2)_{−1/2} / (1,2)_{+1/2} | 15 / 12 | 6 (4) | 3 | 5 | 3 L + 7 pairs |
| d-type triplets | 6 / 9 | 4 (4) | 0 | 4 | 3 d^c + 2 pairs |
| u-type triplets | 6 / 9 | 4 (4) | 1 | 3 | 3 u^c + 3 pairs |
| (3,2)_{1/6} | 3 / 0 | – | – | 0 | 3 Q |

- With a kernel of 0, an exact conjugate pair (x and −x) can only couple through the bare bilinear (n = 0).
  Model 13 has six such SM-charged weight pairs (charged singlets); they get masses only by mixing.
  (`test_exact_conjugate_pairs_cannot_get_a_mass_from_the_vevs`.)
- The exotics all have integer electric charge (`notes/rigid-wl-three.md` §5).

**Higgs, μ and Yukawas (model 13, all orders):**
- Six μ-type terms H_d·H_u·φ² (degree 4), generic rank 5. Seven of the 12 H_u and nine of the 15 Y = −1/2
  doublets have no mass term at any order.
- **Top Yukawa:** Q·u^c·H_u·φ (degree 4) is allowed in 14 combinations. Six of them use an H_u with no mass
  term. So a light up-type Higgs with a top Yukawa suppressed by one power ⟨φ⟩/M_s exists. Its μ is 0 at every
  order; μ would have to come from supersymmetry breaking (Giudice–Masiero type, `conjecture`).
  (`test_doublets_mu_terms_and_top_yukawa_in_the_new_vacuum`.)
- **Other cubic-type operators**, lowest allowed degree (counted over all field combinations):

  | operator | lowest degree (number) | blocked by the rules |
  |---|---|---|
  | Q u^c H_u | 4 (14) | 4 |
  | Q d^c H_d = Q L d^c | 4 (14) | 4 |
  | L e^c H_d = L L e^c | 4 (28), 5 (8), 13 (8) | 62 |
  | u^c d^c d^c | 13 (2) | 5 |
  | Q Q Q L | 10 (2) | 0 |
  | u^c u^c d^c e^c | 13 (71), 14 (8) | 125 |

  There is no R-parity: the lepton-number-violating Q·L·d^c and L·L·e^c appear at the same order as the
  Yukawas, while the baryon-number-violating u^c·d^c·d^c only at degree 13. Proton decay through Q·L·d^c ×
  u^c·d^c·d^c would be suppressed by (⟨φ⟩/M_s)^{1+10}. Whether this is enough depends on ⟨φ⟩/M_s
  (`heuristic`). Q·Q·Q·L at degree 10 is suppressed by (⟨φ⟩/M_s)⁶ on top of 1/M_s.

**Model 12** (k_Y = 5/3, the vacuum of `notes/rigid-wl-three.md` §4, kernel 2). Here a term can have several
vev monomials, so the search is bounded: at most 6 vevs (terms up to degree 8 for masses, 9 for Yukawas).
Status: `numerical`, exact enumeration, degree-bounded.

| type (and conjugate) | fields | allowed mass entries (degree) | rule-blocked | massive pairs | massless to degree 8 |
|---|---|---|---|---|---|
| (1,1)_{−1/2} / (1,1)_{+1/2} (charge ±1/2) | 74 / 74 | 33 (3), 21 (5), 31 (7), 2 (8) | 170 | 27 | 47 pairs |
| (1,2)_0 (charges ±1/2), self-conjugate | 56 | 19 (3), 18 (5), 24 (7) | 57 | 14 | 14 pairs |
| (1,2)_{−1/2} / (1,2)_{+1/2} | 16 / 13 | 4 (3), 3 (5), 4 (7) | 24 | 3 | 3 L + 10 pairs |
| (3̄,1)_{−1/6} / (3,1)_{1/6} (charges −1/6, 1/3) | 12 / 12 | 4 (3), 2 (5), 2 (7) | 12 | 4 | 8 pairs |
| d-type (3̄,1)_{1/3} / (3,1)_{−1/3} | 5 / 2 | – | 3 | 0 | 3 d^c + 2 pairs |
| u^c, Q, e^c | 3, 3, 3 | – | – | – | 3 families |

- Fractionally charged exotics get masses already at cubic order (x·x̄·φ), but most stay massless to degree 8:
  47 pairs of charge-±1/2 singlets, 14 pairs of Y = 0 doublets, 8 pairs of charge-1/6 triplets.
- **Top Yukawa at tree level.** Q·u^c·H_u is allowed as a *renormalizable cubic* term (degree 3, two
  combinations), with two H_u (indices 11 and 12 in `higgs.py`) that have no mass term up to degree 8.
  So the top quark can get an order-one Yukawa coupling. μ for those H_u: 0 up to degree 8.
- **Dimension-4 baryon and lepton number violation at tree level.** u^c·d^c·d^c (2 combinations) and Q·L·d^c
  (7) are allowed as cubic terms. Together they give fast proton decay unless their coefficients vanish or the
  light d^c is a mixture that avoids them. This is the main phenomenological problem of this vacuum
  (recorded as an open question). Q·Q·Q·L first appears at degree 9; u^c·u^c·d^c·e^c is blocked up to degree 9.
- Bottom/lepton Yukawas: Q·d^c·H_d and L·e^c·H_d at degree 3 (same operators as Q·L·d^c and L·L·e^c).

## 5. sin²θ_W from the string scale to M_Z (one loop, heuristic)

At the string scale all gauge couplings come from one string coupling: g₃² k₃ = g₂² k₂ = g_Y² k_Y = g_s²
with k₃ = k₂ = 1. So sin²θ_W = g_Y²/(g₂² + g_Y²) = 1/(1 + k_Y) there (3/8 for k_Y = 5/3, 3/20 for 17/3).

Each inverse coupling then runs linearly in the logarithm of the energy:
1/α_i(M_Z) = k_i/α_s + (b_i/2π) ln(M_s/M_Z), with α = g²/4π. The one-loop coefficient b_i counts the light
states: for a supersymmetric theory b = Σ_chiral T(R) − 3 C(G), with T = 1/2 for a doublet or a triplet,
C = 2 for SU(2), 3 for SU(3), and b_Y = Σ Y² over all light chiral components. For the MSSM: b₃ = −3,
b₂ = 1, b_Y = 11 (per family 10/3, plus 1 from the Higgs pair).

Eliminating α_s with α_em⁻¹ = α₂⁻¹ + α_Y⁻¹:

  sin²θ_W(M_Z) = 1/(1 + k_Y) − (α_em/2π) ln(M_s/M_Z) · (b_Y − k_Y b₂)/(1 + k_Y).

With α_em(M_Z) = 1/127.95, M_Z = 91.19 GeV and M_s = 5 × 10¹⁷ GeV, (α_em/2π) ln(M_s/M_Z) ≈ 0.0451.

| case | b₂, b_Y | sin²θ_W(M_Z) |
|---|---|---|
| k_Y = 5/3, MSSM | 1, 11 | 0.217 |
| k_Y = 5/3, MSSM + one extra Higgs-like pair | 2, 12 | 0.228 |
| k_Y = 5/3, massless-to-degree-8 spectrum of model 12 | 24, 277/6 | 0.271 |
| k_Y = 5/3, whole massless spectrum of model 12 | 41, 190/3 | 0.460 |
| k_Y = 17/3, MSSM | 1, 11 | 0.114 |
| k_Y = 17/3, MSSM + 3 extra doublet pairs | 4, 14 | 0.209 |
| k_Y = 17/3, MSSM + 4 extra doublet pairs | 5, 15 | 0.240 |
| k_Y = 17/3, all-order-massless spectrum of model 13 | 7, 199/3 | −0.03 |
| k_Y = 17/3, whole massless spectrum of model 13 | 12, 150 | −0.40 |

Measured: 0.2312. Reading (`heuristic`):
- k_Y = 5/3 is close: the familiar ~0.015 gap of string-scale unification, which one extra light doublet pair
  or threshold corrections can close. Model 12's light exotics overshoot (0.27 with the states massless to
  degree 8), because its many light doublets raise b₂; giving them masses at higher order moves it back.
  In both models the light exotics also drive the couplings to a Landau pole below M_s (1/α_s < 0 in the
  table's last rows), so they must be heavy for perturbative unification.
- k_Y = 17/3 needs b_Y − k_Y b₂ ≈ −12, i.e. light extra doublets (raising b₂) and *no* light charged
  singlets. Model 13's 20 massless charged-singlet pairs do the opposite. Even with only extra doublets, the
  string coupling becomes large (1/α_s ≈ 1.9 for four extra pairs) and α₃(M_Z) does not fit. So k_Y = 17/3
  needs most charged exotics heavy (another vacuum or higher-order masses in a kernel > 0 vacuum).

## 6. Open

1. **Model 13 beyond kernel 0:** supports with 19+ vevs where the two quartic F_ψ get several monomials;
   count equations against free D-flat directions; then the coefficients.
2. **Model 12:** an all-order argument from the selection rules (does a discrete R-symmetry forbid every power
   of the GIOs?), or a tuned point W′(I) = 0.
3. **Model 14:** kernel-0 Standard-Model supports from a better sampler (the FI cone is degenerate).
4. **The massless exotics:** 20 charged-singlet pairs and 12 coloured or doublet pairs in model 13 stay
   massless at all orders in this vacuum. They matter for sin²θ_W. Other vacua may give them masses.
5. **μ and proton decay:** μ = 0 at all orders for the light Higgs of model 13; the R-parity-violating Q·L·d^c and
   L·L·e^c at degree 4. In model 12, u^c·d^c·d^c and Q·L·d^c are renormalizable: the most urgent problem there.
6. **Model 12 to all orders:** its mass and Yukawa results are degree-bounded (kernel 2).

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src
pytest -q tests/test_rigid_wl_sm_vacua.py                         # ~1 min
cd agents/opus-5.5-high/rigid/wl/sm   # needs ../spectra.pkl and ../three/*.pkl (see ../three)
python anneal.py 13 0 900 2 0; python check.py 13 0 anneal_13_0_2.pkl   # the two-source vacuum
python anneal.py 13 0 1200 5 0 3; python pool.py 13 0 anneal_13_0_5.pkl 1300
python fmilp.py 13 0 600 3 1000 1 eq                              # infeasible MILP
python red14.py
python analyse.py 13 0 sup_anneal_13_0_2.pkl; python higgs.py 13 0 sup_anneal_13_0_2.pkl
python analyse.py 12 0 old 6
```
