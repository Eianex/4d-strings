# The one definition, part 5: Alpöge's `star` and the ½·I rank lemma in Lean, the square theorem, and eleven HN ranks

**Status:** mixed, every claim labelled (`AGENTS.md` §4).
- The Lean results of §1–§2 are `formal`: `lean/FourDStrings/Math/Entropy.lean` and
  `lean/FourDStrings/Math/HalfIdentityRank.lean`, `lake build` of `lean/` passes, no `sorry`.
- The square theorem of §3 has a short paper proof, written below. Its algebraic identities are
  also checked exactly on 189 sectors (`numerical`).
- The HN ranks of §4 use literature classifications (even unimodular lattices in rank 8, 16 and 24;
  gluing of discriminant forms), applied by a small, conservative program (`numerical` +
  `literature`).

We built nothing in `math/alpoge-arithmetic` or `math/grh-lean`.

**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Follows:** [part 1](the-one-definition.md), [part 2](one-definition-construction.md),
[part 3](one-definition-part3.md), [part 4](one-definition-part4.md).

## 0. In plain words

1. **Alpöge's `star` is now fully in Lean for a square integer matrix** (`formal`). The missing
   piece was the entropy bound log perm ≤ G.
   - The proof is the Gibbs principle. Put the natural probability law on permutations: σ has
     probability proportional to its term Π a_{σ(c)c} in the permanent. Take its one-column
     marginals w.
   - Then Σ w log a − Σ w log w is exactly log perm a plus a relative entropy (KL divergence).
     That divergence is ≥ 0, and the proof only needs log x ≤ x − 1.
   - So, for every integer matrix A with det A ≠ 0, there is a transport plan w (doubly
     stochastic, supported on A ≠ 0) with Σ_ℓ log ℓ·(rank lost mod ℓ) ≤ Σ w log|A| − Σ w log w.
     This is `star` with ε = 0.
2. **The engine of the mod-1 bound is now in this repository's Lean too** (`formal`). If A ≡ ½·I
   modulo integers to within 1/(16N), and |A| ≤ 2^h, then N ≤ rank A·(h + ⌊log₂N⌋ + 8).
   - The source already proves it in Lean (`w056803`). We ported it, with readable names, to our
     Mathlib pin, and it builds here.
   - Its Liouville step is "det(1 − 2Z) is odd".
3. **The perfect-square statement is a theorem.** Let N be an even lattice and θ an isometry with
   no fixed vectors that acts trivially on N*/N. Then the twisted-sector slack
   |N/(1 − θ)N*| = |det(1 − θ)|/|N*/N| is a perfect square.
   - The reason: B(x, y) = ⟨x, (1 − θ)⁻¹y⟩ mod ℤ is a nondegenerate *alternating* form on that
     finite group. Its symmetric part is exactly ½⟨x, y⟩, so "alternating" is the same as "N is
     even".
   - A finite group with such a form has square order. The square root is the NSV degeneracy.
   - Status: paper proof (`heuristic` until someone else checks it, with each step elementary). It
     is checked exactly on all 172 even sectors we have: 11 Z_N twists of T⁶, plus every Coxeter
     element of A1–A8, D4–D8, E6, E7, E8 and its powers.
   - The odd-lattice failures of part 4 are explained: there the form is antisymmetric but not
     alternating. Z8-II gives |M| = 2.
4. **Eleven open HN ranks are settled**, including the two asked for (rank 16 of E8E7D6, rank 8 of
   E7³):

   | model | ranks |
   |---|---|
   | E8 E7 D6 | 16, 17, 18 |
   | E7 E7 E7 | 8, 9, 14 |
   | E8 E6 E6 | 15 |
   | E6 D5 A4 A4 | 7, 8, 9, 10 |

   - Each needs ruling out a sublattice of determinant 1, 2 or 3. Such a lattice glues to A1, E7,
     A2 or E6 into an even unimodular lattice of rank 8, 16 or 24. These are classified: E8; E8²
     and D16⁺; the Niemeier lattices.
   - So it must contain a big root system (E8², D16, A17, D10E7, A11D7, …) that does not fit
     inside the gauge root system.
   - The ranks still open all need determinant ≥ 4. Rank 18 of E8E6E6 is the exception: an E6³
     configuration is not excluded there.

## 1. log perm ≤ G and Alpöge's `star` (task 1)

File: [`lean/FourDStrings/Math/Entropy.lean`](../../lean/FourDStrings/Math/Entropy.lean).

> **`log_permanent_le_entropy`.** Let a be a real square matrix with a ≥ 0 and perm a > 0. Put
> p(σ) = Π_c a_{σ(c),c} / perm a and w_{rc} = P_p(σ(c) = r). Then w ≥ 0, every row and column of
> w sums to 1, w_{rc} ≠ 0 ⇒ a_{rc} ≠ 0, and
>
>     log perm a ≤ Σ_{r,c} ( w_rc log a_rc − w_rc log w_rc ).

*Proof* (as formalised):
1. `sum_marginal_mul`: Σ_{r,c} w_rc f_rc = Σ_σ p(σ) Σ_c f_{σ(c),c}. Row and column sums follow
   (`marginal_row`, `marginal_col`).
2. If p(σ) > 0, every a_{σ(c)c} > 0 and every w_{σ(c)c} ≥ p(σ) > 0. With q(σ) = Π_c w_{σ(c)c},
   the σ-term of the right side is p(σ)(log perm a + log p(σ) − log q(σ)).
3. From log x ≤ x − 1 at x = q/p we get p(log p − log q) ≥ p − q. Summing over σ:
   RHS ≥ log perm a + 1 − Σ_σ q(σ).
4. `sum_perm_prod_le`: Σ_σ Π_c w_{σ(c)c} ≤ Σ_{f: all maps} Π_c w_{f(c)c} = Π_c Σ_r w_rc = 1. ∎

Step 3 is the entropy subadditivity H(σ) ≤ Σ_c H(σ(c)) of part 3 §3.2 (iv), written as one
Gibbs inequality. Since w is admissible, log perm a ≤ G(a) := max_w (…).

> **`alpoge_star_square`.** For A ∈ M_n(ℤ) with det A ≠ 0 there is a doubly stochastic w,
> supported on A ≠ 0, with
>
>     Σ_{ℓ | det A} log ℓ · (n − rank_{𝔽ℓ} A)  ≤  Σ_{r,c} ( w_rc log|A_rc| − w_rc log w_rc ).

That is Alpöge's `star` (`w988133`, part 2 §1.2) for a square matrix: transport-plan columns of
mass 1, ε = 0. It is `one_star` (part 4) chained with the bound above. Status: `formal`.

What is **not** formalised (`STATUS: open`, #191):
- the non-square case (ρ × κ matrices, columns of mass `sh`, the subgradient);
- the converse log perm ≥ G + log(n!/nⁿ), which needs van der Waerden (Egorychev–Falikman), not in
  Mathlib.

Neither is needed for the inequality direction that `star` uses.

## 2. The ½·I rank lemma (task 2)

File: [`lean/FourDStrings/Math/HalfIdentityRank.lean`](../../lean/FourDStrings/Math/HalfIdentityRank.lean).

> **`rank_half_identity_mod_one`.** Let A be a rational X × X matrix (N = |X|) with
> |A_xy| ≤ 2^h. Suppose that for every x, y there is an integer z with
> |½[x = y] − A_xy − z| ≤ 1/(16N). Then N ≤ rank A · (h + ⌊log₂ N⌋ + 8).

| lemma here | source (`P/M48715.lean`) | content |
|---|---|---|
| `abs_det_le_factorial_mul_prod` | `w337850` | \|det A\| ≤ N!·Π_x r_x if \|A_xy\| ≤ r_x |
| `mixRows`, `card_le_rank_of_det_ne_zero` | `w392675`, `w141190` | rows from A on S, from E elsewhere; det ≠ 0 ⇒ #S ≤ rank A |
| `abs_det_add_le` | `w214486` | \|det(A+E)\| ≤ 2^N N! ε^N (a/ε)^{rank A} (multilinear row expansion) |
| `one_le_abs_det_one_sub_two_smul` | `w761184` | det(1 − 2Z) is odd, so \|·\| ≥ 1 (Liouville at ℓ = 2) |
| `four_pow_le` | `w142693` | 4^N ≤ (2^h·16N)^{rank A} |
| `rank_half_identity_mod_one` | `w056803` | the lemma |

This is a port, not a new proof. The statements are the source's, with `w217070` unfolded to
"∃ z : ℤ, |a − b − z| ≤ ε" and `v777704 (x = y)` written as `if x = y then 1 else 0`. The changes
for our Mathlib pin were small: a `noncomputable section`, `Matrix.finrank_span_range_row`, and one
`simp` step in `card_le_rank_of_det_ne_zero`. It is about 150 lines. Status: `formal` here. The
`det_one_add_two_smul_odd` of part 4 is the same parity fact for 1 + 2Z.

## 3. The square theorem (task 3)

### 3.1 Statement and proof

> **Theorem.** Let N be an even lattice (⟨x, x⟩ ∈ 2ℤ) and θ an isometry of N with
> det(1 − θ) ≠ 0 on N ⊗ ℝ. Suppose θ acts trivially on N*/N, i.e. (1 − θ)N* ⊆ N. Put
> M = N/(1 − θ)N*. Then |M| = |det(1 − θ)|/|N*/N| is a perfect square, and M ≅ H ⊕ H for a finite
> abelian group H.

In a twisted sector θ^k, apply it to the moving lattice N_k (even, since it is a sublattice of an
even lattice). Its θ^k has no fixed vectors by construction. Then |M| is the slack of part 4 §3,
and √|M| = |H| is the Narain–Sarmadi–Vafa degeneracy (K. S. Narain, M. H. Sarmadi, C. Vafa,
Nucl. Phys. B288 (1987) 551).

*Proof.* Let S = (1 − θ)⁻¹ (a rational endomorphism). For x, y ∈ N define
B(x, y) = ⟨x, S y⟩ ∈ ℚ.

1. **Symmetric part.** θ is orthogonal, so the adjoint of S is (1 − θ⁻¹)⁻¹ = −(1 − θ)⁻¹θ. Hence
   S + Sᵀ = (1 − θ)⁻¹(1 − θ) = 1, i.e. **B(x, y) + B(y, x) = ⟨x, y⟩ exactly.** In particular
   B(x, x) = ⟨x, x⟩/2.
2. **Well defined on M with values in ℚ/ℤ.**
   - If y = (1 − θ)u with u ∈ N*, then B(x, y) = ⟨x, u⟩ ∈ ℤ.
   - If x = (1 − θ)v with v ∈ N*, then by step 1 B(x, y) = ⟨x, y⟩ − B(y, x), and B(y, x) ∈ ℤ by
     the first case.
3. **Nondegenerate.** Suppose B(x, y) ∈ ℤ for all x ∈ N. Then S y ∈ N*, so
   y ∈ (1 − θ)N*, i.e. y = 0 in M. By step 1, the left radical equals the right radical.
4. **Alternating.** B(x, x) = ⟨x, x⟩/2 ∈ ℤ because N is even. Together with step 1, B is an
   alternating, nondegenerate ℚ/ℤ-valued bilinear form on the finite abelian group M.
5. **Square order.** A finite abelian group with a nondegenerate alternating form is H ⊕ Ĥ ≅ H ⊕ H.
   This is standard (see e.g. C. T. C. Wall, *Quadratic forms on finite groups, and related
   topics*, Topology 2 (1963) 281–298). The short proof, by induction on |M|:
   - Take x of maximal order m. Since B is a perfect pairing, y ↦ B(x, y) maps onto (1/m)ℤ/ℤ.
     Pick y with B(x, y) = 1/m.
   - Then ⟨x, y⟩ ≅ (ℤ/m)², and B restricted to ⟨x, y⟩ is nondegenerate.
   - So M = ⟨x, y⟩ ⊕ ⟨x, y⟩^⊥, and B on the second summand is again nondegenerate and
     alternating. Its order is the order of the subgroup. ∎

Hence |M| = |H|². The index identity is |M| = [N* : (1 − θ)N*]/[N* : N] = |det(1 − θ)|/|N*/N|. ∎

**Where each hypothesis is used.**
- "θ trivial on N*/N" is needed for M to be defined (part 4 outer twists: the ratio is not even an
  integer).
- "N even" is used *only* in step 4. On an odd lattice B is antisymmetric, but B(x, x) can be ½,
  and the order need not be a square. Z8-II on B4 × A1²: M = ℤ/2.
- "θ has no fixed vectors" makes S exist. It holds on the moving lattice by construction.

**Physics reading** (`heuristic`). e^{2πiB} is the commutator of the finite Heisenberg group of
zero modes in the θ-twisted sector of the lattice vertex algebra. Its unique irreducible
representation (finite Stone–von Neumann) has dimension |H| = √|M|: that is the twisted
ground-state degeneracy. This is the structure behind J. Lepowsky, Proc. Natl. Acad. Sci. USA 82
(1985) 8295, and B. Bakalov, V. G. Kac, arXiv:math/0402315. We did not match our M to their
normalisation (they work with L/(1 − θ)L and a cocycle). We only claim the finite-group statement
above.

### 3.2 Numerical check (`numerical`, exact rational arithmetic)

`commutator_form_data` builds B = G·(1 − θ^k)^{−T} on N_k for every sector. It checks the following:

- B + Bᵀ = G (exact);
- B is integral against the generators of (1 − θ^k)N_k* on both sides (well defined);
- |det B|·|M| = 1, which is the nondegeneracy, because (1 − θ^k)N_k* ⊆ B⁻¹ℤ^r with equal covolume;
- B is alternating mod ℤ;
- the Smith invariants of M come in pairs.

`square_theorem_table` runs over every sector k = 1, …, order − 1 with θ^k trivial on the
discriminant group:

- the 11 Z_N twists of part 4;
- the Coxeter elements of A1–A8, D4–D8, E6, E7 and E8.

That is 189 sectors in all. Run `python math-tools/lattice_degree.py --square`.

- **Even lattices: 172 sectors**, all alternating, nondegenerate and paired, so |M| is a square. The
  non-trivial M:

  | M | sectors |
  |---|---|
  | (ℤ/2)² | Z6-II repo k = 3; Z12-I k = 6; Z12-II k = 6; Cox D4 k = 3; Cox D5 k = 4; Cox D7 k = 3, 9; Cox E6 k = 6 |
  | (ℤ/3)² | Z12-I k = 4, 8; Cox E6 k = 4, 8; Cox E7 k = 6, 12 |
  | (ℤ/2)⁴ | Cox D6 k = 5; Cox D7 k = 6 |
  | (ℤ/5)² | Cox E8 k = 6, 12, 18, 24 |
  | (ℤ/2)⁶ | Cox D8 k = 7; Cox E7 k = 9 |
  | (ℤ/3)⁴ | Cox E8 k = 10, 20 |
  | (ℤ/2)⁸ | Cox E8 k = 15 |

- **Odd lattices** (Z4 on B2² × A1², Z8-I, Z8-II): B + Bᵀ = G still holds, but B is never
  alternating. Z8-II has M = ℤ/2 at k = 1, 3, 5, 7, which is not a square.
- Side observation (`numerical`): every M we met is elementary abelian ((ℤ/p)^{2a}), so `star` is
  tight in all of them, as in part 4. We have no proof that this must happen.

## 4. HN ranks by a small-determinant certificate (task 4)

### 4.1 What has to be excluded

Part 4 §4 left open the ranks where a rank-r even sublattice of determinant d < T_r would lie
above the candidate HN polygon. Here T_r = e^{−2·envelope(r)}. The thresholds, from the exact hull
vertices:

| model | open ranks: T_r |
|---|---|
| E8 E7 D6 | 16: 2.52, 17: 3.17, 18: 4.00, 19: 5.04, 20: 6.35 |
| E7 E7 E7 | 8: 2.21, 9: 2.44, 14: 4.00, 15: 4.42, 16: 4.88, 17: 5.38, 18: 5.94, 19: 6.56, 20: 7.25 |
| E8 E6 E6 | 15: 3.46, 16: 4.14, 17: 4.94, 18: 5.90, 19: 7.05, 20: 8.41 |
| E6 D5 A4 A4 | 7: 2.21, 8: 2.47, 9: 2.76, 10: 3.09, 13: 4.34, …, 20: 9.57 |

(At d = T_r exactly the point lies *on* the envelope. That does not change the polygon.)

### 4.2 The hand argument

Let F ⊂ I have rank r and det d. Its roots are roots of I. So every irreducible component of Φ(F)
lies in a single component of Φ(I) = the gauge root system, and the ranks inside one component add
up to at most that component's rank. We use four facts (`literature`):

- (a) An even lattice of odd rank has even determinant (an alternating form over 𝔽₂ in odd
  dimension is degenerate).
- (b) Milgram: the signature mod 8 is fixed by the discriminant form. d = 1 needs r ≡ 0; d = 2
  (ℤ/2, q = ±¼) needs r ≡ ±1; d = 3 (ℤ/3, q = ±⅓) needs r ≡ 2, 6 (mod 8). (J. Milnor,
  D. Husemoller, *Symmetric Bilinear Forms*, Springer 1973, appendix 4; V. V. Nikulin, Math. USSR
  Izv. 14 (1980) 103.)
- (c) Gluing (Nikulin). If q_F ≅ −q_G, then F ⊕ G has an even unimodular overlattice U, in which
  F = G^⊥. We glue to A1 (q = ¼), E7 (¾), A2 (⅓) or E6 (⅔).
- (d) Even unimodular lattices: rank 8 is E8; rank 16 is E8² or D16⁺; rank 24 is the 24 Niemeier
  lattices (Serre, *A Course in Arithmetic*, ch. V; Conway–Sloane, SPLAG ch. 16–18). G is
  generated by roots, so it sits in the roots of U, inside one component.
  - E7 and E6 lie only in E-components; A1 and A2 lie anywhere.
  - The complement F then contains the other components of U's root system, and something
    inside the host component.

The forced root systems:

| d, r | glue | F contains one of |
|---|---|---|
| 1, 8 | — | E8 |
| 1, 16 | — | E8², D16 |
| 2, 7 | A1 → E8 | E7 |
| 2, 9 | E7 → E8², D16⁺ | E8 A1 (E7 ⊄ D16) |
| 2, 15 | A1 → E8², D16⁺ | E8 E7, D14 |
| 2, 17 | E7 → Niemeier | E8², D16, A17, D10 E7 |
| 3, 10 | E6 → E8², D16⁺ | E8 A2 |
| 3, 14 | A2 → E8², D16⁺ | E8 E6, D13 |
| 3, 18 | E6 → Niemeier | E8², D16, D10 E7, A17, E6³, A11 D7 |

(The Niemeier lattices with an E-component are D16E8, E8³, A17E7, D10E7², A11D7E6 and E6⁴. The
Leech lattice has no roots.)

**Result** (`small_det_certificate`; it is conservative, so a leftover piece of a host is treated
as able to hold anything that fits by rank). These ranks are now certified:

- **E8 E7 D6: 16, 17, 18.** Rank 16: d = 1 needs E8² or D16, and only one E8 is available; d = 2 is
  ruled out by signature. Rank 17: d = 2 forces E8², D16, A17 or D10 — none fits. Rank 18: d = 3
  forces one of the Niemeier complements — none fits in E8 + E7 + D6, and E6³ needs three E-slots,
  but D6 cannot hold E6.
- **E7³: 8, 9, 14.** Rank 8: E8 does not fit (rank 8 > 7); d = 2 is excluded by signature. Rank 9:
  d = 2 forces E8 A1. Rank 14: d = 3 forces E8 E6 or D13.
- **E8 E6 E6: 15.** d = 2 forces E8 E7 (rank 15 > 8 in one E8) or D14.
- **E6 D5 A4 A4: 7, 8, 9, 10.** These force E7, E8, E8 A1 and E8 A2.

So the two ranks asked for (E8E7D6 rank 16, E7³ rank 8) are settled, and so are nine more. Status:
`literature` facts + exact enumeration of their consequences (`numerical`); the polygon points
themselves were exact already.

**Still open.** Every remaining rank needs d = 4 (or more) excluded. Det 4 is allowed by signature
at every rank (discriminant groups ℤ/4 or (ℤ/2)²), and the gluing partners of rank ≤ 8 are many.
Rank 18 of E8 E6 E6 also keeps d = 3, because E6³ does fit there. The case could be real: the
complement of E6 in the Niemeier lattice E6⁴ is an (E6³)⁺ of det 3. Whether it sits inside I is
an `idea to check`. If it does, the HN polygon of E8E6E6 gets a new vertex at rank 18.

The updated table of part 4 §4.2, "ranks not certified":

| model | part 4 | part 5 |
|---|---|---|
| E8 E8 D4 A2 | none | none |
| E8 E7 D6 | 16–20 | **19, 20** |
| E7 E7 E7 | 8, 9, 14–20 | **15–20** |
| E8 E6 E6 | 15–20 | **16–20** |
| E6 D5 A4 A4 | 7–10, 13–20 | **13–20** |

## 5. Next steps

1. Formalise the square theorem in Lean. Steps 1–4 are linear algebra over ℚ. Step 5 (alternating
   forms on finite abelian groups have square order) is not in Mathlib. It is a good,
   self-contained target.
2. Rank 18 of E8 E6 E6: test whether (E6³)⁺ (det 3) embeds in I. Search for three mutually
   orthogonal E6 root subsystems inside Φ(I) = E8 + E6 + E6 (one E6 inside E8) whose saturation
   has det 3. If it does, the HN polygon changes.
3. The det-4 cases: classify even lattices of det 4 by gluing to A3, D5 or A1² partners into rank
   16/24 unimodular lattices, as in §4.2. This is a finite but longer table.
4. Alpöge's `star` for rectangular v, with column masses `sh`: the same Gibbs argument, with a
   law on injections instead of permutations.
5. Expert check (#191): is the mod-ℤ ½·I rank lemma known in the matrix-rigidity literature?

## Reproduction

```bash
git submodule update --init --depth 1 math/alpoge-arithmetic math/grh-lean
PY=local/.venv/bin/python
(cd lean && lake build)                                        # §1-§2, needs Mathlib
nice -n 10 $PY math-tools/lattice_degree.py --square           # §3 (~2 s)
nice -n 10 $PY -m pytest tests/test_math_lattice_degree.py -q  # §3-§4
```
