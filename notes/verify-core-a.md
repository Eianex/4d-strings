# Independent verification of R120–R124 (the intrinsic core), verifier A

Verifier: `opus-5.5-high` (independent review sub-agent), 2026-12-15.
Target: `notes/intrinsic-core.md`, issues #243–#247, branch `opus-5.5-high/integration22`.

**Method.** Every finite claim was recomputed from scratch with exact fractions. I did **not** read or
import `src/strings4d/intrinsic_core.py` or its tests. My scripts are:

- [`agents/opus-5.5-high/verify/left_census.py`](../agents/opus-5.5-high/verify/left_census.py):
  the cycle-shape census of S₂₄ (R120 left side, R121, R122). It runs in under a second.
- [`agents/opus-5.5-high/verify/gepner_channel.py`](../agents/opus-5.5-high/verify/gepner_channel.py):
  the right-side frame (R120) and the Gepner channels (R123). It runs in about 8 s. A self-test checks the
  min-plus DP for the class minima against brute force.

The outputs are saved next to the scripts (`left_census.out`, `gepner_channel.out`).

The vacuum energy of a cycle was **not** taken from the note. I derived it from the eigenvalue formula:
a real boson twisted by e^{2πik/d} has ground energy −1/24 + (k/d)(1 − k/d)/4. Summing over
k = 0, …, d−1 gives exactly −1/(24d) for every d ≤ 24 (asserted in the script). So
E_g = −(1/24) Σ_cycles 1/d. This matches M2 and the note.

## Verdict table

| Claim | Content checked | Verdict |
|---|---|---|
| R120 right | D ∈ {2,4,6,8} from c_R = 12 − 3(D−2)/2 ∈ 3ℤ, c_R ≥ 3 (h ≤ c/6 for h = 1/2); D = 10 gives c_R = 0 | CONFIRMED |
| R120 right | labels = N × weight ⇒ N = 6ℓ_a | CONFIRMED (trivial) |
| R120 left | P1 alone, 2,3-orders: exactly 7 shapes, D = 2 + m₁ ∈ {26,10,8,6,4} | CONFIRMED |
| R121 | 586 shapes with order 2^a3^b; L alone: 81; P1 alone: 7; L + P1: exactly 1²⁴, 1⁸2⁸, 1⁶3⁶, 1²2²3²6², all uniform divisor shapes with D = 2 + 24/σ(N) | CONFIRMED |
| R121 | the 3 non-L P1 shapes are 1²2⁷4², 1⁴2²4⁴, 1²2¹4¹8² | CONFIRMED |
| R121 | generalized shape 1²2⁻¹⁶3³⁴6⁻⁸ satisfies Σdm = 24, E = −1/6, L; the L + P1 generalized solutions at N = 6, m₁ = 2 form a one-parameter integer family (step (18, −32, 10) in (m₂, m₃, m₆), through (2,2,2)) | CONFIRMED |
| R122 | P1 and 6 \| N, 2,3-orders: only 6A = 1²2²3²6², D = 4, no need for L | CONFIRMED (but see caveat C2: the 2,3 restriction is load-bearing) |
| R122 | powers: 6A² = 1⁶3⁶, 6A³ = 1⁸2⁸, 6A⁶ = 1²⁴ (D = 8, 10, 26); E(g^ℓ) = −1/ord(g^ℓ) for every ℓ | CONFIRMED |
| R122 | first twisted modes 1/6, 1/3, 1/2 in the g, g², g³ sectors; 1/6 + 1/3 + 1/2 = 1; 6 is the only perfect number with primes 2, 3 | CONFIRMED (the last one is also elementary: 2^{p−1}(2^p − 1) with 2^p − 1 = 3) |
| R122 | σ(12), σ(18), σ(24) = 28, 39, 60, none divides 24 | CONFIRMED |
| R122 | 1⁻¹2⁸3³: Σdm = 24, E = −1/6, order 6 (P1 holds, m₁ = −1) | CONFIRMED |
| R123 | numbers of A-type Gepner products: 3 (c = 3), 17 (c = 6), 168 (c = 9) | CONFIRMED (168 also agrees with the standard literature count) |
| R123 | trio in the chiral ring: 2, 13, 146 | CONFIRMED |
| R123 | trio with Z₆ labels 1, 2: 0, 6, 95; the D = 6 list (1,6,22), (1,10,10), (2,4,10), (4,4,4), (1,1,2,10), (1,1,4,4) | CONFIRMED |
| R123 | D = 8: the trio exists for (1,1,1) and (1,4), but all Z₆ labels are even | CONFIRMED |
| R123 | strong channel (sector minima, conjugates counted) fails in every A-type Gepner product | CONFIRMED by a full scan (D = 8, 6, 4: all Z₆ characters, conjugates counted) **and** by the parity lemma, which I checked as a proof valid for every D |
| R124 | the chain: A1, A2, A3, P1, C, F, 2·3 ⇒ N_L = 6, 6A, D = 4 | CONFIRMED as a logical chain; see C1–C5 for what it does and does not show |
| R124 | the right side at D = 4 is realizable by Z₆-II with free fields (R089) | UNVERIFIABLE here (not in scope; R089 was not recomputed) |

**No numerical discrepancy was found.** Every finite number in R120–R123 that I recomputed agrees exactly.

## The parity lemma (R123), checked as a proof

The strong channel requires a class-1 (or class-5) chiral monomial, so some generator x_j has an odd
label χ_j. Since (k_j + 2)χ_j ≡ 0 (mod 6) and χ_j is odd, k_j + 2 is even, so k_j + 2 ≥ 4. Then x_j
itself is a nonzero chiral primary (l = 1 ≤ k_j) of weight 1/(2(k_j + 2)) ≤ 1/8. Its label is 1, 3
or 5:

- label 1 or 5: it lies in class {1,5} below 1/6;
- label 3: it lies in class 3 below 1/2.

The proof is complete and does not depend on D. Step 2 of the note ("a contains x_j with weight
≤ 1/6, so k_j + 2 ≥ 3") is redundant, because k_j ≥ 1 already gives this, but it is harmless. The
note's "checked by code for D = 8, 6 and D = 4 without conjugates" undersells it: the lemma is a
proof. My scan counts conjugates and covers D = 4 in full.

## Critical reading of the logic

**C1. No circularity in R121, but D = 4 is put in through C.** The divisor rule is **not** assumed.
L only says "m₁ identical blocks with one fixed strand each". The census then forces each block to be
one cycle of every divisor of N. That is a real derived statement. On its own, L + P1 gives the whole
R001 family {26, 10, 8, 4} and selects nothing. The selection of D = 4 comes from **C**, the
requirement 6 | N_R. C comes from the weights 1/6 and 1/3 of the R039 channel, which are the 1/6–1/3
pattern of the origin. So the chain is "the origin's 1/6 + 1/3 ⇒ D = 4" via P1 + F + A2 + A3 + 2·3,
not "world-sheet algebra ⇒ D = 4". The note says this honestly in §5 ("this is **not** a deduction of
D = 4 from world-sheet physics alone"). The issue titles and headline wording ("álgebra ⇒ D = 4")
should keep that qualifier.

**C2. The restriction to primes 2 and 3 is load-bearing for R122; L + P1 ⇒ divisor rule is not.**
I extended the census to all 1575 cycle shapes of S₂₄, which is not claimed in the note:

- L + P1 gives exactly the uniform divisor shapes for **every** N with σ(N) | 24: N = 1, 2, 3, 5, 6, 7,
  11, 14, 15, 23. Examples are 1⁴5⁴ (D = 6), 1³7³ (D = 5), 1²11² (D = 4), 1·2·7·14, 1·3·5·15 and
  1·23 (D = 3). No non-uniform shape appears. (For comparison, P1 alone gives 19 shapes over all orders.) So **R121 holds without the 2,3 restriction**, which
  strengthens it.
- P1 and 6 | N without the restriction gives **two** shapes: 6A and 3·5·6·10, which has order 30,
  no fixed strand, D = 2 and E = −1/30. The note's sentence "ni siquiera hace falta L" is therefore
  true **only** with the 2·3 restriction. Without it, either L or the restriction is needed. Also,
  D = 4 is reached by 1²11² under L + P1 if 11 were allowed (it fails 6 | N, so the R122 chain still
  excludes it).

**C3. P1 does real work beyond modular invariance.** With 6 | N and only the necessary condition
N·E_g ∈ ℤ, four 2,3-shapes survive: 6A, 1⁷3¹4²6¹, 1⁵2⁵3¹6¹ and 1¹2³3³4². So P1 is what makes the
result unique. The note states this correctly ("P1 es el caso más fuerte") and labels P1 a physical
argument. It is the weakest named link, and next step 1 of the note is the right one.

**C4. P1's physical reading vs its formula.** P1 is stated as "E_g = −1/N, so the first twisted mode,
of weight 1/N, is massless". The first oscillator in the g sector has weight 1/(longest cycle), which
equals 1/N only if an N-cycle is present. For example, a shape built from 2- and 3-cycles has order 6
but no 1/6 mode. In every survivor the longest cycle equals N (checked by the script), so the
conclusions are unaffected. Strictly, the formula E_g = −1/N and the reading "massless first mode" are
different conditions.

**C5. Hidden assumptions on the left side.** (i) A3 + A2 treat the left c = 24 as 24 free bosons, with
the D − 2 noncompact spacetime bosons among them. This is effectively a 26-dimensional bosonic parent
on the left, even though there is no 10-dimensional parent. It is a genuine geometric input of the
"intrinsic" line and should be listed as such. (ii) Nobody checks that a 22-dimensional compact
lattice with the 2²3²6² symmetry exists, and that it glues to the right side into a modular-invariant
asymmetric orbifold (level matching beyond E_g, twisted-sector degeneracies). 6A exists as an M₂₄ class
of the Leech lattice. That is evidence but not a construction. (iii) The R123 statement "D = 6 Gepner
products die because D_L = D_R" is an argument conditional on the whole left chain (P1, F, A3, 2·3),
not a computation. The note's wording ("caen por el lado izquierdo") is fine, but it is not
"checked by code".

**C6. Scope of R123 (stated in the note, confirmed).** Only A-type invariants and diagonal phase
characters are covered: no D/E invariants, no permutation or non-abelian symmetries. The Z₆ label set
{χ : (k + 2)χ ≡ 0 mod 6} is the full set of diagonal Z₆ phase gradings that leave the potential
invariant, so within that scope the counts are complete.

**Labels "checked by code" that are really arguments:** the parity lemma (it is a proof, so this is a
better status than claimed), "D = 6 Gepner fail via D_L = D_R" (argument), and "the right-side trio
*is* the left T-matrix trio" (heuristic, labelled correctly).

## Comparison with the repository code (read only after my results were final)

I compared my results with `tests/test_intrinsic_core.py` and the docstrings and definitions of
`src/strings4d/intrinsic_core.py`. My independent definitions of L
(m₁ ≥ 1 and m₁ divides every multiplicity) and P1 (E_g = −1/ord g) coincide with `lorentz_blocks`
and `first_level_massless`. Every count asserted in the tests agrees with my output: 7 P1 shapes,
81 L shapes, the 4 L + P1 shapes, the unique 6A, the power chain, the first modes, and the Gepner
graded list.

Coverage differences, none of which is an error:

- The repo checks the strong channel only on the products that pass the weak channel ("graded"),
  and at D = 4 only without conjugates, in a slow test. My scan covers **all** 3 + 17 + 168 products
  and all Z₆ characters, with conjugates, so it closes the D = 4 case that the note left at
  "without conjugates".
- The repo's "lemma" test only asserts 1/(2(k + 2)) ≤ 1/8 for even k + 2. That is the arithmetic of
  one step, not the lemma. The lemma's proof is the argument above.
- The repo's "each condition alone" test uses P1 on **all powers** (6 shapes; it drops 1²2⁷4²),
  while the note's text uses P1 on g only (7 shapes). Both numbers are right for their condition,
  but the note should say which one it means.
- The R120 right-frame test scans D ≥ 3 and so does not list D = 2. The note includes D = 2
  (c_R = 12). They are consistent.

## Overall

All finite claims of R120–R123 were reproduced independently and exactly. R121 is stronger than
claimed: it holds for all orders, not only 2^a3^b. R122's uniqueness needs the 2·3 restriction (or L),
which should be said next to the "L is not needed" sentence. The R124 chain is logically valid. Its
real content is "the 1/6–1/3 channel (C) plus P1, F, A2, A3 and 2·3 force D = 4". P1 and the
free-boson left side (C5) are the assumptions that carry the weight. Confidence: high in the numbers;
moderate in the physical weight of the chain, which rests on P1.
