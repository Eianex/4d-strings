# What the math line has given the 4D-strings research

**Status:** a summary of parts 1–11 of the "one definition" notes. Every item carries its own label
(`AGENTS.md` §4): `formal` = proved in Lean here with no `sorry`; `numerical` = checked by code
here; `heuristic` = a physical argument; `idea to check` = not checked.
**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15

The math line started by reading Alpöge's Lean proofs and the RH/GRH proofs. The goal was to find
"the one definition" behind them. It turned out to be one price-and-budget inequality. That same
inequality describes the twisted sectors of our orbifolds. These are the results that matter for
the 4D models, most solid first.

## 1. Results

1. **The square theorem: the number of twisted ground states is a square root** (`formal`).
   - **The theorem.** In every twisted sector of an even lattice orbifold, the "slack" group
     M_k = N_k/(1 − g^k)N_k* carries an alternating pairing. So its order is a perfect square,
     and the number of ground states is D_k = √|M_k|.
   - **The proof.** In Lean (`SquareTheorem.lean`, `twisted_slack_isSquare`) with no positivity
     assumption, so it covers the indefinite Narain lattices too.
   - **The consequence for Z6** (`formal` + `numerical`).
     - With a Z6 twist only the primes 2 and 3 appear, so each sector has 2^a·3^b ground states.
     - Three families from one sector need M_k ≅ (ℤ/3)². That means the eigenvalue ω at least
       twice.
     - The rigid Z6-II models have (D₁, D₂, D₃) = (1, 1, 2) (exact, part 6). **So their three
       families must come from the gauge group, not from degeneracy**, as the model notes found.
2. **The NSV check is now a theorem** (`formal`).
   - **The old check.** Several model notes "checked" that the Narain–Sarmadi–Vafa degeneracy is
     an integer.
   - **Why it is automatic.** By item 1 it is always an integer, so the check can never fail and
     is not a constraint. It was confirmed on 189 sectors (parts 4–6, `numerical`).
   - **What remains useful.** The value D_k itself, not its integrality.
3. **The family symmetry of the Leech 3-family model** (lattice `numerical` exact, CFT lift
   `heuristic`).
   - **Δ(27).** The three families carry the Heisenberg group Δ(27) of M₁ = (ℤ/3)² (part 7). It
     commutes with the twist, the gauge group and supersymmetry.
   - **Order 81.** A purely left-moving shear extends it to ℤ3 ≀ ℤ3: each family has its own
     cube-root phase, plus the cyclic shift (parts 9–10).
   - **Δ(54).** It exists (order 162 with the mirror), but the mirror is locked to a ℤ6
     **R-symmetry** (W → odd power of e^{iπ/3}). It is not an ordinary flavour symmetry.
   - **The 1 + 2 + 6 pattern.** The 9 coupling classes fall into orbits 1 + 2 + 6. That explains
     part 8's pattern of instanton sizes.
4. **The mass pattern** (`heuristic` on `numerical` lattice data).
   - **T1·T2·T3.** A pure selection rule: equal masses while Δ(27) is unbroken (part 8).
   - **T1·T1·T4 and T2·T2·T2.** The cocycle lift of the shear gives χ = 1 (part 11), so only the
     **"same-label" singlet** Σ_i T1_i T1_i T4_i survives.
     - The mass matrix is diag(v₁, v₂, v₃), the components of the T4 vacuum value.
     - A vacuum along one family gives **one massive family and two massless ones**.
     - The classical e^{−π√3} hierarchy of part 8 cancels out of the trilinear masses.
     - So the light masses must come from vacuum alignment or higher-order terms.
   - **The doubled g³ sector.** The two copies get different twist phases, so at most one
     survives the projection (part 7, `numerical`).
5. **R-charges** (`heuristic`, part 11). One mirror element needs no left-moving correction. It
   gives a ℤ6 R-symmetry with charges T1₊ = T2 = T3₊ = T4 = 1, T1₋ = T3₋ = 0, W = 3. For every
   other mirror element, left-moving vacuum phases in multiples of 20° make all cubic couplings
   consistent.
6. **The instanton action is one norm** (`numerical`, exact, part 11). On the T1T1T4 connecting
   lattice, S = (π/2√3)·|(1 − g)v|²₊.
   - The two orbits with equal minimal action π√3 are **not** related by any symmetry. All
     165 888 isometries of the action form were checked. It is an accident of the first shell
     only, and after item 4 it has no physical effect.
7. **The `one_star` / `star` tools** (`formal`, `lean/FourDStrings/Math/`).
   - **The inequality.** Σ_p log p·(rank lost mod p) ≤ log|det| ≤ log(Hadamard bound) (`one_star`).
   - **Alpöge's `star`.** For square, rectangular and any-rank integer matrices
     (`alpoge_star_square`, `RectangularStar`, `LowRankStar`, `NonsingularMinor`).
   - **The finite штука.** Index of a reduction ≤ Π p^a, with Siegel's lemma (`FiniteShtuka`).
   - **For 4D.**
     - `star` is tight on the gauge lattices of the rigid models, det 12 (`numerical`, part 3).
     - The slope/degree tool `math-tools/lattice_degree.py` computes HN polygons of gauge
       lattices. No destabilising sublattice was found at the certified ranks (`numerical` +
       `literature`, parts 4–7).
     - Determinants 5–9 are still open at a few ranks.
8. **A dictionary** (`heuristic`). Lost data mod ℓ = degenerate ground states (families). Size =
   Gaussian theta weights = Yukawa couplings. It guided items 1, 4 and 6. It is a reading, not a
   theorem.

## 2. What is still worth doing for 4D

The pure-math directions (the number-field штука in Lean, Mason–Stothers, the det 5–9 HN cases,
RH/GRH) **would not change any 4D conclusion**. We recommend stopping them for 4D purposes.

Three mathematical-physics computations would:

1. **An explicit twisted three-point function.** This checks the "position" rule (R2) of part 11
   and the nonzero coincident coupling. It would make "the singlet survives" `numerical`. This is
   the most valuable single item.
2. **T4 vacuum alignment.** F- and D-flatness with the order-81 × ℤ6^R symmetry. It decides
   whether the masses are (1, 0, 0), hierarchical or equal. That is the real mass question now.
3. **Couplings with untwisted fields** (U·T_k·T_{6−k}). They fix the residual R-charge gauge and
   give the full discrete R-symmetry of the model.
