# core-review40, step 1: own derivation of Lemma 1 and of Lemma 2, steps B, D, E, G

Written before opening the proofs of these steps. **Not fully blind:** same model as the author; to find
where each statement ends I printed the first 160 characters of every step, and step A whole; and I had
read the summaries in the plan up to part 348. Status: *by hand, physicist's rigour*.
Text used: core-final @ 2e89b202, sections 0, 1, 5 and the statements.

## Lemma 1
1. By row 4 all αⁱₙ, ᾱⁱₙ act on every string; by row 3 each lowers or raises the energy by n. There are
   finitely many strings below each mass, so lowering ends: every vector comes from vectors killed by all
   αₙ, ᾱₙ, n > 0. With [αₘ, α₋ₘ] = m and positive norms (5): space = Fock ⊗ 𝓗, unique, in each sector.
2. Discards commute with each α, so (Schur on the Fock factor) they act on 𝓗 alone. Take 𝓗 after them.
3. One discard does **not** commute with α and must be named apart: the ring has no marked origin (1, and
   "no mark" in 12), so P = 0. For χ in 𝓗 with mismatch Δ, a state of oscillator levels (N, N̄) ⊗ χ
   survives iff N − N̄ + Δ = 0. The momentum enters both sides alike, because X is single-valued (no winding).
   A solution with N, N̄ ≥ 0 exists iff Δ is an integer; then N or N̄ is free. ∎
   *Uses d ≥ 1 only. Sentence to have in sight: "level matching is not one of the discards of row 4".*

## Lemma 2, B: the state on the line
Given from A: one algebra 𝒜(I) for all rings longer than I, on which motion inside the cone and stretch act.
1. ω₁ = lowest state of one string on the ring of length 1 (exists: finitely many below each energy), of
   definite P. ω_ℓ := ω₁ carried by the stretch to length ℓ. Energies go as 1/ℓ: E_ℓ = E₁/ℓ, P_ℓ = P₁/ℓ.
   *Uses that the stretch between whole rings is, on a piece, the one made by the local density (11).*
2. (S′), upper half: for each fixed polynomial A, |ω_ℓ(A)| ≤ ω_ℓ(A*A)^½ ≤ C_A for large ℓ. The group of
   stretches (R₊, ×) is abelian, hence amenable **as a discrete group**: take ω(A) = invariant mean over
   ℓ → ∞ of ω_ℓ(A). No subsequence, and no continuity, is needed. ω is positive, normalised, and invariant
   under stretch. A subsequence alone would not give the last.
3. ω_ℓ is invariant under H and P, so ω is, under motion of A inside larger pieces. GNS: space, |0⟩,
   unitary motions. They are continuous: ‖[H, A]|0⟩‖² = ω([H, A]*[H, A]) < ∞, for [H, A] is again local.
4. ω_ℓ(A*[H ∓ P, A]) = ω_ℓ(A*((H − E_ℓ) ∓ (P − P_ℓ))A) ≥ −(const/ℓ) ω_ℓ(A*A), by 11. In the mean: H ≥ |P| on the line.
5. (S′), lower half: A ≠ 0 in 𝒜(I) gives ω_ℓ(A*A) ≥ c_A > 0, so ω(A*A) ≥ c_A. **|0⟩ is separating for
   𝒜(I)**: what kills |0⟩ is zero, on the line and, with A, on every ring.
6. ω(h) = lim E_ℓ/ℓ = 0: no constant hides in h. ∎
   *|0⟩ is not claimed unique: ω may be a mixture. So "invariant vector" must never be read as "multiple of |0⟩".*

## Lemma 2, D: weights
1. K local, δK = wK. The measure ρ of K|0⟩ in (H, P) is finite on bounded sets (K smeared acts on |0⟩).
   Stretch invariance: ρ(H < E) = E^(2 Re w) ρ(H < 1).
2. Re w < 0: ρ(H < E) cannot grow as E → 0. So ρ = 0, K|0⟩ = 0, K = 0 by B5.
3. Re w = 0: ρ sits at H = 0, so at P = 0. ∂K|0⟩ = 0, ∂K = 0 by B5. K has the same value everywhere: move it
   out of any point; it commutes with 𝒜(I) and lies in it. **By (J) it is a number** (B alone does not give it).
   A number does not stretch: w = 0.
4. Two weights: the same with (p₊, p₋) ≥ 0 and the two stretches gives h, b ≥ 0, and b = 0 ⇒ p₋ = 0 ⇒ ∂₋K = 0:
   K lives on one side. *Needs the two stretches apart, that is F.*
   *Only Re w is fixed. With a current J, D − λ∫J is as good a stretch as D, and charged fields then get w − iλq.*

## Lemma 2, E: Virasoro
T hermitian, local, weight 2, function of x = σ − t; ∫T makes ½(∂_σ − ∂_t) up to sign on T.
1. [T(x), T(y)] = 0 for x ≠ y. So it is Σ δ⁽ˡ⁾(x − y) O_l(y), finite in each matrix element, with
   O_l = ∫(x − y)ˡ[T(x), T(y)] dx up to a factor: a local field of 𝒜, weight 3 − l. By D, O_l = 0 for l > 3.
2. O₃ has weight 0: a number (J). Antisymmetry: 2δ″O₂ + … = 0, so O₂ = 0, and O₀ is ½∂O₁ up to sign.
3. ∫dx gives O₀ ∝ ∂T, so O₁ = 2T + number; the number has weight 2, so it is 0.
4. ⟨T(x)T(y)⟩ has measure ∝ c p³dp: c ≥ 0; c = 0 ⇒ T|0⟩ = 0 ⇒ T = 0. Same c on all strings of our world, by A. ∎
5. **T is not unique.** If the side has a current J of level k, T_λ = T + λ∂J (λ real) is hermitian, local, of
   weight 2, with the same ∫T; it closes with c_λ = c + 12λ²k. All of A to E hold for it. So the lemma gives
   *a* number c for *a* chosen density of the stretch, not *the* number of the side. What tells λ = 0: the
   special stretch ∫x²T kills |0⟩ (T falls as x⁻⁴ next to local fields; ∂J only as x⁻³), or J has no
   δ″ with T. Whoever uses "c" later (c = 24a, 2a + k + κ = 2) must say which T, or be stable under λ.
   Check: modes Lₙ + iλnJₙ; then [Lₙ, J₋ₙ] gains iλk n². An equation that leaves out that n² term is not stable.
   **To look for in the proofs of L2 F ("kills |0⟩") and L7.**

## Lemma 2, G: back to the ring
1. The identities of E, smeared in x and y inside I, say that a polynomial of 𝒜(I) kills |0⟩; by B5 and A it is
   zero in every string of our world, on every ring longer than I.
2. Cover the ring with pieces; for far points the commutator vanishes by the cone. So the identity holds on the ring.
   T is a function of σ − t there too, and periodic (densities have no half turns).
3. ℓ = 2π, Lₙ = ∫e^{inσ}T: [Lₘ, Lₙ] = (m − n)L_{m+n} + (c/12)m³δ. L₀ → L₀ + c/24 gives m³ − m. L†ₙ = L₋ₙ. ∎
4. *By-product:* H = ∫h with nothing added (11) and ω(h) = 0 fix the constant: the energy of the ring is
   L₀ + L̄₀ − (c + c̄)/24 with L₀ in the m³ − m form. c and the constant move together under λ.

## What my derivation uses beyond the brackets of the statement
(J) in D and E, not only in A. The lower half of (S′) in D, E and G. The invariant mean in B. T chosen, in E.
