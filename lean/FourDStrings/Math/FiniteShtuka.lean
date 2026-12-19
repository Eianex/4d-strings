import FourDStrings.Math.NonsingularMinor
import FourDStrings.Math.SquareTheorem

/-!
# The finite-dimensional штука: price = index of a reduction, budget = a box (Siegel/Minkowski)

Math branch, part 10 of the one-definition notes (`notes/math/one-definition-part10.md`,
issue #191).

Part 9 found that Alpöge's `EffectiveSubspace` (Schmidt's subspace theorem in an effective
one-hyperplane form) never touches the absolute model. Its core is a finite-dimensional
before/after inequality:

* **before**: the integer lattice `ℤⁿ`;
* **after**: its reductions modulo prime powers `p_j ^ a_j` (along integer linear forms `L_j`);
* **price**: the index of the kernel, at most `Π_j p_j ^ a_j`, i.e. `Σ_j a_j log p_j` in logs;
* **budget**: a box `{|x_i| ≤ B}` with `(B + 1) ^ n` points (the pigeonhole form of Minkowski's
  bound, as in Siegel's lemma).

When the budget beats the price, the kernel has a nonzero short vector. We prove:

| theorem | statement |
|---|---|
| `exists_short_mem_ker` | `φ : ℤⁿ →+ A`, `A` finite, `#A < (B+1)ⁿ` ⇒ `∃ x ≠ 0, φ x = 0, ‖x‖∞ ≤ B` |
| `index_ker_le` | `[ℤⁿ : ker φ] ≤ #A` |
| `finite_shtuka_mod` | reduction mod `p_j ^ a_j`: index `≤ Π p_j^{a_j}`, `log index ≤ Σ a_j log p_j`, and `Σ a_j log p_j < n log (B+1)` ⇒ short nonzero `x` with `p_j^{a_j} ∣ L_j · x` |
| `finite_shtuka_lattice` | for `A` square with `det A ≠ 0`: `Σ_ℓ log ℓ · corank_ℓ A ≤ log [ℤⁿ : Aℤⁿ] ≤ log Π ‖col‖` (`one_star` + Hadamard), and if `Π ‖col‖ < (B+1)ⁿ` then `Aℤⁿ` has a nonzero vector with `‖·‖∞ ≤ B` |
| `finite_shtuka_rank` | the same for any integer matrix `v` with `r = rank_ℚ v`, through a nonsingular `r × r` minor (`exists_nonsingular_minor_int`): the left side of `star` (`primeSideR`) is bounded by the log-index of the minor's lattice |

So `one_star` / `star_lowrank_rank` and the Siegel–Minkowski budget are two halves of one
inequality: `star`'s left side (rank lost mod ℓ, weighted by log ℓ) is at most the log-index of a
lattice, and a lattice whose log-index is below the box's log-volume has a short vector.

Status: `formal` (no `sorry`).
-/

namespace FourDStrings.Math.FiniteShtuka

open Matrix

variable {n : ℕ}

/-- **Pigeonhole (Siegel's lemma form of Minkowski).** If a homomorphism from `ℤⁿ` to a finite
group has a target smaller than the box `{0, …, B}ⁿ`, its kernel has a nonzero vector of sup-norm
at most `B`. -/
theorem exists_short_mem_ker {B : ℕ} {A : Type*} [AddCommGroup A] [Finite A]
    (φ : (Fin n → ℤ) →+ A) (h : Nat.card A < (B + 1) ^ n) :
    ∃ x : Fin n → ℤ, x ≠ 0 ∧ φ x = 0 ∧ ∀ i, |x i| ≤ B := by
  classical
  have := Fintype.ofFinite A
  let f : (Fin n → Fin (B + 1)) → A := fun c => φ (fun i => ((c i : ℕ) : ℤ))
  have hc : Fintype.card A < Fintype.card (Fin n → Fin (B + 1)) := by
    rw [← Nat.card_eq_fintype_card]; simpa using h
  obtain ⟨c, c', hne, hcc⟩ := Fintype.exists_ne_map_eq_of_card_lt f hc
  refine ⟨fun i => ((c i : ℕ) : ℤ) - ((c' i : ℕ) : ℤ), ?_, ?_, ?_⟩
  · intro h0
    apply hne
    funext i
    have := congrFun h0 i
    simp only [Pi.zero_apply, sub_eq_zero, Nat.cast_inj] at this
    exact Fin.ext this
  · have e : (fun i => ((c i : ℕ) : ℤ) - ((c' i : ℕ) : ℤ)) =
        (fun i => ((c i : ℕ) : ℤ)) - (fun i => ((c' i : ℕ) : ℤ)) := rfl
    rw [e, map_sub]
    exact sub_eq_zero.mpr hcc
  · intro i
    have h1 := (c i).isLt
    have h2 := (c' i).isLt
    dsimp only
    rw [abs_le]
    constructor <;> omega

/-- **Price of a reduction**: the kernel of a map to a finite group has index at most the size of
the group. -/
theorem index_ker_le {M A : Type*} [AddCommGroup M] [AddCommGroup A] [Finite A] (φ : M →+ A) :
    φ.ker.index ≤ Nat.card A := by
  rw [AddSubgroup.index_ker]
  exact Nat.card_le_card_of_injective (fun x => (x : A)) Subtype.val_injective

theorem index_ker_pos {M A : Type*} [AddCommGroup M] [AddCommGroup A] [Finite A] (φ : M →+ A) :
    0 < φ.ker.index := by
  rw [AddSubgroup.index_ker]
  exact Nat.card_pos

/-! ### Reduction modulo prime powers -/

/-- Reduction of `ℤⁿ` along the integer forms `L j` modulo `q j`. -/
def reduction {k : ℕ} (L : Fin k → Fin n → ℤ) (q : Fin k → ℕ) :
    (Fin n → ℤ) →+ ((j : Fin k) → ZMod (q j)) where
  toFun x j := ((L j ⬝ᵥ x : ℤ) : ZMod (q j))
  map_zero' := by funext j; simp
  map_add' x y := by funext j; simp [dotProduct_add]

theorem mem_ker_reduction {k : ℕ} (L : Fin k → Fin n → ℤ) (q : Fin k → ℕ) (x : Fin n → ℤ) :
    x ∈ (reduction L q).ker ↔ ∀ j, (q j : ℤ) ∣ L j ⬝ᵥ x := by
  simp only [AddMonoidHom.mem_ker, reduction, AddMonoidHom.coe_mk, ZeroHom.coe_mk, funext_iff,
    Pi.zero_apply, ZMod.intCast_zmod_eq_zero_iff_dvd]

theorem card_reduction_target {k : ℕ} (q : Fin k → ℕ) [∀ j, NeZero (q j)] :
    Nat.card ((j : Fin k) → ZMod (q j)) = ∏ j, q j := by
  rw [Nat.card_pi]
  exact Finset.prod_congr rfl fun j _ => Nat.card_zmod (q j)

/-- `log Π p_j^{a_j} = Σ a_j log p_j`. -/
theorem log_prod_pow {k : ℕ} (p a : Fin k → ℕ) (hp : ∀ j, (p j).Prime) :
    Real.log ((∏ j, p j ^ a j : ℕ) : ℝ) = ∑ j, (a j : ℝ) * Real.log (p j) := by
  push_cast
  rw [Real.log_prod]
  · exact Finset.sum_congr rfl fun j _ => by rw [Real.log_pow]
  · intro j _
    exact pow_ne_zero _ (Nat.cast_ne_zero.mpr (hp j).ne_zero)

/-- **The finite-dimensional штука, reduction form** (the shape of `EffectiveSubspace`'s
`w197365` + Minkowski). Reduce `ℤⁿ` along integer forms `L_j` modulo prime powers `p_j ^ a_j`.

* price: the kernel has index `≤ Π p_j^{a_j}`, i.e. `log index ≤ Σ a_j log p_j`;
* budget: if `Σ a_j log p_j < n log (B + 1)`, the kernel contains `x ≠ 0` with `|x_i| ≤ B`. -/
theorem finite_shtuka_mod {k : ℕ} (L : Fin k → Fin n → ℤ) (p a : Fin k → ℕ)
    (hp : ∀ j, (p j).Prime) (B : ℕ) :
    (reduction L (fun j => p j ^ a j)).ker.index ≤ ∏ j, p j ^ a j ∧
      Real.log ((reduction L (fun j => p j ^ a j)).ker.index : ℝ) ≤
        ∑ j, (a j : ℝ) * Real.log (p j) ∧
      (∑ j, (a j : ℝ) * Real.log (p j) < n * Real.log (B + 1) →
        ∃ x : Fin n → ℤ, x ≠ 0 ∧ (∀ j, ((p j ^ a j : ℕ) : ℤ) ∣ L j ⬝ᵥ x) ∧ ∀ i, |x i| ≤ B) := by
  have : ∀ j, NeZero (p j ^ a j) := fun j => ⟨pow_ne_zero _ (hp j).ne_zero⟩
  set φ := reduction L (fun j => p j ^ a j)
  have hcard := card_reduction_target (fun j => p j ^ a j)
  have hidx : φ.ker.index ≤ ∏ j, p j ^ a j := hcard ▸ index_ker_le φ
  have hpos : (0 : ℝ) < φ.ker.index := by exact_mod_cast index_ker_pos φ
  refine ⟨hidx, ?_, fun hB => ?_⟩
  · rw [← log_prod_pow p a hp]
    exact Real.log_le_log hpos (by exact_mod_cast hidx)
  · have hlt : ((∏ j, p j ^ a j : ℕ) : ℝ) < ((B + 1) ^ n : ℕ) := by
      have hprod : (0 : ℝ) < ((∏ j, p j ^ a j : ℕ) : ℝ) := by
        exact_mod_cast Nat.pos_of_ne_zero (Finset.prod_ne_zero_iff.mpr fun j _ =>
          pow_ne_zero _ (hp j).ne_zero)
      rw [← Real.log_lt_log_iff hprod (by positivity), log_prod_pow p a hp]
      push_cast
      rw [Real.log_pow]
      exact hB
    obtain ⟨x, hx0, hx, hxB⟩ := exists_short_mem_ker φ (by rw [hcard]; exact_mod_cast hlt)
    exact ⟨x, hx0, (mem_ker_reduction L _ x).mp hx, hxB⟩

/-! ### The lattice `Aℤⁿ`: `one_star` is its price, Hadamard its budget -/

/-- **The finite-dimensional штука, lattice form.** For a square integer matrix `A` with
`det A ≠ 0`:

* `Σ_ℓ log ℓ · (n − rank_{𝔽ℓ} A) ≤ log [ℤⁿ : Aℤⁿ]` (the left side of `one_star` is a log-index);
* `log [ℤⁿ : Aℤⁿ] ≤ log Π_j ‖A_{·j}‖₂` (Hadamard);
* if `Π_j ‖A_{·j}‖₂ < (B + 1)ⁿ`, then `Aℤⁿ` contains a nonzero vector with `‖·‖∞ ≤ B`. -/
theorem finite_shtuka_lattice (A : Matrix (Fin n) (Fin n) ℤ) (hA : A.det ≠ 0) (B : ℕ) :
    (∑ p ∈ A.det.natAbs.primeFactors, Real.log p * (OneStar.corank A p : ℝ)) ≤
        Real.log ((LinearMap.range A.mulVecLin).toAddSubgroup.index : ℝ) ∧
      Real.log ((LinearMap.range A.mulVecLin).toAddSubgroup.index : ℝ) ≤
        Real.log (∏ j, Real.sqrt (∑ i, ((A i j : ℤ) : ℝ) ^ 2)) ∧
      ((∏ j, Real.sqrt (∑ i, ((A i j : ℤ) : ℝ) ^ 2)) < ((B + 1 : ℕ) : ℝ) ^ n →
        ∃ y : Fin n → ℤ, A *ᵥ y ≠ 0 ∧ ∀ i, |(A *ᵥ y) i| ≤ B) := by
  set H := (LinearMap.range A.mulVecLin).toAddSubgroup
  have hidx : H.index = A.det.natAbs := SquareTheorem.index_range_mulVec A hA
  have hlog : Real.log (H.index : ℝ) = Real.log |(A.det : ℝ)| := by
    rw [hidx, Nat.cast_natAbs, Int.cast_abs]
  obtain ⟨h1, h2, _, h4, _⟩ := OneStar.one_star A hA
  refine ⟨hlog ▸ h2 ▸ h1, hlog ▸ h4, fun hB => ?_⟩
  -- the quotient `ℤⁿ / Aℤⁿ` is finite of order `|det A|`
  have hcardQ : Nat.card ((Fin n → ℤ) ⧸ H) = A.det.natAbs := hidx
  have : Finite ((Fin n → ℤ) ⧸ H) :=
    Nat.finite_of_card_ne_zero (by rw [hcardQ]; exact Int.natAbs_ne_zero.mpr hA)
  have hpos : (0 : ℝ) < |(A.det : ℝ)| := abs_pos.mpr (Int.cast_ne_zero.mpr hA)
  have hlt : A.det.natAbs < (B + 1) ^ n := by
    have hdet : |(A.det : ℝ)| < ((B + 1 : ℕ) : ℝ) ^ n := by
      have hR : ((A.map (Int.cast : ℤ → ℝ)).det) = (A.det : ℝ) := by
        have := (Int.castRingHom ℝ).map_det A
        simpa using this.symm
      have hh := OneStar.hadamard (A.map (Int.cast : ℤ → ℝ))
      rw [hR] at hh
      simp only [Matrix.map_apply] at hh
      exact lt_of_le_of_lt hh hB
    have : ((A.det.natAbs : ℕ) : ℝ) < ((B + 1) ^ n : ℕ) := by
      rw [Nat.cast_natAbs, Int.cast_abs]; push_cast at hdet ⊢; exact hdet
    exact_mod_cast this
  obtain ⟨x, hx0, hx, hxB⟩ :=
    exists_short_mem_ker (QuotientAddGroup.mk' H) (by rw [hcardQ]; exact hlt)
  rw [QuotientAddGroup.mk'_apply, QuotientAddGroup.eq_zero_iff] at hx
  obtain ⟨y, rfl⟩ := hx
  exact ⟨y, hx0, hxB⟩

/-! ### Any rank: `star`'s left side is a log-index -/

/-- **The finite-dimensional штука for an integer matrix of any rank.** With `r = rank_ℚ v` there
is a nonsingular `r × r` minor `M = v_{f,e}` such that

* `Σ_{ℓ ∈ P} log ℓ · (r − rank_{𝔽ℓ} v) ≤ log [ℤʳ : Mℤʳ]` (the left side of `star_lowrank_rank`
  is a log-index: the price);
* `log [ℤʳ : Mℤʳ] ≤ log Π_j ‖M_{·j}‖₂` (Hadamard: the budget);
* if `Π_j ‖M_{·j}‖₂ < (B + 1)ʳ`, the lattice `Mℤʳ` has a nonzero vector with `‖·‖∞ ≤ B`. -/
theorem finite_shtuka_rank {ρ κ : ℕ} (v : Matrix (Fin ρ) (Fin κ) ℤ) (P : Finset ℕ)
    (hP : ∀ p ∈ P, p.Prime) (B : ℕ) :
    ∃ (f : Fin (v.map (Int.castRingHom ℚ)).rank ↪ Fin ρ)
      (e : Fin (v.map (Int.castRingHom ℚ)).rank ↪ Fin κ),
      (v.submatrix f e).det ≠ 0 ∧
      LowRankStar.primeSideR v (v.map (Int.castRingHom ℚ)).rank P ≤
        Real.log ((LinearMap.range (v.submatrix f e).mulVecLin).toAddSubgroup.index : ℝ) ∧
      Real.log ((LinearMap.range (v.submatrix f e).mulVecLin).toAddSubgroup.index : ℝ) ≤
        Real.log (∏ j, Real.sqrt (∑ i, ((v (f i) (e j) : ℤ) : ℝ) ^ 2)) ∧
      ((∏ j, Real.sqrt (∑ i, ((v (f i) (e j) : ℤ) : ℝ) ^ 2)) <
          ((B + 1 : ℕ) : ℝ) ^ (v.map (Int.castRingHom ℚ)).rank →
        ∃ y, (v.submatrix f e) *ᵥ y ≠ 0 ∧ ∀ i, |((v.submatrix f e) *ᵥ y) i| ≤ B) := by
  obtain ⟨f, e, he⟩ := NonsingularMinor.exists_nonsingular_minor_int v
  obtain ⟨h1, h2, h3⟩ := finite_shtuka_lattice (v.submatrix f e) he B
  exact ⟨f, e, he, (LowRankStar.primeSideR_le_minor v f e he P hP).trans h1, h2, h3⟩

end FourDStrings.Math.FiniteShtuka
