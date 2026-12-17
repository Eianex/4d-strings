import Mathlib

/-!
# FourDStrings.FrontB11 — the family `ℤ₃` as a fixed-point-free affine symmetry

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-11.md` (R1300–R1306).
Python twin: `src/strings4d/front_b11.py`.

Setting (shift frame). `S` is the momentum lattice `L*` (any additive group), `τ` an additive map of
order 3 preserving `S`, `V` the shift and `l = τ V − V` (assumed in `S`). In the `θᵏ` sector the
momenta are `S + kV`, and `τ` acts on them as the affine map `p ↦ τ p + k l`. A fixed momentum exists
iff `k • l = p − τ p` for some `p ∈ S`, i.e. iff the class of `k l` in
`H¹(ℤ₃, S) = ker (1 + τ + τ²) / (1 − τ) S` vanishes.

* `three_smul_coboundary`: `(1 − τ)(1 − τ²) l = 3 l`. So `3 l` is always a coboundary: `τ` always has
  fixed momenta in the sectors with `3 ∣ k` (R1300).
* `free_iff_of_not_dvd`: for `3 ∤ k`, `k l` is a coboundary iff `l` is. So `τ` is free on one sector
  twisted in the ⅓ plane (k = 1, 2, 4, 5) iff it is free on all four (R1300).
* `kostant_third`: on a cycle of length 3 or 6 the Kostant shift `ρ/l` has entries that differ by
  exactly `1/3` at distance `l/3` (twelfths: 4), the residue form of `[l] ≠ 0` (R1301).
-/

namespace FourDStrings.FrontB11

variable {M : Type*} [AddCommGroup M]

/-- `(1 − τ)(1 − τ²)(τV − V) = 3 (τV − V)` when `τ³ = 1`. -/
theorem three_smul_coboundary (τ : M →+ M) (h3 : ∀ x, τ (τ (τ x)) = x) (V : M) :
    ((τ V - V) - τ (τ (τ V - V))) - τ ((τ V - V) - τ (τ (τ V - V))) = (3 : ℤ) • (τ V - V) := by
  simp only [map_sub, h3]
  abel

/-- The coboundary `q = (1 − τ²) l` with `q − τ q = 3 l` lies in any `τ`-stable subgroup containing
`l`. -/
theorem three_smul_mem_image (τ : M →+ M) (h3 : ∀ x, τ (τ (τ x)) = x) (S : AddSubgroup M)
    (hS : ∀ x ∈ S, τ x ∈ S) (V : M) (hl : τ V - V ∈ S) :
    ∃ q ∈ S, q - τ q = (3 : ℤ) • (τ V - V) :=
  ⟨(τ V - V) - τ (τ (τ V - V)), S.sub_mem hl (hS _ (hS _ hl)),
    three_smul_coboundary τ h3 V⟩

/-- For `3 ∤ k`: `k (τV − V)` is a coboundary on `S` iff `τV − V` is. -/
theorem free_iff_of_not_dvd (τ : M →+ M) (h3 : ∀ x, τ (τ (τ x)) = x) (S : AddSubgroup M)
    (hS : ∀ x ∈ S, τ x ∈ S) (V : M) (hl : τ V - V ∈ S) (k : ℤ) (hk : ¬ (3 : ℤ) ∣ k) :
    (∃ p ∈ S, p - τ p = k • (τ V - V)) ↔ (∃ p ∈ S, p - τ p = τ V - V) := by
  obtain ⟨q, hqS, hq⟩ := three_smul_mem_image τ h3 S hS V hl
  constructor
  · rintro ⟨p, hpS, hp⟩
    obtain ⟨m, hm | hm⟩ : ∃ m : ℤ, k = 3 * m + 1 ∨ k = 3 * m + 2 := ⟨k / 3, by omega⟩
    · refine ⟨p - m • q, S.sub_mem hpS (S.zsmul_mem hqS m), ?_⟩
      have : (p - m • q) - τ (p - m • q) = (p - τ p) - m • (q - τ q) := by
        simp only [map_sub, map_zsmul, smul_sub]; abel
      rw [this, hp, hq, hm]; module
    · refine ⟨(m + 1) • q - p, S.sub_mem (S.zsmul_mem hqS _) hpS, ?_⟩
      have : ((m + 1) • q - p) - τ ((m + 1) • q - p) = (m + 1) • (q - τ q) - (p - τ p) := by
        simp only [map_sub, map_zsmul, smul_sub]; abel
      rw [this, hp, hq, hm]; module
  · rintro ⟨p, hpS, hp⟩
    refine ⟨k • p, S.zsmul_mem hpS k, ?_⟩
    rw [map_zsmul, ← smul_sub, hp]

/-- Kostant entries `(l − 1 − 2i)·6/l` (twelfths) on cycles of length 3 and 6: the entries at
distance `l/3` differ by `4` (one third), cyclically up to `12`. -/
theorem kostant_third :
    (∀ i : Fin 3, ((2 - 2 * (i : ℤ)) * 2 - (2 - 2 * (((i : ℕ) + 1) % 3 : ℕ)) * 2) % 12 = 4) ∧
    (∀ i : Fin 6, ((5 - 2 * (i : ℤ)) - (5 - 2 * (((i : ℕ) + 2) % 6 : ℕ))) % 12 = 4) := by
  decide

/-- Arithmetic of R1305 (class-III model of front-a-4): 48 = 3 · 16 states of the ⅙ sector and 54 =
3 · 18 of the ⅓ sector split into free `τ`-orbits; 16 ordered orbit triples carry exactly one
`τ`-orbit (3 terms) of charge-conserving `F F T` couplings: 48 = 16 · 3. -/
theorem class_iii_orbits : 48 = 3 * 16 ∧ 54 = 3 * 18 ∧ 16 * 3 = 48 := by norm_num

end FourDStrings.FrontB11
