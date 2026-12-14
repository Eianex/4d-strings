import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Push
import Mathlib.Tactic.Ring

/-! The sign space of the original rotating Cartan with one colour block removed. -/

namespace FourDStrings

/-- A norm-one candidate for the rational sign form cannot have primitive
integer coordinates after clearing denominators. -/
theorem colourCusp_sign_form_divisible_by_three (a b c t : ℤ)
    (h : 6 * a^2 + 6 * b^2 + 2 * c^2 = t^2) :
    3 ∣ a ∧ 3 ∣ b ∧ 3 ∣ c ∧ 3 ∣ t := by
  have signResidues : ∀ x y : ZMod 3, 2 * x^2 = y^2 → x = 0 ∧ y = 0 := by decide
  have sumResidues : ∀ x y : ZMod 3, 2 * x^2 + 2 * y^2 = 0 → x = 0 ∧ y = 0 := by decide
  have reduced := congrArg (fun z : ℤ => (z : ZMod 3)) h
  push_cast at reduced
  have six : (6 : ZMod 3) = 0 := by decide
  have reduced₁ : 2 * (c : ZMod 3)^2 = (t : ZMod 3)^2 := by
    simpa only [six, zero_mul, zero_add] using reduced
  obtain ⟨hc, ht⟩ := signResidues _ _ reduced₁
  obtain ⟨c', rfl⟩ := (ZMod.intCast_zmod_eq_zero_iff_dvd c 3).mp hc
  obtain ⟨t', rfl⟩ := (ZMod.intCast_zmod_eq_zero_iff_dvd t 3).mp ht
  have divided : 2 * a^2 + 2 * b^2 + 6 * c'^2 = 3 * t'^2 := by
    apply mul_left_cancel₀ (by decide : (3 : ℤ) ≠ 0)
    calc
      3 * (2 * a^2 + 2 * b^2 + 6 * c'^2) = 6 * a^2 + 6 * b^2 + 2 * (3 * c')^2 := by ring
      _ = (3 * t')^2 := h
      _ = 3 * (3 * t'^2) := by ring
  have reduced' := congrArg (fun z : ℤ => (z : ZMod 3)) divided
  push_cast at reduced'
  have three : (3 : ZMod 3) = 0 := by decide
  have reduced₂ : 2 * (a : ZMod 3)^2 + 2 * (b : ZMod 3)^2 = 0 := by
    simpa only [six, three, zero_mul, add_zero] using reduced'
  obtain ⟨ha, hb⟩ := sumResidues _ _ reduced₂
  exact ⟨(ZMod.intCast_zmod_eq_zero_iff_dvd a 3).mp ha,
    (ZMod.intCast_zmod_eq_zero_iff_dvd b 3).mp hb, ⟨c', rfl⟩, ⟨t', rfl⟩⟩

/-- Clearing a putative Eisenstein norm of one half forces every integer
coordinate to be even. A rational primitive sixth-order plane of norm
one therefore cannot fit in a single doubled left plane. -/
theorem colourCusp_eisenstein_half_divisible_by_two (a b t : ℤ)
    (h : 2 * (a^2 + a * b + b^2) = t^2) : 2 ∣ a ∧ 2 ∣ b ∧ 2 ∣ t := by
  have square : ∀ x : ZMod 2, x^2 = 0 → x = 0 := by decide
  have norm : ∀ x y : ZMod 2, x^2 + x * y + y^2 = 0 → x = 0 ∧ y = 0 := by decide
  have two : (2 : ZMod 2) = 0 := by decide
  have reduced := congrArg (fun z : ℤ => (z : ZMod 2)) h.symm
  push_cast at reduced
  have ht : (t : ZMod 2) = 0 := square _ (by simpa only [two, zero_mul] using reduced)
  obtain ⟨t', rfl⟩ := (ZMod.intCast_zmod_eq_zero_iff_dvd t 2).mp ht
  have divided : a^2 + a * b + b^2 = 2 * t'^2 := by
    apply mul_left_cancel₀ (by decide : (2 : ℤ) ≠ 0)
    calc
      2 * (a^2 + a * b + b^2) = (2 * t')^2 := h
      _ = 2 * (2 * t'^2) := by ring
  have reduced' := congrArg (fun z : ℤ => (z : ZMod 2)) divided
  push_cast at reduced'
  obtain ⟨ha, hb⟩ := norm _ _ (by simpa only [two, zero_mul] using reduced')
  exact ⟨(ZMod.intCast_zmod_eq_zero_iff_dvd a 2).mp ha,
    (ZMod.intCast_zmod_eq_zero_iff_dvd b 2).mp hb, ⟨t', rfl⟩⟩

end FourDStrings
