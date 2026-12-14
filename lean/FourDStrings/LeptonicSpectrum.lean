import Mathlib

/-!
# Anomaly arithmetic of the protected SU(2)₆ × U(1) vacuum

Author: opus-5.5-high (2026-12-08). Note: `notes/z6ii-flat-directions.md` (R7, R8).
Code: `src/strings4d/z6ii_flat.py`, test `test_12_state_chiral_directions_are_r_protected`.

The computer finds (numerically, exact) the net chiral content
`24 (2, -1/2) + 21 (1, 1) + 3 (3, 1) + 3 (1, -2)` of SU(2) × U(1)_Y (Y = -3/2 Q_B), and the full
left-handed content 36 doublets + 6 triplets before the vevs. This file proves the arithmetic
that the note uses: every perturbative anomaly of the net content cancels, the number of doublets
is even (no Witten anomaly), electric charges `T₃ + Y` are integers, and the one-loop N = 1
coefficient of SU(2) is negative (infrared free). Dynkin indices: `T(2) = 1/2`, `T(3) = 2`.
-/

namespace FourDStrings.LeptonicSpectrum

/-- SU(2)² U(1)_Y: Σ mult · T(R) · Y. -/
theorem su2_su2_u1 : (24 : ℚ) * (1 / 2) * (-1 / 2) + 3 * 2 * 1 = 0 := by norm_num

/-- U(1)_Y³: Σ mult · dim(R) · Y³. -/
theorem u1_cubed :
    (24 : ℚ) * 2 * (-1 / 2) ^ 3 + 21 * 1 * 1 ^ 3 + 3 * 3 * 1 ^ 3 + 3 * 1 * (-2) ^ 3 = 0 := by
  norm_num

/-- Mixed gravitational: Σ mult · dim(R) · Y. -/
theorem grav_u1 : (24 : ℚ) * 2 * (-1 / 2) + 21 * 1 + 3 * 3 * 1 + 3 * 1 * (-2) = 0 := by norm_num

/-- Witten's global SU(2) anomaly: the number of doublets is even. -/
theorem witten : Even (24 : ℕ) := ⟨12, rfl⟩

/-- Electric charges Q = T₃ + Y of every state are integers. -/
theorem integer_charges :
    ∀ q ∈ ({1 / 2 + (-1 / 2), -1 / 2 + (-1 / 2), (1 : ℚ), 1 + 1, 0 + 1, -1 + 1, -2} : Set ℚ),
      ∃ n : ℤ, q = n := by
  intro q hq
  simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hq
  rcases hq with h | h | h | h | h | h | h <;> subst h
  · exact ⟨0, by norm_num⟩
  · exact ⟨-1, by norm_num⟩
  · exact ⟨1, by norm_num⟩
  · exact ⟨2, by norm_num⟩
  · exact ⟨1, by norm_num⟩
  · exact ⟨0, by norm_num⟩
  · exact ⟨-2, by norm_num⟩

/-- One-loop N = 1 coefficient b = 3 T(adj) - Σ T(R) with 36 doublets and 6 triplets. -/
theorem su2_ir_free : (3 : ℚ) * 2 - (36 * (1 / 2) + 6 * 2) = -24 := by norm_num

end FourDStrings.LeptonicSpectrum
