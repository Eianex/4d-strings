module

public import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Linarith

@[expose] public section

namespace FourDStrings

/-- After multiplying the primitive compact metric by eight, every
nonzero integral period has squared length at least one. -/
theorem niemeier_primitive_period_minimum (a b : ℤ)
    (h : a ≠ 0 ∨ b ≠ 0) : 1 ≤ a^2 - a*b + b^2 := by
  have positive : 0 < a^2 + b^2 := by
    rcases h with ha | hb
    · nlinarith [mul_self_pos.mpr ha, sq_nonneg b]
    · nlinarith [mul_self_pos.mpr hb, sq_nonneg a]
  have bound : 0 < a^2 - a*b + b^2 := by
    nlinarith [sq_nonneg (a - b)]
  omega

/-- The diagonal pairing of opposite-period momentum residues is
nontrivial on every nonzero class of the primitive lattice modulo two. -/
theorem niemeier_opposite_period_parity :
    ∀ a b : ZMod 2, a^2 + a*b + b^2 = (if a = 0 ∧ b = 0 then 0 else 1) := by
  decide

end FourDStrings
