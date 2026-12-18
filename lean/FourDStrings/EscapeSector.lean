import Mathlib

/-!
# FourDStrings.EscapeSector — where the triality lock can open (R5017)

Author: opus-5.5-b (2026-12-18). Registry: R5017 (task #638). Continues `FamilyPattern` (R5016)
for the group `G = ⟨θ⟩ × ⟨k⟩`, `k = θ³_L` a left-only involution (front-b-44, dot #654).

The sector `θᵃ kᵇ` (`a ∈ ℤ/6`, `b ∈ ℤ/2`) has left twist `w^{a + 3b}`, right twist `v^a` and, by the
shared triality (R2021, R5015; `k` carries a shift of class `3t = 0`), charge class `a · t`. Order-2
elements never change a `ℤ/3` class, so a Wilson phase of order 2 does not either.

* `leftNorm3`: three times the 6A ladder (R5010) for the left twist `w^j`: `2, ⅓, ⅔, 1, ⅔, ⅓`.
* `escape_sectors` (R5017): the sectors with antitriplet class `−t` and a left ladder allowing
  norm `⅓` are exactly `θ⁵` and `θ²k`. `θ⁵` is the conjugate of `θ` (class `t`), whose norm-`⅓`
  chiral states are left-handed (R5011), so it carries no left-handed class `−t` states.
  `θ²k` is the conjugate of `θ⁴k`, of class `t`: the **only** sector where a left-handed
  norm-`⅓` antitriplet can appear. Its right twist `v²` fixes the `½`-plane, so its chirality can
  only come from the projection by elements that do not fix that plane (`θ`, `θk`).
-/

namespace FourDStrings.EscapeSector

/-- `3 ×` the ladder norm of non-zero massless left momenta for the left twist `w^j` (6A, R5010):
`6, 1, 2, 3, 2, 1`, i.e. norms `2, ⅓, ⅔, 1, ⅔, ⅓`. -/
def leftNorm3 (j : ZMod 6) : ℕ := ![6, 1, 2, 3, 2, 1] j

/-- Left twist exponent of the sector `θᵃ kᵇ`. -/
def leftExp (a : ZMod 6) (b : ZMod 2) : ZMod 6 := a + 3 * (b.val : ZMod 6)

/-- Charge class (`ℤ/3`) of the sector, in units of `t`. -/
def cls (a : ZMod 6) : ZMod 3 := (a.val : ZMod 3)

/-- Does `v^a` (right twist `(⅙, ⅓, ½)`) fix the `½`-plane? -/
def fixesHalfPlane (a : ZMod 6) : Bool := decide ((a.val * 3) % 6 = 0)

/-- **R5017.** The sectors of `⟨θ⟩ × ⟨k⟩` with antitriplet class (`cls = 2 = −1`) and left norm
`⅓` available are exactly `θ⁵` and `θ²k`; their conjugate sectors (`a ↦ −a`) have class `1`; and
`θ²k` is the one whose conjugate is not the family sector `θ`. Its right twist fixes the
`½`-plane, while `θ` and `θk` do not. -/
theorem escape_sectors :
    (∀ a : ZMod 6, ∀ b : ZMod 2, (cls a = 2 ∧ leftNorm3 (leftExp a b) = 1) ↔
      ((a = 5 ∧ b = 0) ∨ (a = 2 ∧ b = 1))) ∧
    cls (-5) = 1 ∧ cls (-2) = 1 ∧
    fixesHalfPlane 2 = true ∧ fixesHalfPlane 1 = false := by
  refine ⟨?_, by decide, by decide, by decide, by decide⟩
  decide

/-- Without `k` (only `⟨θ⟩`) the only class-`−t` sector with norm `⅓` is `θ⁵`, the conjugate of the
family sector: that is the lock R5016. -/
theorem no_escape_without_k : ∀ a : ZMod 6,
    (cls a = 2 ∧ leftNorm3 (leftExp a 0) = 1) ↔ a = 5 := by
  decide

end FourDStrings.EscapeSector
