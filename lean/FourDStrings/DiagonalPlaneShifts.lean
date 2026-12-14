module

public import Mathlib.Data.Int.Basic
public import Mathlib.Data.Fintype.Fin

@[expose] public section

namespace FourDStrings.DiagonalPlaneShifts

/-- The diagonal-plane fixed-lattice norm modulo 12. The second basis
coordinate drops out because its coefficients contribute multiples of 12. -/
def normMod12 (a c d e f : ℤ) : ℤ :=
  (18*a^2 + 4*c^2 + 2*d^2 + 88*e^2 + 2*f^2 + 78*a*e - 2*d*e - 2*e*f) % 12

abbrev colourRemains (d e f : ℤ) : Prop :=
  ((d-e+f) % 6 = 0 ∧ (f-d) % 6 = 0) ∨
    ((d-e+f) % 6 = 3 ∧ (f-d) % 6 = 3)

abbrev trivialFixedCoset (a c d e f : ℤ) : Prop :=
  (3*e)%6 = 0 ∧ (4*c)%6 = 0 ∧ (2*d-e)%6 = 0 ∧
    (3*a-d+4*e-f)%6 = 0 ∧ (2*f-e)%6 = 0

set_option maxHeartbeats 0 in
/-- All representatives of the fixed-lattice shift of denominator six
are covered by the five residues below. On the level-matched locus
keeping the D4 colour roots requires a trivial fixed-momentum coset. -/
theorem colour_iff_trivial_fixed_coset :
    ∀ a c d e f : Fin 6,
      normMod12 a.val c.val d.val e.val f.val = 0 →
      (colourRemains d.val e.val f.val ↔ trivialFixedCoset a.val c.val d.val e.val f.val) := by
  decide +kernel

end FourDStrings.DiagonalPlaneShifts
