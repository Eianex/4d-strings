module

public import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp

@[expose] public section

/-!
# Level selection in the twisted sectors of a frame-shape 1²2²3²6² orbifold

See `notes/niemeier-a2-z6ii.md` §5. A left-moving lattice automorphism with frame shape
∏ n^{a_n} has twisted ground energy `E = -Σ a_n / (24 n)` (each n-cycle of bosons contributes
`-1/(24 n)`). A massless left-moving state of the g^k sector needs `p²/2 ≤ -E_k`, so the
component of its momentum along a g-fixed gauge factor must satisfy the same bound. A weight of
minimal norm μ of a level-1 factor becomes μ/ℓ on the diagonal of an ℓ-cycle of copies.

This file checks the arithmetic: the three ground energies, the power maps of the frame shape,
and which representations fit in which sector. The physics input (the ground-energy formula and
the bound `p²/2 ≤ -E`) is standard (Narain–Sarmadi–Vafa 1987); only the arithmetic is formal.
-/

namespace FourDStrings.LevelSelection

/-- A frame shape as a list of (cycle length n, multiplicity a_n). -/
abbrev Frame := List (ℕ × ℕ)

/-- Left ground energy of the twisted sector: `-Σ a_n / (24 n)`. -/
def groundEnergy (f : Frame) : ℚ :=
  -(f.map (fun p => (p.2 : ℚ) / (24 * p.1))).sum

/-- The k-th power of an n-cycle splits into gcd(n,k) cycles of length n / gcd(n,k). -/
def power (f : Frame) (k : ℕ) : Frame :=
  f.map (fun p => (p.1 / Nat.gcd p.1 k, p.2 * Nat.gcd p.1 k))

def sixA : Frame := [(1, 2), (2, 2), (3, 2), (6, 2)]

theorem sixA_rank : (sixA.map (fun p => p.1 * p.2)).sum = 24 := by decide

theorem power_two : power sixA 2 = [(1, 2), (1, 4), (3, 2), (3, 4)] := by decide

theorem power_three : power sixA 3 = [(1, 2), (2, 2), (1, 6), (2, 6)] := by decide

/-- Ground energies of the ⅙, ⅓ and ½ sectors (g, g², g³): -1/6, -1/3, -1/2. -/
theorem energies :
    groundEnergy sixA = -1/6 ∧ groundEnergy (power sixA 2) = -1/3 ∧
      groundEnergy (power sixA 3) = -1/2 := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num [groundEnergy, sixA, power]

/-- A state with momentum of norm μ along a fixed factor fits in a sector of energy E only if
`μ / 2 ≤ -E`. -/
def fits (μ E : ℚ) : Prop := μ / 2 ≤ -E

/-- Minimal weight norms: SU(2) doublet 1/2, SU(3) triplet 2/3, E6 27 4/3 (level 1). -/
def su2 : ℚ := 1/2
def su3 : ℚ := 2/3
def e6 : ℚ := 4/3

/-- Level-1 SU(3) triplets never fit in the ⅙ sector; they fit in the ⅓ sector only with
nothing else (equality), and in the ½ sector with room 1/6. -/
theorem su3_level_one :
    ¬ fits su3 (-1/6) ∧ (su3 / 2 = 1/3) ∧ fits su3 (-1/2) := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num [fits, su3]

/-- Level-1 SU(2) doublets never fit in the ⅙ sector either. -/
theorem su2_level_one : ¬ fits su2 (-1/6) ∧ fits su2 (-1/3) := by
  refine ⟨?_, ?_⟩ <;> norm_num [fits, su2]

/-- A level-1 E6 27 fits in no twisted sector of this frame shape. -/
theorem e6_level_one : ¬ fits e6 (-1/6) ∧ ¬ fits e6 (-1/3) ∧ ¬ fits e6 (-1/2) := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num [fits, e6]

/-- On the diagonal of an ℓ-cycle the triplet norm is (2/3)/ℓ: it fits in the ⅙ sector iff
ℓ ≥ 2. Same threshold for SU(2) doublets. -/
theorem su3_sixth_sector_iff (l : ℕ) (hl : 1 ≤ l) : fits (su3 / l) (-1/6) ↔ 2 ≤ l := by
  have hl' : (0 : ℚ) < l := by exact_mod_cast hl
  unfold fits su3
  rw [show -(-1/6 : ℚ) = 1/6 by norm_num, div_div, div_le_iff₀ (by positivity)]
  constructor
  · intro h
    have : (2 : ℚ) ≤ l := by nlinarith
    exact_mod_cast this
  · intro h
    have : (2 : ℚ) ≤ l := by exact_mod_cast h
    nlinarith

theorem su2_sixth_sector_iff (l : ℕ) (hl : 1 ≤ l) : fits (su2 / l) (-1/6) ↔ 2 ≤ l := by
  have hl' : (0 : ℚ) < l := by exact_mod_cast hl
  unfold fits su2
  rw [show -(-1/6 : ℚ) = 1/6 by norm_num, div_div, div_le_iff₀ (by positivity)]
  constructor
  · intro h
    have : (3 / 2 : ℚ) ≤ l := by nlinarith
    have h2 : (1 : ℚ) < l := by linarith
    have : 1 < l := by exact_mod_cast h2
    omega
  · intro h
    have : (2 : ℚ) ≤ l := by exact_mod_cast h
    nlinarith

end FourDStrings.LevelSelection
