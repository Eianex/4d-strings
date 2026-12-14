import FourDStrings.CubicCouplings
import Mathlib.Data.ZMod.Basic

namespace FourDStrings.CubicGroupMirror

/-- Two phase exponents determine the third via the determinant-one condition. -/
structure Holonomy where
  a : ZMod 3
  b : ZMod 3
  swap : Bool
  deriving DecidableEq, Repr

def Holonomy.c (h : Holonomy) : ZMod 3 := -(h.a + h.b)

def identity : Holonomy := ⟨0, 0, false⟩

def compose (g h : Holonomy) : Holonomy :=
  if g.swap then ⟨g.a + h.b, g.b + h.a, !h.swap⟩
  else ⟨g.a + h.a, g.b + h.b, h.swap⟩

def power (g : Holonomy) : ℕ → Holonomy
  | 0 => identity
  | n + 1 => compose g (power g n)

def elements : List Holonomy :=
  ([0, 1, 2] : List (ZMod 3)).flatMap fun a =>
    ([0, 1, 2] : List (ZMod 3)).flatMap fun b =>
      [⟨a, b, false⟩, ⟨a, b, true⟩]

def conjugate (g h : Holonomy) : Holonomy := compose (compose g h) (power g 5)

def classOf (h : Holonomy) : List Holonomy := (elements.map (fun g => conjugate g h)).dedup

def classReps : List Holonomy :=
  [⟨0, 0, false⟩, ⟨1, 1, false⟩, ⟨2, 2, false⟩, ⟨1, 2, false⟩, ⟨2, 0, false⟩,
   ⟨0, 1, false⟩, ⟨0, 0, true⟩, ⟨1, 1, true⟩, ⟨2, 2, true⟩]

def phaseAngles (g : Holonomy) : List ℕ :=
  if g.swap then
    [(g.a.val + g.b.val) % 6, (g.a.val + g.b.val + 3) % 6, (2 * g.c.val + 3) % 6]
  else [2 * g.a.val, 2 * g.b.val, 2 * g.c.val]

def order (g : Holonomy) : ℕ :=
  ([1, 2, 3, 6].find? (fun n => decide (power g n = identity))).getD 0

theorem conjugacy_classes :
    (classReps.flatMap classOf).Nodup ∧ (classReps.flatMap classOf).length = 18 ∧
      (classReps.flatMap classOf).all (fun h => elements.contains h) = true ∧
      classReps.map (fun g => (classOf g).length) = [1, 1, 1, 2, 2, 2, 3, 3, 3] := by
  decide +kernel

theorem class_orders_and_ages :
    classReps.map order = [1, 3, 3, 3, 3, 3, 2, 6, 6] ∧
    classReps.map (fun g => (phaseAngles g).sum) = [0, 6, 12, 6, 6, 6, 6, 12, 6] := by
  decide +kernel

def numberCommuting (p q : Bool) : ℕ :=
  (elements.flatMap fun a => elements.filter fun b =>
    a.swap == p && b.swap == q && decide (compose a b = compose b a)).length

theorem commuting_by_parity :
    numberCommuting false false = 81 ∧ numberCommuting false true = 27 ∧
    numberCommuting true false = 27 ∧ numberCommuting true true = 27 := by
  decide +kernel

open CubicCouplings

def degreeIn (mask : ℕ) (indices : List ℕ) : ℕ :=
  (indices.filter mask.testBit).length % 3

def phaseGrade (mask : ℕ) : ℕ × ℕ × ℕ :=
  (degreeIn mask [0, 2, 4], degreeIn mask [1, 3, 5], degreeIn mask [6, 7, 8])

def isCentral (grade : ℕ × ℕ × ℕ) : Bool :=
  grade.1 == grade.2.2 && grade.2.1 == grade.2.2

def coefficientInClass (i j : ℕ) (triple : List ℕ) (c : ℕ) (central : Bool) : ℕ :=
  let poly := triple.foldl (fun terms index => polynomialMultiply terms (coordinate index)) [0]
  let slice := poly.filter fun mask =>
    let grade := phaseGrade mask
    grade.2.2 == c && isCentral grade == central
  (polynomialMultiply (twistedProduct i j) slice).count 511

def expectedCentral (c : ℕ) : ℕ := if c = 1 then 8 else if c = 0 then 4 else 0

/-- Splitting each scalar into the central and noncentral classes of the mirror
    retains each of the six mixed couplings in either of those order-three sectors. -/
theorem phase_split_cubic :
    ∀ i j : Fin 5, i < j → ∀ c : Fin 3,
      untwistedTriples.all (fun triple =>
        let neutral := !(triple.contains i.val || triple.contains j.val)
        let grade := (if i.val < 3 then 1 else 0) + (if j.val < 3 then 1 else 0)
        let ch := if neutral && c.val == grade then expectedCentral grade else 0
        let full := if neutral && c.val == grade then 16 else 0
        coefficientInClass i.val j.val triple c.val true == ch &&
          coefficientInClass i.val j.val triple c.val false == full - ch) = true := by
  decide +kernel

end FourDStrings.CubicGroupMirror
