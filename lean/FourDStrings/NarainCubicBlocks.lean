module

public import Mathlib.LinearAlgebra.Dimension.Constructions
public import Mathlib.LinearAlgebra.Dimension.Finite
public import Mathlib.LinearAlgebra.Pi
import Mathlib.LinearAlgebra.Basis.VectorSpace

@[expose] public section

namespace FourDStrings.NarainCubicBlocks

section
variable {K : Type*} [Field K]
variable {U V : Fin 3 → Type*}
variable [∀ i, AddCommGroup (U i)] [∀ i, Module K (U i)]
variable [∀ i, AddCommGroup (V i)] [∀ i, Module K (V i)]
variable [∀ i, Module.Finite K (V i)]

/-- The image of a blockwise map is the product of its block images. -/
noncomputable def rangeBlocks (f : ∀ i, U i →ₗ[K] V i) :
    LinearMap.range (LinearMap.piMap f) ≃ₗ[K] (∀ i, LinearMap.range (f i)) where
  toFun x i := ⟨x.1 i, by
    rcases x.2 with ⟨y, hy⟩
    exact ⟨y i, congrFun hy i⟩⟩
  invFun x := ⟨fun i => (x i).1, by
    classical
    choose y hy using fun i => (x i).2
    exact ⟨y, funext hy⟩⟩
  left_inv x := Subtype.ext rfl
  right_inv x := funext fun _ => Subtype.ext rfl
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

/-- A conserved three-valued label splits the flattening into blocks.
    A transitive symmetry giving equal block ranks rules out rank ten. -/
theorem rank_multiple_of_three (f : ∀ i, U i →ₗ[K] V i)
    (equal : ∀ i, Module.finrank K (LinearMap.range (f i)) =
      Module.finrank K (LinearMap.range (f 0))) :
    3 ∣ Module.finrank K (LinearMap.range (LinearMap.piMap f)) := by
  rw [(rangeBlocks f).finrank_eq, Module.finrank_pi_fintype]
  simp_rw [equal]
  simp

theorem rank_ne_ten (f : ∀ i, U i →ₗ[K] V i)
    (equal : ∀ i, Module.finrank K (LinearMap.range (f i)) =
      Module.finrank K (LinearMap.range (f 0))) :
    Module.finrank K (LinearMap.range (LinearMap.piMap f)) ≠ 10 := by
  intro h
  have divisible := rank_multiple_of_three f equal
  rw [h] at divisible
  exact (by decide : ¬ 3 ∣ (10 : ℕ)) divisible

end
end FourDStrings.NarainCubicBlocks
