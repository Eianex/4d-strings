import Mathlib

/-!
# The square theorem: alternating forms on finite groups, and twisted-sector slacks

Math branch, part 6 of the one-definition notes (`notes/math/one-definition-part6.md`, issue #191).

1. `card_isSquare_of_alternating`: a finite abelian group `M` with a nondegenerate alternating
   bilinear form `B : M × M → C` has square order. The target `C` only needs *small torsion*
   (`SmallTorsion`: at most `n` elements are killed by `n`), which holds for `ZMod n`
   (`smallTorsion_zmod`) and for `ℚ/ℤ = AddCircle (1 : ℚ)` (`smallTorsion_ratCircle`).
2. `index_isSquare`: the same for a finite-index subgroup `L` of any abelian group `V` and a form
   on `V` that vanishes on `L` and has radical exactly `L`.
3. `natAbs_det_isSquare`: for integer matrices `K`, `G` with `det K ≠ 0`, `G` even
   (`xᵀ G x ∈ 2ℤ`) and `adj K + (adj K)ᵀ = det K • G` (that is, `K⁻¹ + K⁻ᵀ = G`), the number
   `|det K| = |ℤʳ / K ℤʳ|` is a perfect square.
4. `twisted_slack_isSquare`: the lattice statement. Let `G` be the Gram matrix of an even lattice
   `N = ℤʳ`, `θ` an isometry (`θᵀ G θ = G`) with `det (1 − θ) ≠ 0`, acting trivially on `N*/N`, i.e.
   `(1 − θ) G⁻¹ = K` is an integer matrix. Then `|N / (1 − θ) N*| = |det K|` is a square, and
   `|det (1 − θ)| = |det K| · |det G|`.

The form in 3–4 is `B(x, y) = xᵀ K⁻¹ y mod ℤ`, written integrally as `xᵀ adj(K) y mod |det K|`.
Status: `formal` (no `sorry`).
-/

namespace FourDStrings.Math.SquareTheorem

open Matrix

section Groups

variable {C : Type*} [AddCommGroup C]

/-- `C` has *small torsion*: for every `n > 0`, at most `n` elements of `C` are killed by `n`.
True for `ℚ/ℤ` and for `ZMod n`; it says that every finite subgroup of `C` is cyclic. -/
def SmallTorsion (C : Type*) [AddCommGroup C] : Prop :=
  ∀ n : ℕ, 0 < n → ∀ s : Finset C, (∀ c ∈ s, n • c = 0) → s.card ≤ n

/-- In a group with small torsion, an element killed by the order of `b` is a multiple of `b`. -/
theorem mem_zmultiples_of_smallTorsion (hC : SmallTorsion C) {a b : C}
    (hb : 0 < addOrderOf b) (ha : addOrderOf b • a = 0) : a ∈ AddSubgroup.zmultiples b := by
  classical
  by_contra hna
  set e := addOrderOf b
  let t : Finset C := (Finset.range e).image (fun i => i • b)
  have hinj : Set.InjOn (fun i : ℕ => i • b) (Finset.range e : Set ℕ) := by
    intro i hi j hj hij
    have := nsmul_injOn_Iio_addOrderOf (x := b)
    exact this (by simpa using hi) (by simpa using hj) hij
  have htcard : t.card = e := by
    rw [Finset.card_image_of_injOn hinj, Finset.card_range]
  have hat : a ∉ t := by
    intro h
    obtain ⟨i, -, rfl⟩ := Finset.mem_image.mp h
    exact hna (AddSubgroup.nsmul_mem_zmultiples b i)
  have := hC e hb (insert a t) (by
    intro c hc
    rcases Finset.mem_insert.mp hc with rfl | hc
    · exact ha
    · obtain ⟨i, -, rfl⟩ := Finset.mem_image.mp hc
      rw [smul_comm, addOrderOf_nsmul_eq_zero, smul_zero])
  rw [Finset.card_insert_of_notMem hat, htcard] at this
  omega

/-- An alternating biadditive form is antisymmetric. -/
theorem antisymm_of_alternating {M : Type*} [AddCommGroup M] (B : M →+ M →+ C)
    (halt : ∀ x, B x x = 0) (x y : M) : B x y = -B y x := by
  have h := halt (x + y)
  simp only [map_add, AddMonoidHom.add_apply, halt x, halt y, zero_add, add_zero] at h
  exact eq_neg_of_add_eq_zero_left ((add_comm _ _).trans h)

/-- **Square theorem for finite groups.** A finite abelian group with a nondegenerate alternating
bilinear form, with values in a group with small torsion (e.g. `ℚ/ℤ`), has square order. -/
theorem card_isSquare_of_alternating (hC : SmallTorsion C) :
    ∀ (n : ℕ) {M : Type*} [AddCommGroup M] [Finite M], Nat.card M = n →
      ∀ (B : M →+ M →+ C), (∀ x, B x x = 0) → (∀ x, (∀ y, B x y = 0) → x = 0) →
      IsSquare (Nat.card M) := by
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
  intro M _ _ hn B halt hnd
  have hanti := antisymm_of_alternating B halt
  by_cases htriv : Subsingleton M
  · rw [Nat.card_unique]; exact ⟨1, rfl⟩
  rw [not_subsingleton_iff_nontrivial] at htriv
  -- an element `x₀` of maximal order `m = exponent M`
  set m := AddMonoid.exponent M with hm
  obtain ⟨x₀, hx₀⟩ := AddMonoid.exists_addOrderOf_eq_exponent (G := M)
    (AddMonoid.ExponentExists.of_finite (G := M))
  have hmpos : 0 < m := Nat.pos_of_ne_zero AddMonoid.exponent_ne_zero_of_finite
  have hm1 : 1 < m := AddMonoid.one_lt_exponent
  have hmz : ∀ z : M, m • z = 0 := AddMonoid.exponent_nsmul_eq_zero
  -- `y₀` with `B x₀ y₀` of maximal order in the range of `B x₀`
  let W := (B x₀).range
  have : Finite W := Set.finite_range _ |>.to_subtype
  obtain ⟨w₀, hw₀⟩ := AddMonoid.exists_addOrderOf_eq_exponent (G := W)
    (AddMonoid.ExponentExists.of_finite (G := W))
  obtain ⟨y₀, hy₀⟩ := w₀.2
  set u := B x₀ y₀ with hu
  have hordu : addOrderOf u = AddMonoid.exponent W := by
    rw [← hw₀, ← AddSubgroup.addOrderOf_coe, ← hy₀]
  -- the order of `u` is exactly `m`
  have hk : ∀ z, AddMonoid.exponent W • B x₀ z = 0 := by
    intro z
    have := AddMonoid.exponent_nsmul_eq_zero (⟨B x₀ z, z, rfl⟩ : W)
    exact congrArg Subtype.val this
  have hkx : AddMonoid.exponent W • x₀ = 0 :=
    hnd _ fun z => by rw [map_nsmul, AddMonoidHom.nsmul_apply, hk]
  have hmk : m ∣ AddMonoid.exponent W := by
    rw [hm, ← hx₀]; exact addOrderOf_dvd_of_nsmul_eq_zero hkx
  have hkm : addOrderOf u ∣ m :=
    addOrderOf_dvd_of_nsmul_eq_zero (by rw [hu, ← AddMonoidHom.nsmul_apply, ← map_nsmul, hmz,
      map_zero, AddMonoidHom.zero_apply])
  have hum : addOrderOf u = m := Nat.dvd_antisymm hkm (hordu ▸ hmk)
  -- the map `ψ z = (B x₀ z, B y₀ z)` and its kernel `H`
  let ψ : M →+ C × C := (B x₀).prod (B y₀)
  let H := ψ.ker
  have hmemH : ∀ z, z ∈ H ↔ B x₀ z = 0 ∧ B y₀ z = 0 := by
    intro z; simp [H, ψ, AddMonoidHom.mem_ker, Prod.ext_iff]
  have hψy : ψ y₀ = (u, 0) := by simp [ψ, hu, halt]
  have hψx : ψ x₀ = (0, -u) := by simp [ψ, hu, halt, hanti y₀ x₀]
  -- every value of `ψ` is `ψ (i • y₀ - j • x₀)`
  have hdecomp : ∀ v : M, ∃ t : M, ψ v = ψ t ∧
      ∀ z ∈ H, B z t = 0 := by
    intro v
    have h1 : B x₀ v ∈ AddSubgroup.zmultiples u :=
      mem_zmultiples_of_smallTorsion hC (hum ▸ hmpos) (by
        rw [hum, ← AddMonoidHom.map_nsmul, hmz, map_zero])
    have h2 : B y₀ v ∈ AddSubgroup.zmultiples u :=
      mem_zmultiples_of_smallTorsion hC (hum ▸ hmpos) (by
        rw [hum, ← AddMonoidHom.map_nsmul, hmz, map_zero])
    obtain ⟨i, hi⟩ := h1
    obtain ⟨j, hj⟩ := h2
    refine ⟨i • y₀ - j • x₀, ?_, ?_⟩
    · rw [map_sub, map_zsmul, map_zsmul, hψy, hψx]
      simp [ψ, hi, hj]
    · intro z hz
      rw [hmemH] at hz
      rw [map_sub, map_zsmul, map_zsmul, hanti z y₀, hanti z x₀, hz.1, hz.2]
      simp
  -- `|range ψ| = m²`
  have hrange : ψ.range = (AddSubgroup.zmultiples u).prod (AddSubgroup.zmultiples u) := by
    ext ⟨a, b⟩
    constructor
    · rintro ⟨v, hv⟩
      have hab : a = B x₀ v ∧ b = B y₀ v := by
        simp only [ψ, AddMonoidHom.prod_apply, Prod.mk.injEq] at hv; exact ⟨hv.1.symm, hv.2.symm⟩
      rw [hab.1, hab.2]
      exact ⟨mem_zmultiples_of_smallTorsion hC (hum ▸ hmpos) (by
          rw [hum, ← AddMonoidHom.map_nsmul, hmz, map_zero]),
        mem_zmultiples_of_smallTorsion hC (hum ▸ hmpos) (by
          rw [hum, ← AddMonoidHom.map_nsmul, hmz, map_zero])⟩
    · rintro ⟨⟨i, rfl⟩, ⟨j, rfl⟩⟩
      refine ⟨i • y₀ - j • x₀, ?_⟩
      rw [map_sub, map_zsmul, map_zsmul, hψy, hψx]
      simp
  have hcardrange : Nat.card ψ.range = m * m := by
    rw [hrange, Nat.card_congr (AddSubgroup.prodEquiv _ _).toEquiv, Nat.card_prod,
      Nat.card_zmultiples, hum]
  have hcard : Nat.card M = m * m * Nat.card H := by
    rw [AddSubgroup.card_eq_card_quotient_mul_card_addSubgroup H,
      Nat.card_congr (QuotientAddGroup.quotientKerEquivRange ψ).toEquiv, hcardrange]
  -- the restricted form on `H` is nondegenerate and alternating
  let B' : H →+ H →+ C := (B.compl₂ H.subtype).comp H.subtype
  have hB' : ∀ a b : H, B' a b = B a b := fun _ _ => rfl
  have hHpos : 0 < Nat.card H := Nat.card_pos
  have hlt : Nat.card H < n := by
    rw [← hn, hcard]
    have : 1 < m * m := by nlinarith
    nlinarith
  have hsqH := ih _ hlt (M := H) rfl B' (fun a => by rw [hB']; exact halt _) (by
    intro a ha
    apply Subtype.ext
    apply hnd
    intro v
    obtain ⟨t, ht, htz⟩ := hdecomp v
    have hvt : v - t ∈ H := by
      rw [AddMonoidHom.mem_ker, map_sub, ht, sub_self]
    have h1 := ha ⟨v - t, hvt⟩
    rw [hB', map_sub] at h1
    simpa [htz a a.2] using h1)
  rw [hcard]
  exact (IsSquare.mul ⟨m, rfl⟩ hsqH)

/-- `ZMod n` has small torsion (it is cyclic). -/
theorem smallTorsion_zmod (n : ℕ) [NeZero n] : SmallTorsion (ZMod n) := by
  classical
  intro k hk s hs
  calc s.card ≤ (Finset.univ.filter fun a : ZMod n => k • a = 0).card :=
        Finset.card_le_card fun c hc => by simpa using hs c hc
    _ ≤ k := IsAddCyclic.card_nsmul_eq_zero_le hk

/-- `ℚ/ℤ` has small torsion: the elements killed by `n` are among `i/n`, `0 ≤ i < n`. -/
theorem smallTorsion_ratCircle : SmallTorsion (AddCircle (1 : ℚ)) := by
  classical
  intro n hn s hs
  have hsub : s ⊆ (Finset.range n).image
      (fun i : ℕ => (((i : ℚ) / n : ℚ) : AddCircle (1 : ℚ))) := by
    intro c hc
    obtain ⟨q, rfl⟩ := QuotientAddGroup.mk_surjective c
    have h := hs _ hc
    have h' : ((n • q : ℚ) : AddCircle (1 : ℚ)) = 0 := by
      rw [AddCircle.coe_nsmul]; exact h
    rw [AddCircle.coe_eq_zero_iff] at h'
    obtain ⟨k, hk⟩ := h'
    have hnq : (n : ℚ) ≠ 0 := by exact_mod_cast hn.ne'
    have hq : q = (k : ℚ) / n := by
      rw [zsmul_eq_mul, mul_one, nsmul_eq_mul] at hk
      field_simp; linarith
    have hn' : (0 : ℤ) < n := by exact_mod_cast hn
    refine Finset.mem_image.mpr ⟨(k % n).toNat, ?_, ?_⟩
    · have := Int.emod_lt_of_pos k hn'
      have := Int.emod_nonneg k hn'.ne'
      simp only [Finset.mem_range]; omega
    · show (((((k % n).toNat : ℕ) : ℚ) / n : ℚ) : AddCircle (1 : ℚ)) = ((q : ℚ) : AddCircle (1 : ℚ))
      have hnn := Int.emod_nonneg k hn'.ne'
      have h1 : ((((k % n).toNat : ℕ) : ℤ) : ℚ) = (k : ℚ) - n * ((k / n : ℤ) : ℚ) := by
        rw [Int.toNat_of_nonneg hnn, Int.emod_def]; push_cast; ring
      rw [← sub_eq_zero, ← AddCircle.coe_sub, AddCircle.coe_eq_zero_iff]
      refine ⟨-(k / (n : ℤ)), ?_⟩
      rw [zsmul_eq_mul, mul_one, hq, show ((((k % n).toNat : ℕ)) : ℚ) =
        ((((k % n).toNat : ℕ) : ℤ) : ℚ) from rfl, h1]
      field_simp
      push_cast; ring
  exact (Finset.card_le_card hsub).trans (Finset.card_image_le.trans (by simp))

/-- **Square theorem with values in `ℚ/ℤ`.** A finite abelian group with a nondegenerate
alternating `ℚ/ℤ`-valued bilinear form has square order. -/
theorem card_isSquare_ratCircle {M : Type*} [AddCommGroup M] [Finite M]
    (B : M →+ M →+ AddCircle (1 : ℚ)) (halt : ∀ x, B x x = 0)
    (hnd : ∀ x, (∀ y, B x y = 0) → x = 0) : IsSquare (Nat.card M) :=
  card_isSquare_of_alternating smallTorsion_ratCircle _ rfl B halt hnd

/-- **Square theorem, subgroup form.** Let `L` be a finite-index subgroup of an abelian group `V`
and `B` a biadditive alternating form on `V` with values in a group with small torsion, vanishing
when the second argument is in `L` and with radical exactly `L`. Then `[V : L]` is a square. -/
theorem index_isSquare (hC : SmallTorsion C) {V : Type*} [AddCommGroup V] (L : AddSubgroup V)
    (hL : L.index ≠ 0) (B : V →+ V →+ C) (hvan : ∀ x, ∀ y ∈ L, B x y = 0)
    (halt : ∀ x, B x x = 0) (hrad : ∀ x, (∀ y, B x y = 0) → x ∈ L) : IsSquare L.index := by
  have hanti := antisymm_of_alternating B halt
  have hfin : Finite (V ⧸ L) := Nat.finite_of_card_ne_zero hL
  let B1 : V ⧸ L →+ V →+ C := QuotientAddGroup.lift L B.flip (fun y hy => by
    rw [AddMonoidHom.mem_ker]; ext x; simp [hvan x y hy])
  let B2 : V ⧸ L →+ V ⧸ L →+ C := QuotientAddGroup.lift L B1.flip (fun x hx => by
    rw [AddMonoidHom.mem_ker]; ext y
    simp [B1, hanti x y, hvan y x hx])
  have hB2 : ∀ x y : V, B2 (x : V ⧸ L) (y : V ⧸ L) = B x y := fun x y => by
    simp [B2, B1]
  apply card_isSquare_of_alternating hC _ rfl B2
  · intro x
    induction x using QuotientAddGroup.induction_on with
    | H x => rw [hB2]; exact halt _
  · intro x hx
    induction x using QuotientAddGroup.induction_on with
    | H x =>
      rw [QuotientAddGroup.eq_zero_iff]
      apply hrad
      intro y
      rw [← hB2]; exact hx y

end Groups

section Lattice

variable {r : ℕ}

/-- `xᵀ Aᵀ x = xᵀ A x`. -/
theorem dotProduct_transpose_mulVec (A : Matrix (Fin r) (Fin r) ℤ) (x : Fin r → ℤ) :
    x ⬝ᵥ Aᵀ *ᵥ x = x ⬝ᵥ A *ᵥ x := by
  rw [Matrix.dotProduct_mulVec, Matrix.vecMul_transpose, dotProduct_comm]

/-- The integral form `B(x, y) = xᵀ adj(K) y mod |det K|`, i.e. `xᵀ K⁻¹ y mod ℤ` scaled by
`det K`. -/
def adjForm (K : Matrix (Fin r) (Fin r) ℤ) :
    (Fin r → ℤ) →+ (Fin r → ℤ) →+ ZMod K.det.natAbs :=
  AddMonoidHom.mk' (fun x => AddMonoidHom.mk'
      (fun y => ((x ⬝ᵥ K.adjugate *ᵥ y : ℤ) : ZMod K.det.natAbs))
      (by intro a b; simp [mulVec_add, dotProduct_add]))
    (by intro a b; ext y; simp [add_dotProduct])

theorem adjForm_apply (K : Matrix (Fin r) (Fin r) ℤ) (x y : Fin r → ℤ) :
    adjForm K x y = ((x ⬝ᵥ K.adjugate *ᵥ y : ℤ) : ZMod K.det.natAbs) := rfl

theorem cast_det_mul_eq_zero (K : Matrix (Fin r) (Fin r) ℤ) (t : ℤ) :
    ((K.det * t : ℤ) : ZMod K.det.natAbs) = 0 := by
  rw [ZMod.intCast_zmod_eq_zero_iff_dvd]
  exact Dvd.dvd.mul_right (Int.natAbs_dvd.mpr dvd_rfl) t

/-- `|ℤʳ / K ℤʳ| = |det K|`. -/
theorem index_range_mulVec (K : Matrix (Fin r) (Fin r) ℤ) (hK : K.det ≠ 0) :
    (LinearMap.range K.mulVecLin).toAddSubgroup.index = K.det.natAbs := by
  have hinj : Function.Injective K.mulVecLin := by
    intro a b hab
    have h := congrArg (K.adjugate *ᵥ ·) hab
    simp only [Matrix.mulVecLin_apply, mulVec_mulVec, adjugate_mul, smul_mulVec, one_mulVec] at h
    exact smul_right_injective _ hK h
  let N := LinearMap.range K.mulVecLin
  let e := LinearEquiv.ofInjective K.mulVecLin hinj
  have h := Submodule.natAbs_det_equiv N e
  have hcomp : (N.subtype ∘ₗ AddMonoidHom.toIntLinearMap (e : (Fin r → ℤ) →+ N)) =
      K.mulVecLin := by
    ext x : 1; rfl
  rw [hcomp, Matrix.det_mulVecLin] at h
  rw [h]; rfl

/-- **Square theorem, matrix form.** If `K` is an integer matrix with `det K ≠ 0` and
`adj K + (adj K)ᵀ = det K • G` for an even integer matrix `G` (i.e. `K⁻¹ + K⁻ᵀ = G`), then
`|det K|` is a perfect square. -/
theorem natAbs_det_isSquare (K G : Matrix (Fin r) (Fin r) ℤ) (hK : K.det ≠ 0)
    (hKG : K.adjugate + K.adjugateᵀ = K.det • G) (heven : ∀ x, Even (x ⬝ᵥ G *ᵥ x)) :
    IsSquare K.det.natAbs := by
  have : NeZero K.det.natAbs := ⟨Int.natAbs_ne_zero.mpr hK⟩
  let L := (LinearMap.range K.mulVecLin).toAddSubgroup
  have hindex := index_range_mulVec K hK
  have halt : ∀ x, adjForm K x x = 0 := by
    intro x
    obtain ⟨t, ht⟩ := heven x
    have h2 : 2 * (x ⬝ᵥ K.adjugate *ᵥ x) = K.det * (2 * t) := by
      have := congrArg (fun A => x ⬝ᵥ A *ᵥ x) hKG
      simp only [add_mulVec, dotProduct_add, dotProduct_transpose_mulVec, smul_mulVec,
        dotProduct_smul, smul_eq_mul] at this
      rw [two_mul, this, ht]; ring
    have h1 : x ⬝ᵥ K.adjugate *ᵥ x = K.det * t := by linarith
    rw [adjForm_apply, h1, cast_det_mul_eq_zero]
  have hanti := antisymm_of_alternating (adjForm K) halt
  rw [← hindex]
  refine index_isSquare (smallTorsion_zmod _) L (by rw [hindex]; exact Int.natAbs_ne_zero.mpr hK)
    (adjForm K) ?_ halt ?_
  · rintro x _ ⟨u, rfl⟩
    rw [adjForm_apply]
    simp only [Matrix.mulVecLin_apply, mulVec_mulVec, adjugate_mul, smul_mulVec, one_mulVec,
      dotProduct_smul, smul_eq_mul]
    exact cast_det_mul_eq_zero K _
  · intro x hx
    have hcol : ∀ i, K.det ∣ (K.adjugate *ᵥ x) i := by
      intro i
      have := hx (Pi.single i 1)
      rw [hanti, neg_eq_zero, adjForm_apply, ZMod.intCast_zmod_eq_zero_iff_dvd,
        Int.natAbs_dvd] at this
      simpa [single_one_dotProduct] using this
    choose w hw using hcol
    have hw' : K.adjugate *ᵥ x = K.det • w := by ext i; simp [hw i]
    have h := congrArg (K *ᵥ ·) hw'
    simp only [mulVec_mulVec, mul_adjugate, smul_mulVec, one_mulVec, mulVec_smul] at h
    exact ⟨w, (smul_right_injective _ hK h).symm⟩

/-- Cancel a factor with nonzero determinant on the left. -/
theorem cancel_left {A X Y : Matrix (Fin r) (Fin r) ℤ} (hA : A.det ≠ 0) (h : A * X = A * Y) :
    X = Y := by
  have := congrArg (A.adjugate * ·) h
  simp only [← Matrix.mul_assoc, adjugate_mul, smul_mul, Matrix.one_mul] at this
  exact smul_right_injective _ hA this

/-- Cancel a factor with nonzero determinant on the right. -/
theorem cancel_right {A X Y : Matrix (Fin r) (Fin r) ℤ} (hA : A.det ≠ 0) (h : X * A = Y * A) :
    X = Y := by
  have := congrArg (· * A.adjugate) h
  simp only [Matrix.mul_assoc, mul_adjugate, Matrix.mul_smul, Matrix.mul_one] at this
  exact smul_right_injective _ hA this

/-- **The lattice square theorem.** `N = ℤʳ` with even Gram matrix `G`, `θ` an isometry
(`θᵀ G θ = G`) with `det (1 − θ) ≠ 0` that acts trivially on `N*/N`, i.e. `K := (1 − θ) G⁻¹` is an
integer matrix (`K * G = 1 − θ`). Then the slack `|N / (1 − θ) N*| = |det K|` is a perfect square,
and `|det (1 − θ)| = |det K| · |N*/N|`. -/
theorem twisted_slack_isSquare (G θ K : Matrix (Fin r) (Fin r) ℤ) (hGsymm : Gᵀ = G)
    (hiso : θᵀ * G * θ = G) (hK : K * G = 1 - θ) (hdet : (1 - θ).det ≠ 0)
    (heven : ∀ x, Even (x ⬝ᵥ G *ᵥ x)) :
    IsSquare K.det.natAbs ∧ (1 - θ).det.natAbs = K.det.natAbs * G.det.natAbs := by
  have hdKG : K.det * G.det = (1 - θ).det := by rw [← det_mul, hK]
  have hdK : K.det ≠ 0 := fun h => hdet (by rw [← hdKG, h, zero_mul])
  have hdG : G.det ≠ 0 := fun h => hdet (by rw [← hdKG, h, mul_zero])
  have hdθ : θ.det ≠ 0 := by
    intro h
    have := congrArg det hiso
    rw [det_mul, det_mul, det_transpose, h, zero_mul, zero_mul] at this
    exact hdG this.symm
  have hGK : G * Kᵀ = 1 - θᵀ := by
    have := congrArg transpose hK
    rwa [transpose_mul, hGsymm, transpose_sub, transpose_one] at this
  have hθKG : θ * Kᵀ * G = θ - 1 := by
    refine cancel_left (A := θᵀ * G) (by rw [det_mul, det_transpose]; exact mul_ne_zero hdθ hdG) ?_
    calc θᵀ * G * (θ * Kᵀ * G) = (θᵀ * G * θ) * (Kᵀ * G) := by simp only [Matrix.mul_assoc]
      _ = G - θᵀ * G := by rw [hiso, ← Matrix.mul_assoc, hGK, Matrix.sub_mul, Matrix.one_mul]
      _ = θᵀ * G * (θ - 1) := by rw [Matrix.mul_sub, Matrix.mul_one, hiso]
  have hKθ : K = -(θ * Kᵀ) := by
    refine cancel_right hdG ?_
    rw [hK, Matrix.neg_mul, hθKG, neg_sub]
  have hadj : K.adjugate + K.adjugateᵀ = K.det • G := by
    refine cancel_right (A := Kᵀ) (by rwa [det_transpose]) (cancel_left hdK ?_)
    have e1 : K * (K.adjugate + K.adjugateᵀ) * Kᵀ = K.det • (Kᵀ + K) := by
      rw [Matrix.mul_add, Matrix.add_mul, mul_adjugate, smul_mul, Matrix.one_mul, Matrix.mul_assoc,
        ← transpose_mul, mul_adjugate, transpose_smul, transpose_one, Matrix.mul_smul,
        Matrix.mul_one, smul_add]
    have e2 : K * (K.det • G) * Kᵀ = K.det • (Kᵀ + K) := by
      rw [Matrix.mul_smul, smul_mul, hK, Matrix.sub_mul, Matrix.one_mul, sub_eq_add_neg, ← hKθ]
    simp only [Matrix.mul_assoc] at e1 e2 ⊢
    exact e1.trans e2.symm
  refine ⟨natAbs_det_isSquare K G hdK hadj heven, ?_⟩
  rw [← hdKG, Int.natAbs_mul]

end Lattice

end FourDStrings.Math.SquareTheorem
