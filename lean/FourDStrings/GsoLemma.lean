import Mathlib

/-!
# The GSO lemma of R205: on the trio, label = 6·weight = 3·charge, the label symmetry is
# `exp(iπJ₀)`, its square is the GSO operator, and only integer charges survive

Author: opus-5.5-high (2026-12-16). Note: `notes/core-synthesis.md` §2 (R205).

* `gso_phase_eq_one_iff` (R285): for every rational charge `q`, `exp(2πi q) = 1 ↔ q ∈ ℤ`.
  On the trio charges `1/3, 2/3, 1`: `trio_a_projected`, `trio_b_projected`,
  `trio_ab_survives` — `a` and `b` are removed by the GSO, `a·b` survives.
* `label_eq` / `trio_labels` / `label_phase_eq` / `label_phase_sq` (R286): for chiral primaries
  (`q = 2h`) the label `ℓ = 6h = 3q`; on `h = 1/6, 1/3, 1/2` it is `1, 2, 3`; the label phase
  `exp(2πi ℓ/6)` equals `exp(iπ q)`, and its square is the GSO phase `exp(2πi q)`.
  `ab_label_phase`: on `a·b` the label symmetry acts as `-1`.
* `transverse_le_fixed` / `shape_transverse_le` / `shape_transverse_iff` (R287): the R131 bound
  for any frame shape. For a permutation `σ` of the coordinates, `D - 2` transverse directions
  taken among fixed coordinates force `D - 2 ≤ m₁ = n - Σ cycleType`. For a frame shape given as
  a list of `(length, multiplicity)` pairs, `m₁` is the multiplicity of length `1`; the full shape
  is the internal shape plus `1^{D-2}` iff `D - 2 ≤ m₁` (with total degree and `m_d`, `d ≠ 1`,
  preserved). `sixA_transverse_le`: for 6A, `D - 2 ≤ 2`.
-/

namespace FourDStrings.GsoLemma

open Complex Real

/-! ## R285: GSO survival ⇔ integer charge -/

/-- R285: `exp(2πi q) = 1` iff the rational charge `q` is an integer. -/
theorem gso_phase_eq_one_iff (q : ℚ) :
    exp (2 * π * I * (q : ℂ)) = 1 ↔ ∃ n : ℤ, q = n := by
  rw [Complex.exp_eq_one_iff]
  have h2 : (2 * π * I : ℂ) ≠ 0 := by
    simp [Real.pi_ne_zero, Complex.I_ne_zero]
  constructor
  · rintro ⟨n, hn⟩
    refine ⟨n, ?_⟩
    have : (q : ℂ) = (n : ℂ) := by
      apply mul_left_cancel₀ h2
      rw [hn]; ring
    exact_mod_cast this
  · rintro ⟨n, rfl⟩
    exact ⟨n, by push_cast; ring⟩

/-- `1/3` is not an integer. -/
theorem third_not_int : ¬ ∃ n : ℤ, (1 / 3 : ℚ) = n := by
  rintro ⟨n, hn⟩
  have h : (3 * n : ℚ) = 1 := by rw [← hn]; norm_num
  have : 3 * n = 1 := by exact_mod_cast h
  omega

/-- `2/3` is not an integer. -/
theorem two_thirds_not_int : ¬ ∃ n : ℤ, (2 / 3 : ℚ) = n := by
  rintro ⟨n, hn⟩
  have h : (3 * n : ℚ) = 2 := by rw [← hn]; norm_num
  have : 3 * n = 2 := by exact_mod_cast h
  omega

/-- R285: `a` (charge `1/3`) is moved by the GSO operator, so it is projected out. -/
theorem trio_a_projected : exp (2 * π * I * ((1 / 3 : ℚ) : ℂ)) ≠ 1 := by
  rw [Ne, gso_phase_eq_one_iff]; exact third_not_int

/-- R285: `b` (charge `2/3`) is projected out. -/
theorem trio_b_projected : exp (2 * π * I * ((2 / 3 : ℚ) : ℂ)) ≠ 1 := by
  rw [Ne, gso_phase_eq_one_iff]; exact two_thirds_not_int

/-- R285: `a·b` has charge `1/3 + 2/3 = 1`, an integer, so it survives. -/
theorem trio_ab_survives : exp (2 * π * I * (((1 / 3 : ℚ) + 2 / 3 : ℚ) : ℂ)) = 1 := by
  rw [gso_phase_eq_one_iff]; exact ⟨1, by norm_num⟩

/-- R285 on the whole trio: among the charges `1/3, 2/3, 1`, exactly `1` survives. -/
theorem trio_survivors (q : ℚ) (hq : q = 1 / 3 ∨ q = 2 / 3 ∨ q = 1) :
    exp (2 * π * I * (q : ℂ)) = 1 ↔ q = 1 := by
  rw [gso_phase_eq_one_iff]
  rcases hq with rfl | rfl | rfl
  · exact ⟨fun h => (third_not_int h).elim, fun h => by norm_num at h⟩
  · exact ⟨fun h => (two_thirds_not_int h).elim, fun h => by norm_num at h⟩
  · exact ⟨fun _ => rfl, fun _ => ⟨1, by norm_num⟩⟩

/-! ## R286: label = 6h = 3q, and the label symmetry is half of the GSO -/

/-- The label of a state of weight `h`: `ℓ = 6h`. -/
def label (h : ℚ) : ℚ := 6 * h

/-- R286: for a chiral primary (`q = 2h`), `ℓ = 6h = 3q`. -/
theorem label_eq (h q : ℚ) (hq : q = 2 * h) : label h = 3 * q := by
  unfold label; rw [hq]; ring

/-- R286: on the trio weights `1/6, 1/3, 1/2` (charges `1/3, 2/3, 1`) the labels are `1, 2, 3`. -/
theorem trio_labels :
    label (1 / 6) = 1 ∧ label (1 / 3) = 2 ∧ label (1 / 2) = 3 ∧
    label (1 / 6) = 3 * (1 / 3) ∧ label (1 / 3) = 3 * (2 / 3) ∧ label (1 / 2) = 3 * 1 := by
  unfold label; norm_num

/-- R286: the label phase `exp(2πi ℓ/6)` equals `exp(iπ q)` when `q = 2h`. -/
theorem label_phase_eq (h q : ℚ) (hq : q = 2 * h) :
    exp (2 * π * I * ((label h / 6 : ℚ) : ℂ)) = exp (π * I * (q : ℂ)) := by
  congr 1
  rw [label_eq h q hq]
  push_cast; ring

/-- R286: the square of the label symmetry `exp(iπ q)` is the GSO phase `exp(2πi q)`. -/
theorem label_phase_sq (q : ℚ) :
    exp (π * I * (q : ℂ)) ^ 2 = exp (2 * π * I * (q : ℂ)) := by
  rw [← Complex.exp_natCast_mul]; congr 1; push_cast; ring

/-- R286: on `a·b` (`h = 1/2`, label 3) the label symmetry acts as `-1`. -/
theorem ab_label_phase : exp (2 * π * I * ((label (1 / 2) / 6 : ℚ) : ℂ)) = -1 := by
  have : ((label (1 / 2) / 6 : ℚ) : ℂ) = 1 / 2 := by unfold label; push_cast; norm_num
  rw [this]
  have : 2 * (π : ℂ) * I * (1 / 2) = π * I := by ring
  rw [this, Complex.exp_pi_mul_I]

/-! ## R287: the R131 bound for any frame shape -/

/-- R287 (permutation form): if `σ` fixes every coordinate of `T` (the `D - 2` transverse
directions), then `#T ≤ m₁`, where `m₁ = n - Σ cycleType` is the number of fixed coordinates. -/
theorem transverse_le_fixed {α : Type*} [Fintype α] [DecidableEq α] (σ : Equiv.Perm α)
    (T : Finset α) (hT : ∀ x ∈ T, σ x = x) :
    T.card ≤ Fintype.card α - σ.cycleType.sum := by
  rw [Equiv.Perm.sum_cycleType, ← Finset.card_compl]
  apply Finset.card_le_card
  intro x hx
  rw [Finset.mem_compl, Equiv.Perm.mem_support, not_not]
  exact hT x hx

/-- A frame shape `∏ d^{m_d}` as a list of `(d, m_d)` pairs. -/
abbrev Shape := List (ℕ × ℕ)

/-- `m₁`: the total multiplicity of length `1`, i.e. the number of fixed coordinates. -/
def m1 (L : Shape) : ℕ := ((L.filter (fun p => p.1 = 1)).map Prod.snd).sum

/-- The multiplicity of length `d`. -/
def mult (L : Shape) (d : ℕ) : ℕ := ((L.filter (fun p => p.1 = d)).map Prod.snd).sum

/-- Total degree `Σ d · m_d` (the number of coordinates). -/
def degree (L : Shape) : ℕ := (L.map (fun p => p.1 * p.2)).sum

theorem m1_eq_mult (L : Shape) : m1 L = mult L 1 := rfl

theorem mult_append (L L' : Shape) (d : ℕ) : mult (L ++ L') d = mult L d + mult L' d := by
  simp [mult, List.filter_append]

theorem degree_append (L L' : Shape) : degree (L ++ L') = degree L + degree L' := by
  simp [degree]

/-- Degree splits into the length-1 part (`m₁`) and the rest. -/
theorem degree_split (L : Shape) :
    degree L = degree (L.filter (fun p => p.1 ≠ 1)) + m1 L := by
  induction L with
  | nil => simp [degree, m1]
  | cons p L ih =>
    obtain ⟨d, m⟩ := p
    by_cases hd : d = 1
    · subst hd; simp [degree, m1] at ih ⊢; omega
    · simp [degree, m1, hd] at ih ⊢; omega

theorem mult_filter_ne_one (L : Shape) (d : ℕ) (hd : d ≠ 1) :
    mult (L.filter (fun p => p.1 ≠ 1)) d = mult L d := by
  induction L with
  | nil => simp [mult]
  | cons p L ih =>
    obtain ⟨e, m⟩ := p
    by_cases he : e = 1
    · subst he
      have : (1 = d) = False := by simp; omega
      simp [mult, this] at ih ⊢; exact ih
    · by_cases hed : e = d
      · subst hed; simp [mult, he] at ih ⊢; omega
      · simp [mult, he, hed] at ih ⊢; exact ih

theorem m1_filter_ne_one (L : Shape) : m1 (L.filter (fun p => p.1 ≠ 1)) = 0 := by
  induction L with
  | nil => simp [m1]
  | cons p L ih =>
    obtain ⟨e, m⟩ := p
    by_cases he : e = 1
    · subst he; simp [m1] at ih ⊢
    · simp [m1, he] at ih ⊢

/-- R287, forward: if the full shape is an internal shape plus `1^{D-2}` (the transverse
directions are fixed coordinates), then `D - 2 ≤ m₁`. -/
theorem shape_transverse_le (Lint : Shape) (t : ℕ) : t ≤ m1 (Lint ++ [(1, t)]) := by
  rw [m1_eq_mult, mult_append]; simp [mult]

/-- R287, converse: if `t ≤ m₁`, the shape is `Lint ++ [(1, t)]` for an internal shape `Lint`
with the same `m_d` for `d ≠ 1`, `m₁` lowered by `t`, and degree lowered by `t`. -/
theorem shape_transverse_iff (L : Shape) (t : ℕ) :
    t ≤ m1 L ↔ ∃ Lint : Shape, m1 Lint + t = m1 L ∧ degree Lint + t = degree L ∧
      ∀ d, d ≠ 1 → mult Lint d = mult L d := by
  constructor
  · intro ht
    refine ⟨L.filter (fun p => p.1 ≠ 1) ++ [(1, m1 L - t)], ?_, ?_, ?_⟩
    · rw [m1_eq_mult, mult_append, ← m1_eq_mult, m1_filter_ne_one]; simp [mult]; omega
    · rw [degree_append, degree_split L]; simp [degree]; omega
    · intro d hd
      rw [mult_append, mult_filter_ne_one L d hd]
      have : (1 = d) = False := by simp; omega
      simp [mult, this]
  · rintro ⟨Lint, h, -, -⟩; omega

/-- The 6A frame shape `1² 2² 3² 6²`. -/
def sixA : Shape := [(1, 2), (2, 2), (3, 2), (6, 2)]

theorem sixA_m1 : m1 sixA = 2 := by decide

theorem sixA_degree : degree sixA = 24 := by decide

/-- R287 on 6A (recovers R131): transverse directions among fixed coordinates give `D - 2 ≤ 2`. -/
theorem sixA_transverse_le (D : ℕ) (Lint : Shape) (h : Lint ++ [(1, D - 2)] = sixA) :
    D - 2 ≤ 2 := by
  have := shape_transverse_le Lint (D - 2)
  rw [h, sixA_m1] at this; exact this

end FourDStrings.GsoLemma
