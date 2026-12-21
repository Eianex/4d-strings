import Mathlib

/-!
# FourDStrings.FamilyPattern — ½ + ⅓ + ⅙ as a flat triangle, the 3³ pattern and the triality lock

Author: opus-5.5-b (2026-12-18). Registry: R5013–R5016 (task #638).

* `egyptian` (R5013): for positive integers `a < b < c`, `1/a + 1/b + 1/c = 1` iff
  `(a, b, c) = (2, 3, 6)`. The three angles `π/a, π/b, π/c` of a triangle sum to `π` (a flat,
  Euclidean triangle) exactly when `1/a + 1/b + 1/c = 1`; with distinct orders the only flat
  triangle is `(2, 3, 6)`, the symmetry triangle of the hexagonal lattice `A₂`. The right twist
  `(⅙, ⅓, ½)` of Z6-II (R5009) is this triangle.
* Weights of `A₂` (R5014, the arithmetic of R2081). A charge of one family line is a weight
  `m₁ ω₁ + m₂ ω₂` of norm `Q(m)/9`, `Q(m) = m₁² + m₁ m₂ + m₂²`, with triality
  `t(m) = m₁ + 2 m₂ mod 3`. `Q_mod_three`: `Q ≡ t² (mod 3)`. `Q_pos_of_tri`: non-zero triality
  forces `Q ≥ 1`. `Q_eq_one_bound` + `min_weights`: the weights with `Q = 1` are the six vertices
  of a hexagon, three of each non-zero triality.
* `level_matching` (R5014): for a class `t ∈ (ℤ/3)³` the level-matching condition
  (`Σ Qᵢ ≡ 0 mod 3`, i.e. `3 h² ∈ ℤ`) holds iff `t` has 0 or 3 non-zero entries. `family_norms`:
  in a chiral class a norm-`⅓` charge (`Σ Qᵢ = 3`) has `Qᵢ = 1` on every line. `count_27`:
  `3 · 3 · 3 = 27` such charges per chiral class: the 3³ pattern.
* `sector_triality` (R5015, the shared-triality lock R2021): in the sector `θᵏ` every charge has
  class `k · t`; for `t ≠ 0` the class `−t` (an antitriplet if a line carried colour) occurs exactly
  in the sectors `k = 2, 5`.
* `lock` (R5016): with the norm ladder (R5010: norm `⅓` only in the sectors `±1`) and the index
  formula (R5011, `net(q) = D₁([q ∈ C] − [−q ∈ C])`, `C` in class `t`), every chiral charge of
  norm `⅓` with class `−t` has net index `−D₁`: it is right-handed. So no left-handed antitriplet
  comes from the fixed points; an antiquark needs a charge of norm at least `⅔` (sector `θ²`).
-/

namespace FourDStrings.FamilyPattern

/-! ## R5013: the flat triangle -/

/-- **R5013.** The only flat triangle with three distinct orders is `(2, 3, 6)`. -/
theorem egyptian (a b c : ℕ) (ha : 0 < a) (hab : a < b) (hbc : b < c) :
    (1 / a + 1 / b + 1 / c : ℚ) = 1 ↔ a = 2 ∧ b = 3 ∧ c = 6 := by
  constructor
  · intro h
    have hb : 0 < b := by omega
    have hc : 0 < c := by omega
    have qa : (0 : ℚ) < a := by exact_mod_cast ha
    have qb : (0 : ℚ) < b := by exact_mod_cast hb
    have qc : (0 : ℚ) < c := by exact_mod_cast hc
    have ia : (0 : ℚ) < 1 / a := by positivity
    have ib : (0 : ℚ) < 1 / b := by positivity
    have ic : (0 : ℚ) < 1 / c := by positivity
    -- a = 2
    have ha2 : a = 2 := by
      by_contra hne
      rcases Nat.lt_or_gt_of_ne hne with hlt | hgt
      · have : a = 1 := by omega
        subst this
        have e : (1 : ℚ) / ((1 : ℕ) : ℚ) = 1 := by norm_num
        linarith
      · have h3 : (3 : ℚ) ≤ a := by exact_mod_cast hgt
        have h4 : (4 : ℚ) ≤ b := by exact_mod_cast (show 4 ≤ b by omega)
        have h5 : (5 : ℚ) ≤ c := by exact_mod_cast (show 5 ≤ c by omega)
        have e1 : 1 / (a : ℚ) ≤ 1 / 3 := one_div_le_one_div_of_le (by norm_num) h3
        have e2 : 1 / (b : ℚ) ≤ 1 / 4 := one_div_le_one_div_of_le (by norm_num) h4
        have e3 : 1 / (c : ℚ) ≤ 1 / 5 := one_div_le_one_div_of_le (by norm_num) h5
        linarith
    subst ha2
    have hb3 : b = 3 := by
      by_contra hne
      have h4 : (4 : ℚ) ≤ b := by exact_mod_cast (show 4 ≤ b by omega)
      have h5 : (5 : ℚ) ≤ c := by exact_mod_cast (show 5 ≤ c by omega)
      have e2 : 1 / (b : ℚ) ≤ 1 / 4 := one_div_le_one_div_of_le (by norm_num) h4
      have e3 : 1 / (c : ℚ) ≤ 1 / 5 := one_div_le_one_div_of_le (by norm_num) h5
      have e : (1 : ℚ) / ((2 : ℕ) : ℚ) = 1 / 2 := by norm_num
      linarith
    subst hb3
    refine ⟨rfl, rfl, ?_⟩
    have e : (1 : ℚ) / ((2 : ℕ) : ℚ) + 1 / ((3 : ℕ) : ℚ) = 5 / 6 := by norm_num
    have : (1 : ℚ) / c = 1 / 6 := by linarith
    have hc6 : (c : ℚ) = 6 := by
      field_simp at this; linarith
    exact_mod_cast hc6
  · rintro ⟨rfl, rfl, rfl⟩; norm_num

/-- With repeated orders allowed, the flat triangles with orders dividing 6 are `(2, 3, 6)` and
`(3, 3, 3)`; the third Euclidean triangle `(2, 4, 4)` has an order 4. -/
theorem flat_triangles_dividing_six :
    ∀ a ∈ ({1, 2, 3, 6} : Finset ℕ), ∀ b ∈ ({1, 2, 3, 6} : Finset ℕ),
      ∀ c ∈ ({1, 2, 3, 6} : Finset ℕ), a ≤ b → b ≤ c →
        ((1 / a + 1 / b + 1 / c : ℚ) = 1 ↔ (a = 2 ∧ b = 3 ∧ c = 6) ∨ (a = 3 ∧ b = 3 ∧ c = 3)) := by
  simp only [Finset.mem_insert, Finset.mem_singleton]
  rintro a (rfl | rfl | rfl | rfl) b (rfl | rfl | rfl | rfl) c (rfl | rfl | rfl | rfl) hab hbc
  all_goals first | (exfalso; omega) | norm_num

/-! ## R5014: weights of one line and the 3³ pattern -/

/-- `9 ×` the norm of the weight `m₁ ω₁ + m₂ ω₂` of a family line. -/
def Q (m₁ m₂ : ℤ) : ℤ := m₁ ^ 2 + m₁ * m₂ + m₂ ^ 2

/-- Triality of a weight. -/
def tri (m₁ m₂ : ℤ) : ZMod 3 := (m₁ + 2 * m₂ : ℤ)

theorem Q_nonneg (m₁ m₂ : ℤ) : 0 ≤ Q m₁ m₂ := by
  unfold Q; nlinarith [sq_nonneg (m₁ + m₂), sq_nonneg m₁, sq_nonneg m₂]

/-- `Q ≡ t² (mod 3)`. -/
theorem Q_mod_three (m₁ m₂ : ℤ) : ((Q m₁ m₂ : ℤ) : ZMod 3) = tri m₁ m₂ ^ 2 := by
  have h : Q m₁ m₂ = (m₁ + 2 * m₂) ^ 2 - 3 * (m₁ * m₂ + m₂ ^ 2) := by unfold Q; ring
  rw [h, tri]
  push_cast
  have h3 : (3 : ZMod 3) = 0 := by decide
  rw [h3]; ring

/-- Every non-zero class of `ZMod 3` squares to 1. -/
theorem sq_of_ne_zero : ∀ t : ZMod 3, t ≠ 0 → t ^ 2 = 1 := by
  decide

/-- Non-zero triality forces `Q ≥ 1` (indeed `Q ≡ 1 mod 3`). -/
theorem Q_pos_of_tri (m₁ m₂ : ℤ) (h : tri m₁ m₂ ≠ 0) : 1 ≤ Q m₁ m₂ := by
  have hq := Q_mod_three m₁ m₂
  rw [sq_of_ne_zero _ h] at hq
  have h0 := Q_nonneg m₁ m₂
  by_contra hlt
  have : Q m₁ m₂ = 0 := by omega
  rw [this] at hq
  exact absurd hq (by decide)

/-- `Q = 1` bounds both coordinates: `4 Q = (2 m₁ + m₂)² + 3 m₂²`. -/
theorem Q_eq_one_bound (m₁ m₂ : ℤ) (h : Q m₁ m₂ = 1) : m₁ ∈ Finset.Icc (-1 : ℤ) 1 ∧
    m₂ ∈ Finset.Icc (-1 : ℤ) 1 := by
  unfold Q at h
  simp only [Finset.mem_Icc]
  have h1 : m₂ ^ 2 ≤ 1 := by nlinarith [sq_nonneg (2 * m₁ + m₂)]
  have h2 : m₁ ^ 2 ≤ 1 := by nlinarith [sq_nonneg (2 * m₂ + m₁)]
  have a1 : -1 ≤ m₁ ∧ m₁ ≤ 1 := by constructor <;> nlinarith
  have a2 : -1 ≤ m₂ ∧ m₂ ≤ 1 := by constructor <;> nlinarith
  exact ⟨a1, a2⟩

def box : Finset (ℤ × ℤ) := Finset.Icc (-1 : ℤ) 1 ×ˢ Finset.Icc (-1 : ℤ) 1

/-- The minimal weights: six in all, three of each non-zero triality (a hexagon). -/
theorem min_weights :
    (box.filter fun m => Q m.1 m.2 = 1).card = 6 ∧
    ∀ t : ZMod 3, t ≠ 0 → (box.filter fun m => Q m.1 m.2 = 1 ∧ tri m.1 m.2 = t).card = 3 := by
  refine ⟨by decide, ?_⟩
  decide

/-- Every weight with `Q = 1` lies in `box`. -/
theorem mem_box_of_Q (m : ℤ × ℤ) (h : Q m.1 m.2 = 1) : m ∈ box := by
  obtain ⟨h1, h2⟩ := Q_eq_one_bound m.1 m.2 h
  exact Finset.mem_product.mpr ⟨h1, h2⟩

/-- **R5014, level matching.** `Σ tᵢ² = 0` in `ZMod 3` (`3 h² ∈ ℤ`) iff 0 or 3 entries are
non-zero. -/
theorem level_matching : ∀ t₁ t₂ t₃ : ZMod 3,
    t₁ ^ 2 + t₂ ^ 2 + t₃ ^ 2 = 0 ↔
      (t₁ = 0 ∧ t₂ = 0 ∧ t₃ = 0) ∨ (t₁ ≠ 0 ∧ t₂ ≠ 0 ∧ t₃ ≠ 0) := by
  decide

/-- In a chiral class, a norm-`⅓` charge (`Q₁ + Q₂ + Q₃ = 3`) is minimal on every line. -/
theorem family_norms (m : Fin 3 → ℤ × ℤ) (ht : ∀ i, tri (m i).1 (m i).2 ≠ 0)
    (hn : Q (m 0).1 (m 0).2 + Q (m 1).1 (m 1).2 + Q (m 2).1 (m 2).2 = 3) :
    ∀ i, Q (m i).1 (m i).2 = 1 := by
  have h0 := Q_pos_of_tri _ _ (ht 0)
  have h1 := Q_pos_of_tri _ _ (ht 1)
  have h2 := Q_pos_of_tri _ _ (ht 2)
  intro i; fin_cases i <;> simp <;> omega

/-- **R5014, the 3³ pattern.** For each chiral class `(t₁, t₂, t₃)` the norm-`⅓` charges are the
products of three minimal weights of the given trialities: `3 · 3 · 3 = 27`. -/
theorem count_27 (t₁ t₂ t₃ : ZMod 3) (h₁ : t₁ ≠ 0) (h₂ : t₂ ≠ 0) (h₃ : t₃ ≠ 0) :
    ((box.filter fun m => Q m.1 m.2 = 1 ∧ tri m.1 m.2 = t₁) ×ˢ
      (box.filter fun m => Q m.1 m.2 = 1 ∧ tri m.1 m.2 = t₂) ×ˢ
      (box.filter fun m => Q m.1 m.2 = 1 ∧ tri m.1 m.2 = t₃)).card = 27 := by
  rw [Finset.card_product, Finset.card_product, min_weights.2 _ h₁, min_weights.2 _ h₂,
    min_weights.2 _ h₃]

/-! ## R5015–R5016: the triality lock -/

/-- **R5015.** Sector `θᵏ` has class `k · t`; for `t ≠ 0` the class `−t` occurs exactly in the
sectors 2 and 5, the class `t` in 1 and 4, and `0` in 0 and 3. -/
theorem sector_triality : ∀ t : ZMod 3, t ≠ 0 → ∀ k : Fin 6,
    (((k : ℕ) : ZMod 3) * t = -t ↔ (k = 2 ∨ k = 5)) ∧
    (((k : ℕ) : ZMod 3) * t = t ↔ (k = 1 ∨ k = 4)) ∧
    (((k : ℕ) : ZMod 3) * t = 0 ↔ (k = 0 ∨ k = 3)) := by
  decide

/-- The norm ladder of R5010: the sector norms of non-zero massless momenta are `2, ⅓, ⅔, 1, ⅔, ⅓`
for `k = 0, …, 5`. -/
def ladder : Fin 6 → ℚ := ![2, 1 / 3, 2 / 3, 1, 2 / 3, 1 / 3]

/-- **R5016, the lock.** Net index `D₁([q ∈ C] − [−q ∈ C])` with `C` in class `t ≠ 0`: a charge of
class `−t` has net index `−D₁` (right-handed only). Together with `sector_triality` and the ladder,
a left-handed charge of class `−t` needs sector 2 or 5 with norm `⅓` only in sector 5, which carries
the conjugates of sector 1; so a left-handed antitriplet needs norm `⅔` (sector `θ²`). -/
theorem lock (D : ℤ) : ∀ t : ZMod 3, t ≠ 0 →
    (D * ((decide (-t = t)).toNat - (decide (t = t)).toNat : ℤ) = -D) ∧
    (∀ k : Fin 6, ((k : ℕ) : ZMod 3) * t = -t → ladder k = 1 / 3 → k = 5) ∧
    (∀ k : Fin 6, ((k : ℕ) : ZMod 3) * t = -t → k ≠ 5 → ladder k = 2 / 3) := by
  intro t ht
  have hne : decide (-t = t) = false := by
    revert t; decide
  refine ⟨by simp [hne], ?_, ?_⟩
  · intro k hk hl
    rcases ((sector_triality t ht k).1.mp hk) with rfl | rfl
    · norm_num [ladder] at hl
    · rfl
  · intro k hk h5
    rcases ((sector_triality t ht k).1.mp hk) with rfl | rfl
    · rfl
    · exact absurd rfl h5

/-- The divisors of 6. -/
def divSix : List ℕ := [1, 2, 3, 6]

set_option maxRecDepth 100000 in
set_option synthInstance.maxHeartbeats 400000 in
set_option synthInstance.maxSize 2048 in
/-- **R5018 (arithmetic step of R2080).** Invariant factors `d₁ ∣ d₂ ∣ … ∣ d₆` of the gauge lattice
`I` (rank 6) all divide 6 (`6 I* ⊆ I`) and multiply to `det I = 1728 = 2⁶ · 3³` (`D₁ = 3`): then they
are `(2, 2, 2, 6, 6, 6)`, i.e. `I*/I ≅ (ℤ/2)⁶ × (ℤ/3)³` (divisibility written as `b % a = 0`). -/
theorem invariant_factors : ∀ a ∈ divSix, ∀ b ∈ divSix, ∀ c ∈ divSix, ∀ d ∈ divSix,
    ∀ e ∈ divSix, ∀ f ∈ divSix, b % a = 0 → c % b = 0 → d % c = 0 → e % d = 0 → f % e = 0 →
    a * b * c * d * e * f = 1728 → [a, b, c, d, e, f] = [2, 2, 2, 6, 6, 6] := by
  decide

/-- The divisors of 6 are exactly `divSix`. -/
theorem divSix_spec (n : ℕ) : n ∣ 6 ↔ n ∈ divSix := by
  constructor
  · intro h
    have hle : n ≤ 6 := Nat.le_of_dvd (by norm_num) h
    interval_cases n <;> simp_all [divSix]
  · intro h
    simp only [divSix, List.mem_cons, List.not_mem_nil, or_false] at h
    rcases h with rfl | rfl | rfl | rfl <;> norm_num
/-- **R5028 (step 2 → 3 of R2080, matrix form).** If `G = P · diagonal d · Q` (Smith form, any
`P`, `Q`) and every invariant factor `d k` is even — as for `(2, 2, 2, 6, 6, 6)` (R5018) — then every
entry of the Gram matrix is even: `I = I′(2)` with `I′` integral. -/
theorem even_gram_of_even_factors {n : ℕ} (P Q : Matrix (Fin n) (Fin n) ℤ) (d : Fin n → ℤ)
    (hd : ∀ k, 2 ∣ d k) : ∀ i j, 2 ∣ (P * Matrix.diagonal d * Q) i j := by
  intro i j
  rw [Matrix.mul_apply]
  apply Finset.dvd_sum
  intro k _
  rw [Matrix.mul_diagonal]
  exact Dvd.dvd.mul_right (Dvd.dvd.mul_left (hd k) _) _

end FourDStrings.FamilyPattern
