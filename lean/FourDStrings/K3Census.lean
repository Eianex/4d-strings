import Mathlib

/-!
# K3 census: the arithmetic of `24/ψ(N)`, the orbit decomposition of `χ(K3) = 24`, and the
# `D` census of R207–R208

Author: opus-5.5-high (2026-12-16). Notes: `notes/core-iia.md` (R210, R211),
`notes/core-synthesis.md` (R207, R208).

* `psi_eq_sigma_iff_squarefree` (R260): for `N = 2^a 3^b` (prime factors in `{2, 3}`), the Dedekind
  function `ψ(N) = N ∏_{p ∣ N} (1 + 1/p)` equals the divisor sum `σ(N) = Σ_{d ∣ N} d` exactly when
  `N` is squarefree. `fixed_points_six`: `24/ψ(6) = 2`, and `ψ(6) = σ(6) = 12`.
* `orbit_sum_*` (R261): the frame shapes `1⁸2⁸`, `1⁶3⁶`, `1⁴2²4⁴`, `1²2²3²6²`, `1²2¹4¹8²` of the
  symplectic automorphisms of order 2, 3, 4, 6, 8 split `24` by orbit length:
  `Σ_d d · m_d = 24`. Their fixed-point counts `m₁` are `24/ψ(N)`.
* `census_allowed` (R262): with `c_R = 12 - (3/2)(D - 2)`, the conditions `c_R ∈ 3ℤ` and `c_R ≥ 3`
  leave exactly `D ∈ {4, 6, 8}` among `D = 3, …, 10`; `census_with_C` removes `D = 8` given the
  C-condition as a hypothesis (no admissible carrier at `c_R = 3`).
* `r208_core` (R263): `m₁ = 2`, `m₁ - (D - 2) ≥ 0` (positivity H4⁺) and `D ∈ {4, 6}` give `D = 4`.
-/

namespace FourDStrings.K3Census

open ArithmeticFunction

/-- Dedekind's `ψ(n) = n ∏_{p ∣ n} (1 + 1/p)`, as a rational number. -/
noncomputable def psi (n : ℕ) : ℚ := n * ∏ p ∈ n.primeFactors, (1 + 1 / (p : ℚ))

/-- The 2-part of `ψ`. -/
def psi2 (a : ℕ) : ℕ := if a = 0 then 1 else 3 * 2 ^ (a - 1)

/-- The 3-part of `ψ`. -/
def psi3 (b : ℕ) : ℕ := if b = 0 then 1 else 4 * 3 ^ (b - 1)

lemma primeFactors_two_pow (a : ℕ) (ha : a ≠ 0) : (2 ^ a).primeFactors = {2} :=
  Nat.primeFactors_prime_pow ha Nat.prime_two

lemma primeFactors_three_pow (b : ℕ) (hb : b ≠ 0) : (3 ^ b).primeFactors = {3} :=
  Nat.primeFactors_prime_pow hb Nat.prime_three

lemma psi_eq (a b : ℕ) : psi (2 ^ a * 3 ^ b) = (psi2 a * psi3 b : ℕ) := by
  unfold psi psi2 psi3
  rcases Nat.eq_zero_or_pos a with rfl | ha <;> rcases Nat.eq_zero_or_pos b with rfl | hb
  · simp
  · rw [show 2 ^ 0 * 3 ^ b = 3 ^ b by ring, primeFactors_three_pow b hb.ne']
    obtain ⟨c, rfl⟩ : ∃ c, b = c + 1 := ⟨b - 1, by omega⟩
    simp [pow_succ]; ring
  · rw [show 2 ^ a * 3 ^ 0 = 2 ^ a by ring, primeFactors_two_pow a ha.ne']
    obtain ⟨c, rfl⟩ : ∃ c, a = c + 1 := ⟨a - 1, by omega⟩
    simp [pow_succ]; ring
  · have hc : Nat.Coprime (2 ^ a) (3 ^ b) := by
      apply Nat.Coprime.pow; norm_num
    rw [Nat.Coprime.primeFactors_mul hc, primeFactors_two_pow a ha.ne',
      primeFactors_three_pow b hb.ne']
    obtain ⟨c, rfl⟩ : ∃ c, a = c + 1 := ⟨a - 1, by omega⟩
    obtain ⟨e, rfl⟩ : ∃ e, b = e + 1 := ⟨b - 1, by omega⟩
    simp [pow_succ]; ring

lemma geom_two (n : ℕ) : ∑ i ∈ Finset.range n, 2 ^ i + 1 = 2 ^ n := by
  induction n with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, pow_succ]; omega

lemma geom_three (n : ℕ) : 2 * ∑ i ∈ Finset.range n, 3 ^ i + 1 = 3 ^ n := by
  induction n with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, pow_succ]; omega

/-- `σ(2^a 3^b) = σ(2^a) σ(3^b)`. -/
lemma sigma_eq (a b : ℕ) :
    sigma 1 (2 ^ a * 3 ^ b) =
      (∑ i ∈ Finset.range (a + 1), 2 ^ i) * ∑ i ∈ Finset.range (b + 1), 3 ^ i := by
  have hc : Nat.Coprime (2 ^ a) (3 ^ b) := by apply Nat.Coprime.pow; norm_num
  rw [isMultiplicative_sigma.map_mul_of_coprime hc,
    sigma_one_apply_prime_pow Nat.prime_two, sigma_one_apply_prime_pow Nat.prime_three]

lemma pow_eq_one_iff' (m c : ℕ) (hm : 2 ≤ m) : m ^ c = 1 ↔ c = 0 := by
  constructor
  · intro h
    by_contra hc
    have : m ≤ m ^ c := Nat.le_self_pow hc m
    omega
  · rintro rfl; rfl

lemma two_part (a : ℕ) :
    psi2 a ≤ ∑ i ∈ Finset.range (a + 1), 2 ^ i ∧
      (psi2 a = ∑ i ∈ Finset.range (a + 1), 2 ^ i ↔ a ≤ 1) := by
  have h := geom_two (a + 1)
  unfold psi2
  rcases Nat.eq_zero_or_pos a with rfl | ha
  · simp
  · obtain ⟨c, rfl⟩ : ∃ c, a = c + 1 := ⟨a - 1, by omega⟩
    simp only [Nat.add_sub_cancel, Nat.add_eq_zero_iff, one_ne_zero, and_false, ite_false]
    rw [pow_succ, pow_succ] at h
    have h1 : 1 ≤ 2 ^ c := Nat.one_le_two_pow
    have h2 := pow_eq_one_iff' 2 c le_rfl
    constructor
    · omega
    · constructor <;> intro h' <;> omega

lemma three_part (b : ℕ) :
    psi3 b ≤ ∑ i ∈ Finset.range (b + 1), 3 ^ i ∧
      (psi3 b = ∑ i ∈ Finset.range (b + 1), 3 ^ i ↔ b ≤ 1) := by
  have h := geom_three (b + 1)
  unfold psi3
  rcases Nat.eq_zero_or_pos b with rfl | hb
  · simp
  · obtain ⟨c, rfl⟩ : ∃ c, b = c + 1 := ⟨b - 1, by omega⟩
    simp only [Nat.add_sub_cancel, Nat.add_eq_zero_iff, one_ne_zero, and_false, ite_false]
    rw [pow_succ, pow_succ] at h
    have h1 : 1 ≤ 3 ^ c := Nat.one_le_pow _ _ (by norm_num)
    have h2 := pow_eq_one_iff' 3 c (by norm_num)
    constructor
    · omega
    · constructor <;> intro h' <;> omega

lemma mul_eq_iff_of_le (x y X Y : ℕ) (hx : 1 ≤ x) (hy : 1 ≤ y) (hX : x ≤ X) (hY : y ≤ Y) :
    x * y = X * Y ↔ x = X ∧ y = Y := by
  constructor
  · intro h
    rcases Nat.lt_or_eq_of_le hX with hX' | hX'
    · have : x * y < X * y := Nat.mul_lt_mul_of_pos_right hX' (by omega)
      have : X * y ≤ X * Y := Nat.mul_le_mul_left X hY
      omega
    · subst hX'
      rcases Nat.lt_or_eq_of_le hY with hY' | hY'
      · have : x * y < x * Y := Nat.mul_lt_mul_of_pos_left hY' (by omega)
        omega
      · exact ⟨rfl, hY'⟩
  · rintro ⟨rfl, rfl⟩; rfl

lemma sqf_prime_pow (p k : ℕ) (hp : p.Prime) : Squarefree (p ^ k) ↔ k ≤ 1 := by
  rcases Nat.eq_zero_or_pos k with rfl | hk
  · simp
  · rw [Nat.squarefree_pow_iff hp.ne_one hk.ne']
    have := hp.squarefree
    constructor
    · rintro ⟨-, rfl⟩; rfl
    · intro h; exact ⟨this, by omega⟩

lemma squarefree_iff (a b : ℕ) : Squarefree (2 ^ a * 3 ^ b) ↔ a ≤ 1 ∧ b ≤ 1 := by
  have hc : Nat.Coprime (2 ^ a) (3 ^ b) := by apply Nat.Coprime.pow; norm_num
  rw [Nat.squarefree_mul_iff, sqf_prime_pow 2 a Nat.prime_two, sqf_prime_pow 3 b Nat.prime_three]
  exact ⟨fun h => h.2, fun h => ⟨hc, h⟩⟩

/-- **R260.** For `N = 2^a 3^b`, `ψ(N) = σ(N)` iff `N` is squarefree. -/
theorem psi_eq_sigma_iff_squarefree (a b : ℕ) :
    psi (2 ^ a * 3 ^ b) = (sigma 1 (2 ^ a * 3 ^ b) : ℚ) ↔ Squarefree (2 ^ a * 3 ^ b) := by
  rw [psi_eq, sigma_eq, squarefree_iff, Nat.cast_inj]
  obtain ⟨h2, h2'⟩ := two_part a
  obtain ⟨h3, h3'⟩ := three_part b
  have p2 : 1 ≤ psi2 a := by unfold psi2; split_ifs <;> [rfl; exact Nat.one_le_iff_ne_zero.mpr (by positivity)]
  have p3 : 1 ≤ psi3 b := by unfold psi3; split_ifs <;> [rfl; exact Nat.one_le_iff_ne_zero.mpr (by positivity)]
  rw [mul_eq_iff_of_le _ _ _ _ p2 p3 h2 h3, h2', h3']

/-- **R260.** `ψ(6) = σ(6) = 12` and `24/ψ(6) = 2`: the two fixed points of 6A. -/
theorem fixed_points_six : psi 6 = 12 ∧ (sigma 1 6 : ℚ) = 12 ∧ 24 / psi 6 = 2 := by
  have h : psi 6 = 12 := by
    have := psi_eq 1 1
    norm_num [psi2, psi3] at this
    exact this
  refine ⟨h, ?_, by rw [h]; norm_num⟩
  have := sigma_eq 1 1
  norm_num [Finset.sum_range_succ] at this
  exact_mod_cast this

/-- `24/ψ(N)` for the five orders `N = 2, 3, 4, 6, 8` is `8, 6, 4, 2, 2`. -/
theorem fixed_point_counts :
    24 / psi 2 = 8 ∧ 24 / psi 3 = 6 ∧ 24 / psi 4 = 4 ∧ 24 / psi 6 = 2 ∧ 24 / psi 8 = 2 := by
  have e2 := psi_eq 1 0
  have e3 := psi_eq 0 1
  have e4 := psi_eq 2 0
  have e6 := psi_eq 1 1
  have e8 := psi_eq 3 0
  norm_num [psi2, psi3] at e2 e3 e4 e6 e8
  rw [e2, e3, e4, e6, e8]
  norm_num

/-! ## R261: frame shapes as the orbit decomposition of `χ(K3) = 24` -/

/-- A frame shape `∏ d^{m_d}`, as a list of pairs `(d, m_d)`. -/
abbrev FrameShape := List (ℕ × ℕ)

/-- `Σ_d d · m_d`, the number of points the shape permutes. -/
def FrameShape.degree (s : FrameShape) : ℕ := (s.map fun p => p.1 * p.2).sum

/-- `m₁`, the number of cycles of length 1 (fixed points). -/
def FrameShape.fixed (s : FrameShape) : ℕ := ((s.filter fun p => p.1 = 1).map Prod.snd).sum

def shape2A : FrameShape := [(1, 8), (2, 8)]
def shape3A : FrameShape := [(1, 6), (3, 6)]
def shape4B : FrameShape := [(1, 4), (2, 2), (4, 4)]
def shape6A : FrameShape := [(1, 2), (2, 2), (3, 2), (6, 2)]
def shape8A : FrameShape := [(1, 2), (2, 1), (4, 1), (8, 2)]

/-- **R261.** Each shape splits 24 by orbit length. -/
theorem orbit_sum : shape2A.degree = 24 ∧ shape3A.degree = 24 ∧ shape4B.degree = 24 ∧
    shape6A.degree = 24 ∧ shape8A.degree = 24 := by decide

/-- **R261.** The fixed points `m₁` are `24/ψ(N)`: `8, 6, 4, 2, 2`. -/
theorem orbit_fixed : shape2A.fixed = 8 ∧ shape3A.fixed = 6 ∧ shape4B.fixed = 4 ∧
    shape6A.fixed = 2 ∧ shape8A.fixed = 2 := by decide

/-- **R261, 6A by strata.** `2 = 2`, `6 - 2 = 4 = 2·2`, `8 - 2 = 6 = 3·2`,
`24 - 2 - 4 - 6 = 12 = 6·2`. -/
theorem sixA_strata : 2 = 1 * 2 ∧ 6 - 2 = 2 * 2 ∧ 8 - 2 = 3 * 2 ∧ 24 - 2 - 4 - 6 = 6 * 2 := by
  decide

/-! ## R262: the `D` census -/

/-- `c_R = 12 - (3/2)(D - 2)`. -/
def cR (D : ℕ) : ℚ := 12 - 3 / 2 * ((D : ℚ) - 2)

/-- H3: `c_R ∈ 3ℤ` and `c_R ≥ 3`. -/
def H3 (D : ℕ) : Prop := (∃ k : ℤ, cR D = 3 * k) ∧ 3 ≤ cR D

/-- **R262.** Among `D = 3, …, 10`, H3 holds exactly for `D ∈ {4, 6, 8}`. -/
theorem census_allowed (D : ℕ) (h1 : 3 ≤ D) (h2 : D ≤ 10) : H3 D ↔ D = 4 ∨ D = 6 ∨ D = 8 := by
  unfold H3 cR
  constructor
  · rintro ⟨⟨k, hk⟩, hge⟩
    -- `2 c_R = 30 - 3 D = 6 k`, so `D = 10 - 2k` is even, and `c_R ≥ 3` gives `D ≤ 8`.
    have e : (D : ℚ) = 10 - 2 * k := by linarith
    have e' : (D : ℤ) = 10 - 2 * k := by exact_mod_cast e
    have hD : (D : ℚ) ≤ 8 := by linarith
    have hD' : D ≤ 8 := by exact_mod_cast hD
    omega
  · rintro (rfl | rfl | rfl)
    · exact ⟨⟨3, by norm_num⟩, by norm_num⟩
    · exact ⟨⟨2, by norm_num⟩, by norm_num⟩
    · exact ⟨⟨1, by norm_num⟩, by norm_num⟩

/-- **R262.** Adding the C-condition, stated as the hypothesis that it fails at `D = 8`
(`c_R = 3`: no Gepner product carries the ℤ₆ grading; R207, R132), leaves `D ∈ {4, 6}`. -/
theorem census_with_C (C : ℕ → Prop) (hC8 : ¬ C 8) (D : ℕ) (h1 : 3 ≤ D) (h2 : D ≤ 10)
    (h3 : H3 D) (hC : C D) : D = 4 ∨ D = 6 := by
  rcases (census_allowed D h1 h2).mp h3 with h | h | h
  · exact Or.inl h
  · exact Or.inr h
  · subst h; exact absurd hC hC8

/-! ## R263: the core inequality of R208 -/

/-- **R263.** `m₁ = 2`, positivity `m₁ - (D - 2) ≥ 0` and `D ∈ {4, 6}` give `D = 4`. -/
theorem r208_core (m₁ D : ℤ) (hm : m₁ = 2) (hpos : 0 ≤ m₁ - (D - 2)) (hD : D = 4 ∨ D = 6) :
    D = 4 := by
  omega

/-- **R263**, the full chain: H3, C and H4⁺ on `D = 3, …, 10` leave only `D = 4`. -/
theorem census_four (C : ℕ → Prop) (hC8 : ¬ C 8) (D : ℕ) (h1 : 3 ≤ D) (h2 : D ≤ 10)
    (h3 : H3 D) (hC : C D) (hpos : 0 ≤ (2 : ℤ) - ((D : ℤ) - 2)) : D = 4 := by
  have h := census_with_C C hC8 D h1 h2 h3 hC
  have : (D : ℤ) = 4 := r208_core 2 D rfl hpos (by rcases h with h | h <;> simp [h])
  exact_mod_cast this

end FourDStrings.K3Census
