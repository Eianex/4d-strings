import Mathlib

/-!
# FourDStrings.FrontB2 — the dual Z₆ of a Leech orbifold cannot be the Standard Model Z₆

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-2.md` (R1210–R1217).
Python twin: `src/strings4d/front_b2.py`.

An inner automorphism of finite order of a simple Lie algebra is given by Kac coordinates
`s i ≥ 0` on the nodes of the affine Dynkin diagram, with marks `a i ≥ 1`; its order is
`∑ a i * s i` and its fixed subalgebra is abelian exactly when every `s i ≥ 1`
(Kac, *Infinite dimensional Lie algebras*, ch. 8; literature). This file proves the arithmetic:

* `coxeter_le_order`: if every `s i ≥ 1`, the order is at least `∑ a i` (the Coxeter number);
* `principal_of_eq`: equality forces every `s i = 1` (the principal element `ρ/h`).

For `su(6)` (six marks equal to 1) an order-6 automorphism with abelian fixed algebra is therefore
the principal one, `kac_su6_principal`. The Standard Model element `exp(2πiY)` of `SU(6)` has Kac
coordinates `(2,0,0,1,0,3)`: it has zeros, so its fixed algebra is not abelian
(`hypercharge_not_abelian`); its fixed dimension is `3² + 2² + 1² − 1 = 13` against `5`.
The three non-zero labels are `6·(1/3, 1/6, 1/2)`: the arcs between the three eigenvalue clusters
add up as `1/2 + 1/3 + 1/6 = 1` (`hypercharge_arcs`).

K3 side (Nikulin–Mukai, as stated in Huybrechts, *Lectures on K3 surfaces*, ch. 15, Cor. 1.5 and
the proof of Cor. 1.8): `24 + ∑_{i=1}^{5} |Fix(f^i)| = 6 · dim H*(X)^f` for order 6 reads
`24 + 2 + 6 + 8 + 6 + 2 = 6 · 8`, eight = the number of cycles of 1²2²3²6² (`k3_order_six`).
-/

namespace FourDStrings.FrontB2

open Finset

theorem coxeter_le_order {n : ℕ} (a s : Fin n → ℕ) (hs : ∀ i, 1 ≤ s i) :
    ∑ i, a i ≤ ∑ i, a i * s i :=
  Finset.sum_le_sum fun i _ => by
    have := hs i
    nlinarith

theorem principal_of_eq {n : ℕ} (a s : Fin n → ℕ) (ha : ∀ i, 1 ≤ a i) (hs : ∀ i, 1 ≤ s i)
    (h : ∑ i, a i * s i = ∑ i, a i) : ∀ i, s i = 1 := by
  have hle : ∀ i ∈ (univ : Finset (Fin n)), a i ≤ a i * s i := fun i _ => by
    have := hs i
    nlinarith
  have hall := (Finset.sum_eq_sum_iff_of_le hle).1 h.symm
  intro i
  have hi : a i * 1 = a i * s i := by simpa using hall i (mem_univ i)
  exact (Nat.eq_of_mul_eq_mul_left (ha i) hi).symm

/-- In `su(6)` (all six affine marks equal to 1) an order-6 automorphism with abelian fixed
algebra has all Kac labels equal to 1: it is the principal (regular) grading. -/
theorem kac_su6_principal (s : Fin 6 → ℕ) (hs : ∀ i, 1 ≤ s i) (h : ∑ i, s i = 6) :
    ∀ i, s i = 1 := by
  have := principal_of_eq (fun _ => 1) s (fun _ => le_rfl) hs (by simpa using h)
  exact this

/-- Kac coordinates of the Standard Model element `exp(2πiY)` in `SU(6)`. -/
def hyperchargeKac : Fin 6 → ℕ := ![2, 0, 0, 1, 0, 3]

theorem hypercharge_order : ∑ i, hyperchargeKac i = 6 := by decide

theorem hypercharge_not_abelian : ¬ ∀ i, 1 ≤ hyperchargeKac i := by
  intro h
  have := h 1
  simp [hyperchargeKac] at this

theorem fixed_dims : 3 ^ 2 + 2 ^ 2 + 1 ^ 2 - 1 = 13 ∧ 6 * 1 ^ 2 - 1 = 5 := by norm_num

theorem hypercharge_arcs : (2 : ℚ) / 6 + 1 / 6 + 3 / 6 = 1 ∧ (2 : ℚ) / 6 = 1 / 3 ∧
    (3 : ℚ) / 6 = 1 / 2 := by norm_num

theorem k3_order_six : 24 + 2 + 6 + 8 + 6 + 2 = 6 * 8 := by norm_num

end FourDStrings.FrontB2
