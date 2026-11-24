/-
  crimlab: inst/lean/Nr6.lean

  Own-formula theorems for a function that had a general fact only.

    * pswppod(): the composite Simpson rule of the code on npts = 2m + 1
      points of the track spacing S, (v_0 + v_2m + 4 sum odd + 2 sum even)
      h/3/S with h = S/(2m), averages a constant exactly, and with every
      point's detection probability 1 - prod(1 - p) in [0, 1] the reported
      probability of detection lies in [0, 1].
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Nr6

open Finset

/-- pswppod(): the Simpson weights of the code average a constant exactly:
(1 + 1 + 4 m + 2 (m - 1)) h / 3 / S = 1 with h = S/(2m). -/
theorem simp_const (m : ℕ) (hm : 1 ≤ m) (S : ℝ) (hS : 0 < S) :
    (1 + 1 + 4 * (m : ℝ) + 2 * ((m : ℝ) - 1)) * (S / (2 * m)) / 3 / S = 1 := by
  have h1 : (1 : ℝ) ≤ m := by exact_mod_cast hm
  have h2 : (m : ℝ) ≠ 0 := by positivity
  field_simp
  ring

/-- pswppod(): a point's detection 1 - prod_k (1 - p_k) over the tracks
lies in [0, 1] when every p_k does. -/
theorem det_mem {T : ℕ} (p : Fin T → ℝ) (h0 : ∀ k, 0 ≤ p k) (h1 : ∀ k, p k ≤ 1) :
    0 ≤ 1 - ∏ k, (1 - p k) ∧ 1 - ∏ k, (1 - p k) ≤ 1 := by
  have a := prod_nonneg fun k (_ : k ∈ univ) => (by linarith [h1 k] : 0 ≤ 1 - p k)
  have b := prod_le_one₀ (s := univ) (fun k _ => (by linarith [h1 k] : 0 ≤ 1 - p k))
    (fun k _ => (by linarith [h0 k] : 1 - p k ≤ 1))
  constructor <;> linarith

/-- pswppod(): with the end values a, b, the m odd and m - 1 even interior
values all in [0, 1], the Simpson average lies in [0, 1]. -/
theorem simp_mem (m : ℕ) (hm : 1 ≤ m) (S : ℝ) (hS : 0 < S) (a b : ℝ) (o : Fin m → ℝ) (e : Fin (m - 1) → ℝ)
    (ha : 0 ≤ a ∧ a ≤ 1) (hb : 0 ≤ b ∧ b ≤ 1) (ho : ∀ i, 0 ≤ o i ∧ o i ≤ 1) (he : ∀ i, 0 ≤ e i ∧ e i ≤ 1) :
    0 ≤ (a + b + 4 * ∑ i, o i + 2 * ∑ i, e i) * (S / (2 * m)) / 3 / S ∧
      (a + b + 4 * ∑ i, o i + 2 * ∑ i, e i) * (S / (2 * m)) / 3 / S ≤ 1 := by
  have hm' : (0 : ℝ) < m := by exact_mod_cast hm
  have hc : 0 < (S / (2 * m)) / 3 / S := by positivity
  have so0 : 0 ≤ ∑ i, o i := sum_nonneg fun i _ => (ho i).1
  have se0 : 0 ≤ ∑ i, e i := sum_nonneg fun i _ => (he i).1
  have so1 : ∑ i, o i ≤ m := by
    have := sum_le_sum fun i (_ : i ∈ univ) => (ho i).2
    simpa using this
  have se1 : ∑ i, e i ≤ ((m : ℝ) - 1) := by
    have := sum_le_sum fun i (_ : i ∈ univ) => (he i).2
    simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one] at this
    rwa [Nat.cast_sub hm, Nat.cast_one] at this
  have key := simp_const m hm S hS
  rw [mul_div_assoc, mul_div_assoc] at key ⊢
  constructor
  · exact mul_nonneg (by linarith [ha.1, hb.1]) hc.le
  · calc (a + b + 4 * ∑ i, o i + 2 * ∑ i, e i) * (S / (2 * m) / 3 / S)
        ≤ (1 + 1 + 4 * (m : ℝ) + 2 * ((m : ℝ) - 1)) * (S / (2 * m) / 3 / S) := by
          apply mul_le_mul_of_nonneg_right _ (by positivity)
          linarith [ha.2, hb.2]
      _ = 1 := by rw [← key]; ring

end Crimlab.Nr6
