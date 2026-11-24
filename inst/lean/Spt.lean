/-
  crimlab: inst/lean/Spt.lean

  Point-pattern and place formulas, read from the C kernels (morsta(),
  qdrtst(), wdqx(), hitscr(), jtacc(), crchyp()).

    * morsta(): Morisita's index n (sum x^2 - sum x) / ((sum x)^2 - sum x)
      is n when all events fall in one quadrat and n (c - 1) / (n c - 1)
      when every quadrat holds c.
    * qdrtst(): the quadrat chi-square sum (c - e)^2 / e with e = N / q is
      sum c^2 / e - N.
    * wdqx(): the net effect (a0 g - a1) + (b0 g - b1), g = c1 / c0, is
      -c1 (sm + bdm) with sm, bdm the control-adjusted changes; WDQ = bdm /
      sm is 0 when the buffer changed like the control.
    * hitscr(): the hit score 100 a / n is at most the score with ties,
      100 (a + t) / n, which is at most 100.
    * jtacc(): fewer than n cells have a probability above the home cell's,
      so the search cost (gt + 1) / n lies in (0, 1].
    * crchyp(): both ends of the farthest pair lie on the circle centred at
      their midpoint with radius half their distance.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Spt

open Finset

/-- morsta(): Morisita's index from n, s = sum x and s2 = sum x^2. -/
def mor (n s s2 : ℝ) : ℝ := n * (s2 - s) / (s * s - s)

/-- morsta(): all s events in one quadrat (s2 = s^2) give the index n. -/
theorem mor_clumped (n s : ℝ) (hs : s * s - s ≠ 0) : mor n s (s ^ 2) = n := by
  unfold mor
  rw [show s ^ 2 - s = s * s - s by ring, mul_div_assoc, div_self hs, mul_one]

/-- morsta(): c events in each of n quadrats give n (c - 1) / (n c - 1). -/
theorem mor_uniform (n c : ℝ) (hn : n ≠ 0) (hc : c ≠ 0) (h : n * c - 1 ≠ 0) :
    mor n (n * c) (n * c ^ 2) = n * (c - 1) / (n * c - 1) := by
  unfold mor
  rw [div_eq_div_iff (by
    have : n * c * (n * c) - n * c = n * c * (n * c - 1) := by ring
    rw [this]; exact mul_ne_zero (mul_ne_zero hn hc) h) h]
  ring

/-- qdrtst(): the chi-square of q quadrat counts summing to N, expected
e = N / q each, is sum c^2 / e - N. -/
theorem chi_closed {q : ℕ} (c : Fin q → ℝ) (e N : ℝ) (he : e ≠ 0) (hN : ∑ k, c k = N)
    (hq : (q : ℝ) * e = N) : ∑ k, (c k - e) ^ 2 / e = ∑ k, c k ^ 2 / e - N := by
  have h1 : ∀ k, (c k - e) ^ 2 / e = c k ^ 2 / e - 2 * c k + e := fun k => by
    field_simp; ring
  simp_rw [h1, sum_add_distrib, sum_sub_distrib, ← mul_sum, hN, sum_const, card_univ,
    Fintype.card_fin, nsmul_eq_mul, hq]
  ring

/-- wdqx(): the net effect in counts is -c1 times the sum of the
control-adjusted changes of the area and the buffer. -/
theorem net_eq (a0 a1 b0 b1 c0 c1 : ℝ) (h0 : c0 ≠ 0) (h1 : c1 ≠ 0) :
    (a0 * (c1 / c0) - a1) + (b0 * (c1 / c0) - b1) =
      -c1 * ((a1 / c1 - a0 / c0) + (b1 / c1 - b0 / c0)) := by
  field_simp; ring

/-- wdqx(): a buffer that changed like the control (b1 / c1 = b0 / c0) gives
WDQ = 0. -/
theorem wdq_zero (sm b0 b1 c0 c1 : ℝ) (h : b1 / c1 = b0 / c0) : (b1 / c1 - b0 / c0) / sm = 0 := by
  rw [h, sub_self, zero_div]

/-- hitscr(): the hit score is at most the score with ties, at most 100. -/
theorem hit_le (a t n : ℝ) (ht : 0 ≤ t) (hn : 0 < n) (hle : a + t ≤ n) :
    100 * a / n ≤ 100 * (a + t) / n ∧ 100 * (a + t) / n ≤ 100 := by
  constructor
  · exact div_le_div_of_nonneg_right (by linarith) hn.le
  · rw [div_le_iff₀ hn]; linarith

/-- jtacc(): the cells with probability above the home cell's exclude the
home cell, so there are at most n - 1 of them. -/
theorem above_lt {n : ℕ} (p : Fin n → ℝ) (h : Fin n) :
    (univ.filter fun c => p h < p c).card + 1 ≤ n := by
  have hs : univ.filter (fun c => p h < p c) ⊆ univ.erase h := fun c hc => by
    simp only [mem_filter, mem_univ, true_and] at hc
    exact mem_erase.2 ⟨fun e => by rw [e] at hc; exact lt_irrefl _ hc, mem_univ c⟩
  have := card_le_card hs
  rw [card_erase_of_mem (mem_univ h), card_univ, Fintype.card_fin] at this
  have : 0 < n := Fin.pos h
  omega

/-- jtacc(): the search cost (gt + 1) / n lies in (0, 1]. -/
theorem cost_mem {n : ℕ} (p : Fin n → ℝ) (h : Fin n) :
    0 < (((univ.filter fun c => p h < p c).card : ℝ) + 1) / n ∧
      (((univ.filter fun c => p h < p c).card : ℝ) + 1) / n ≤ 1 := by
  have hn : (0 : ℝ) < n := by exact_mod_cast Fin.pos h
  have := above_lt p h
  refine ⟨by positivity, (div_le_one hn).2 ?_⟩
  exact_mod_cast this

/-- crchyp(): each end of the farthest pair lies on the circle centred at
the midpoint with radius half the pair's distance. -/
theorem ends_on (x1 y1 x2 y2 : ℝ) :
    Real.sqrt ((x1 - (x1 + x2) / 2) ^ 2 + (y1 - (y1 + y2) / 2) ^ 2) =
      Real.sqrt ((x1 - x2) ^ 2 + (y1 - y2) ^ 2) / 2 := by
  rw [show (x1 - (x1 + x2) / 2) ^ 2 + (y1 - (y1 + y2) / 2) ^ 2 =
      ((x1 - x2) ^ 2 + (y1 - y2) ^ 2) / 2 ^ 2 by ring, Real.sqrt_div' _ (by positivity),
    Real.sqrt_sq (by norm_num)]

end Crimlab.Spt
