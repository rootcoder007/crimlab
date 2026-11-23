/-
  crimlab: inst/lean/Index.lean

  Indices from published estimates (cwbscr(), cnscwb(), commidx(),
  scests(), limfrom(), dualcont(), ordcmp(), holbal(), indgap(),
  exptrnd(), trcprog(), trchlthgap(), profshr()).

    * The income score 100 (log y - log a) / (log b - log a) lies in
      [0, 100] for a <= y <= b; the education score, two thirds of one
      percentage plus one third of another, lies in [0, 100].
    * A weighted index sum w p / sum |w| of levels within [-M, M] lies in
      [-M, M].
    * Log-normal limits e exp(-t), e exp(t) of a positive estimate are
      positive and contain it; symmetric limits e - z s, e + z s have the
      estimate as their midpoint.
    * The probability of superiority A gives Cliff's delta 2 A - 1 in
      [-1, 1] and the generalised odds ratio alpha = A / (1 - A), from
      which alpha / (1 + alpha) returns A.
    * The balance index, the weighted geometric mean of the domain levels
      over their weighted arithmetic mean, is at most 1.
    * The standard error of a difference, sqrt(s1^2 + s2^2), is at least
      either standard error.
    * An odds ratio against the lowest level is 1 at that level; the two
      orientations of a gap ratio are reciprocals.
    * At the rate c / T, completing the remaining 94 - c calls takes
      (94 - c) T / c more years.
    * The variance of a census share is not negative, and with a full
      count (f = 1) only the rounding term c (1 + p^2) / N^2 is left.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Index

/-- The income score lies in [0, 100] between its bounds. -/
theorem income_score_mem (y a b : ℝ) (ha : 0 < a) (hab : a < b) (h1 : a ≤ y) (h2 : y ≤ b) :
    0 ≤ 100 * (Real.log y - Real.log a) / (Real.log b - Real.log a) ∧
      100 * (Real.log y - Real.log a) / (Real.log b - Real.log a) ≤ 100 := by
  have hy : 0 < y := lt_of_lt_of_le ha h1
  have l1 : Real.log a ≤ Real.log y := Real.log_le_log ha h1
  have l2 : Real.log y ≤ Real.log b := Real.log_le_log hy h2
  have l3 : Real.log a < Real.log b := Real.log_lt_log ha hab
  have hd : 0 < Real.log b - Real.log a := by linarith
  constructor
  · apply div_nonneg _ hd.le
    nlinarith
  · rw [div_le_iff₀ hd]
    nlinarith

/-- The education score lies in [0, 100]. -/
theorem educ_score_mem (h u : ℝ) (h0 : 0 ≤ h) (h1 : h ≤ 100) (u0 : 0 ≤ u) (u1 : u ≤ 100) :
    0 ≤ 2 / 3 * h + 1 / 3 * u ∧ 2 / 3 * h + 1 / 3 * u ≤ 100 := by
  constructor <;> linarith

/-- A weighted index of levels within [-M, M] lies in [-M, M]. -/
theorem index_abs_le {k : ℕ} (w p : Fin k → ℝ) (M : ℝ) (hp : ∀ i, |p i| ≤ M)
    (hw : 0 < ∑ i, |w i|) : abs ((∑ i, w i * p i) / ∑ i, |w i|) ≤ M := by
  rw [abs_div, abs_of_pos hw, div_le_iff₀ hw]
  calc |∑ i, w i * p i| ≤ ∑ i, |w i * p i| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ i, |w i| * M := Finset.sum_le_sum fun i _ => by
        rw [abs_mul]
        exact mul_le_mul_of_nonneg_left (hp i) (abs_nonneg _)
    _ = M * ∑ i, |w i| := by rw [← Finset.sum_mul, mul_comm]

/-- Log-normal limits of a positive estimate are positive and contain
it. -/
theorem lognormal_ci (e t : ℝ) (he : 0 < e) (ht : 0 ≤ t) :
    0 < e * Real.exp (-t) ∧ e * Real.exp (-t) ≤ e ∧ e ≤ e * Real.exp t := by
  have h1 : Real.exp (-t) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have h2 : 1 ≤ Real.exp t := Real.one_le_exp ht
  have h3 := Real.exp_pos (-t)
  refine ⟨by positivity, by nlinarith, by nlinarith⟩

/-- Symmetric limits have the estimate as their midpoint. -/
theorem sym_mid (e z s : ℝ) : ((e - z * s) + (e + z * s)) / 2 = e := by
  ring

/-- Cliff's delta 2 A - 1 lies in [-1, 1]. -/
theorem cliff_mem (A : ℝ) (h0 : 0 ≤ A) (h1 : A ≤ 1) : -1 ≤ 2 * A - 1 ∧ 2 * A - 1 ≤ 1 := by
  constructor <;> linarith

/-- The generalised odds ratio alpha = A / (1 - A) returns A as
alpha / (1 + alpha). -/
theorem gor_inv (A : ℝ) (h1 : A < 1) : A / (1 - A) / (1 + A / (1 - A)) = A := by
  have h : 1 - A ≠ 0 := by linarith
  field_simp
  ring

/-- The weighted geometric mean of positive levels is at most their
weighted arithmetic mean: the balance index is at most 1. -/
theorem balance_le_one {k : ℕ} (w p : Fin k → ℝ) (hw : ∀ i, 0 ≤ w i) (h1 : ∑ i, w i = 1)
    (hp : ∀ i, 0 < p i) : (∏ i, p i ^ w i) / ∑ i, w i * p i ≤ 1 := by
  have hk : ∃ i, 0 < w i := by
    by_contra hcon
    push Not at hcon
    have : ∑ i, w i = 0 := Finset.sum_eq_zero fun i _ => le_antisymm (hcon i) (hw i)
    linarith
  obtain ⟨i0, hi0⟩ := hk
  have hpos : 0 < ∑ i, w i * p i := by
    calc 0 < w i0 * p i0 := mul_pos hi0 (hp i0)
      _ ≤ ∑ i, w i * p i :=
        Finset.single_le_sum (fun i _ => mul_nonneg (hw i) (hp i).le) (Finset.mem_univ i0)
  rw [div_le_one hpos]
  exact Real.geom_mean_le_arith_mean_weighted Finset.univ w p (fun i _ => hw i) h1
    fun i _ => (hp i).le

/-- The standard error of a difference is at least either standard
error. -/
theorem se_diff_ge (s1 s2 : ℝ) :
    s1 ≤ Real.sqrt (s1 ^ 2 + s2 ^ 2) := by
  apply Real.le_sqrt_of_sq_le
  nlinarith [sq_nonneg s2]

/-- The odds ratio of the lowest level against itself is 1. -/
theorem or_ref (a b : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) : a / b / (a / b) = 1 :=
  div_self (div_ne_zero ha hb)

/-- The two orientations of a gap ratio are reciprocals. -/
theorem gap_recip (g r : ℝ) (hg : g ≠ 0) (hr : r ≠ 0) : g / r * (r / g) = 1 := by
  field_simp

/-- At the rate c / T the remaining calls are completed after
(94 - c) T / c more years. -/
theorem proj_done (c T : ℝ) (hc : c ≠ 0) (hT : T ≠ 0) : c + c / T * ((94 - c) * T / c) = 94 := by
  field_simp
  ring

/-- The variance of a census share is not negative. -/
theorem share_var_nonneg (d f p N c : ℝ) (hd : 0 ≤ d) (hf0 : 0 < f) (hf1 : f ≤ 1) (hp0 : 0 ≤ p)
    (hp1 : p ≤ 1) (hN : 0 < N) (hc : 0 ≤ c) :
    0 ≤ d * (1 - f) * p * (1 - p) / (f * N) + c * (1 + p ^ 2) / N ^ 2 := by
  have h1 : 0 ≤ d * (1 - f) * p * (1 - p) := by
    have a : 0 ≤ 1 - f := by linarith
    have b : 0 ≤ 1 - p := by linarith
    positivity
  positivity

/-- With a full count only the rounding term is left. -/
theorem share_var_full (d p N c : ℝ) :
    d * (1 - 1) * p * (1 - p) / (1 * N) + c * (1 + p ^ 2) / N ^ 2 = c * (1 + p ^ 2) / N ^ 2 := by
  simp

end Crimlab.Index
