/-
  crimlab: inst/lean/Frs2.lean

  More forensic formulas, read from the code (lrperf(), scrlr(),
  pmrrat(), etohlr(), eceplt(), tipplt(), hwex(), ncntst(), dtamet(),
  glsmch(), adhpmi()).
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Frs2

open Finset

/-- lrperf(): the Brier score p0 mean((1 - ps)^2) + (1 - p0) mean(pd^2) of
posteriors in [0, 1] lies in [0, 1]. -/
theorem brier_mem {n m : ℕ} (hn : 0 < n) (hm : 0 < m) (ps : Fin n → ℝ) (pd : Fin m → ℝ)
    (p0 : ℝ) (h0 : 0 ≤ p0) (h1 : p0 ≤ 1) (hs : ∀ i, 0 ≤ ps i ∧ ps i ≤ 1)
    (hd : ∀ j, 0 ≤ pd j ∧ pd j ≤ 1) :
    0 ≤ p0 * ((∑ i, (1 - ps i) ^ 2) / (n : ℝ)) + (1 - p0) * ((∑ j, pd j ^ 2) / (m : ℝ)) ∧
    p0 * ((∑ i, (1 - ps i) ^ 2) / (n : ℝ)) + (1 - p0) * ((∑ j, pd j ^ 2) / (m : ℝ)) ≤ 1 := by
  have a0 : 0 ≤ (∑ i, (1 - ps i) ^ 2) / (n : ℝ) := by positivity
  have b0 : 0 ≤ (∑ j, pd j ^ 2) / (m : ℝ) := by positivity
  have a1 : (∑ i, (1 - ps i) ^ 2) / (n : ℝ) ≤ 1 := by
    rw [div_le_one (by exact_mod_cast hn)]
    calc ∑ i, (1 - ps i) ^ 2 ≤ ∑ _i : Fin n, (1 : ℝ) :=
          sum_le_sum fun i _ => by nlinarith [hs i]
      _ = n := by simp
  have b1 : (∑ j, pd j ^ 2) / (m : ℝ) ≤ 1 := by
    rw [div_le_one (by exact_mod_cast hm)]
    calc ∑ j, pd j ^ 2 ≤ ∑ _j : Fin m, (1 : ℝ) :=
          sum_le_sum fun j _ => by nlinarith [hd j]
      _ = m := by simp
  have hq : 0 ≤ 1 - p0 := by linarith
  constructor
  · positivity
  · nlinarith [mul_le_mul_of_nonneg_left a1 h0, mul_le_mul_of_nonneg_left b1 hq]

/-- scrlr(mthd = "gauss"): with a = -b (ms + md) / 2 the log LR a + b x is 0
halfway between the two means. -/
theorem llr_mid (b ms md : ℝ) : -b * (ms + md) / 2 + b * ((ms + md) / 2) = 0 := by ring

/-- scrlr(mthd = "gauss"): the log LR is odd about the midpoint: a score
reflected through (ms + md) / 2 gets the opposite log LR. -/
theorem llr_anti (b ms md x : ℝ) :
    -b * (ms + md) / 2 + b * (ms + md - x) = -(-b * (ms + md) / 2 + b * x) := by ring

/-- pmrrat(): the class of the ratio (0 up to c1, 1 up to c2, 2 above). -/
def pcls (c1 c2 r : ℝ) : ℕ := if r ≤ c1 then 0 else if r ≤ c2 then 1 else 2

/-- pmrrat(): the class does not fall as the ratio rises. -/
theorem cls_mono (c1 c2 r s : ℝ) (h : r ≤ s) : pcls c1 c2 r ≤ pcls c1 c2 s := by
  unfold pcls
  split_ifs <;> first | omega | (exfalso; linarith)

/-- pmrrat(): the ratio c / p does not depend on the unit of concentration. -/
theorem ratio_scale (k c p : ℝ) (hk : k ≠ 0) : k * c / (k * p) = c / p :=
  mul_div_mul_left c p hk

/-- etohlr(): the higher of the two markers is above the threshold exactly
when one of them is. -/
theorem hi_gt_iff (a b t : ℝ) : t < max a b ↔ t < a ∨ t < b := lt_max_iff

/-- eceplt(): the form log1p(x) - log(x) the code uses for log(1 + 1/x). -/
theorem ece_branch (x : ℝ) (hx : 0 < x) :
    Real.log (1 + 1 / x) = Real.log (1 + x) - Real.log x := by
  rw [← Real.log_div (by positivity) hx.ne']
  congr 1
  field_simp
  ring

/-- eceplt(): each term log(1 + 1/x) of the same-source mean is positive,
so the empirical cross-entropy is not negative. -/
theorem ece_term_pos (x : ℝ) (hx : 0 < x) : 0 < Real.log (1 + 1 / x) := by
  have : 0 < 1 / x := by positivity
  exact Real.log_pos (by linarith)

/-- tipplt(): the number of ratios at or above t does not rise with t. -/
theorem tip_antitone (s : Finset ℝ) (t u : ℝ) (h : t ≤ u) :
    (s.filter (fun x => u ≤ x)).card ≤ (s.filter (fun x => t ≤ x)).card :=
  card_le_card fun x hx => by
    simp only [mem_filter] at hx ⊢
    exact ⟨hx.1, le_trans h hx.2⟩

/-- hwex(): the expected heterozygosity 1 - sum p_i^2 of allele shares
summing to 1 lies in [0, 1], so the expected count n (1 - sum p_i^2) lies
in [0, n]. -/
theorem hexp_mem {k : ℕ} (p : Fin k → ℝ) (hp : ∀ i, 0 ≤ p i) (hs : ∑ i, p i = 1) :
    0 ≤ 1 - ∑ i, p i ^ 2 ∧ 1 - ∑ i, p i ^ 2 ≤ 1 := by
  have hsq : ∑ i, p i ^ 2 ≤ (∑ i, p i) ^ 2 := by
    rw [sq (∑ i, p i), sum_mul_sum]
    apply sum_le_sum
    intro i _
    rw [sq]
    exact single_le_sum (f := fun j => p i * p j) (fun j _ => mul_nonneg (hp i) (hp j))
      (mem_univ i)
  constructor
  · rw [hs] at hsq
    linarith
  · linarith [sum_nonneg fun i (_ : i ∈ univ) => sq_nonneg (p i)]

/-- ncntst(): the reported log10lr, the sum of the per-locus log10 ratios,
is log10 of the reported lr, their product. -/
theorem log10_prod {k : ℕ} (l : Fin k → ℝ) (h : ∀ i, 0 < l i) :
    Real.logb 10 (∏ i, l i) = ∑ i, Real.logb 10 (l i) :=
  Real.logb_prod _ _ fun i _ => (h i).ne'

/-- dtamet(method = "np"): the pooled sensitivity sum tp / sum n1 is the
mean of the study sensitivities tp / n1 weighted by n1. -/
theorem pool_wmean {m : ℕ} (tp n1 : Fin m → ℝ) (hn : ∀ i, 0 < n1 i) :
    (∑ i, tp i) / ∑ i, n1 i = ∑ i, n1 i / (∑ j, n1 j) * (tp i / n1 i) := by
  rw [sum_div]
  refine sum_congr rfl fun i _ => ?_
  have := (hn i).ne'
  field_simp

/-- dtamet(method = "np"): the residuals tp/s1 - n1 sum(tp)/s1^2 sum to 0,
the property that makes their cross-product a variance. -/
theorem resid_sum {m : ℕ} (tp n1 : Fin m → ℝ) (hs : ∑ i, n1 i ≠ 0) :
    ∑ i, (tp i / ∑ j, n1 j - n1 i / (∑ j, n1 j) ^ 2 * ∑ j, tp j) = 0 := by
  rw [sum_sub_distrib, ← sum_div, ← sum_mul, ← sum_div]
  field_simp
  ring

/-- glsmch(mthd = "astm"): the element is out of the match interval
xb -+ c exactly when the recovered mean is more than c from xb. -/
theorem out_iff (xb yb c : ℝ) : (yb < xb - c ∨ xb + c < yb) ↔ c < |yb - xb| := by
  rw [lt_abs]
  constructor
  · rintro (h | h)
    · right; linarith
    · left; linarith
  · rintro (h | h)
    · right; linarith
    · left; linarith

/-- glsmch(mthd = "astm"): the width used, max(rsd |xb|, sx), is at least
the sample standard deviation, so the interval holds the one from sx. -/
theorem width_ge (r sx : ℝ) : sx ≤ max r sx := le_max_right r sx

/-- adhpmi(): the degree hours of an hour, max(0, min(T, U) - L), lie in
[0, U - L] for L ≤ U. -/
theorem dh_mem (T U L : ℝ) (h : L ≤ U) :
    0 ≤ max 0 (min T U - L) ∧ max 0 (min T U - L) ≤ U - L :=
  ⟨le_max_left _ _, max_le (by linarith) (by linarith [min_le_right T U])⟩

/-- adhpmi(): accumulated degree hours do not fall as hours are added, so
the first hour reaching a requirement is well defined. -/
theorem acc_mono (g : ℕ → ℝ) (hg : ∀ i, 0 ≤ g i) (a b : ℕ) (h : a ≤ b) :
    ∑ i ∈ range a, g i ≤ ∑ i ∈ range b, g i :=
  sum_le_sum_of_subset_of_nonneg (range_mono h) fun i _ _ => hg i

end Crimlab.Frs2
