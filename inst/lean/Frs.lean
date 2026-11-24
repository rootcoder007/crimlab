/-
  crimlab: inst/lean/Frs.lean

  Forensic reporting formulas, read from the R code (hapmp(), lrfpp(),
  lrverb(), lrdec(), bbxerr(), betaw(), ewacc(), sslr(), cnsamp()).

    * hapmp(): the match probability theta + (1 - theta) p lies in
      [theta, 1] and its LR 1 / mp is at least 1; the augmented count
      (x + 1) / (n + 1) lies in (0, 1].
    * lrfpp(): LR = (1 - fn) / (m (1 - fn) + f (1 - m)) is 1 / m without
      laboratory error and never above 1 / m.
    * lrverb(): a grade sign(l) b(|l|) of log10 LR changes sign when the
      LR is inverted.
    * lrdec(): the posterior lies in [0, 1]; acting (prior odds times LR
      above rl) is the same as LR above the reported lrmin; inconclusive
      beats exclusion exactly when the posterior is at most alpha / astar.
    * bbxerr(): the log-scale interval est exp(-+ z se) holds est.
    * betaw(): (Mw - Mb) / (1 - Mb) is at most 1 when Mw is at most 1,
      and 1 when Mw = 1.
    * ewacc(): p = (1 - a1) + (p1 + p2 + a1 - 1) t lies in [0, 1].
    * sslr(): log10 of exp(l0 - l1) is (l0 - l1) / log 10.
    * cnsamp(): decision d2 (expected loss (1 - p) L2 below p L1) is the
      same as p above L2 / (L1 + L2).
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Frs

/-- hapmp(): mp = theta + (1 - theta) p lies in [theta, 1]. -/
theorem mp_mem (θ p : ℝ) (hθ : θ ≤ 1) (hp : 0 ≤ p) (hp1 : p ≤ 1) :
    θ ≤ θ + (1 - θ) * p ∧ θ + (1 - θ) * p ≤ 1 := by
  constructor <;> nlinarith

/-- hapmp(): for 0 < mp ≤ 1 the likelihood ratio 1 / mp is at least 1. -/
theorem mp_lr (m : ℝ) (h0 : 0 < m) (h1 : m ≤ 1) : 1 ≤ 1 / m := by
  rw [le_div_iff₀ h0]; linarith

/-- hapmp(mthd = "aug"): (x + 1) / (n + 1) lies in (0, 1] for 0 ≤ x ≤ n. -/
theorem aug_mem (x n : ℝ) (hx : 0 ≤ x) (hxn : x ≤ n) :
    0 < (x + 1) / (n + 1) ∧ (x + 1) / (n + 1) ≤ 1 := by
  have : 0 < n + 1 := by linarith
  exact ⟨by positivity, (div_le_one this).2 (by linarith)⟩

/-- lrfpp(): without false positives (f = 0) the LR is 1 / m. -/
theorem lrfpp_nofp (m fn : ℝ) (hfn : fn ≠ 1) :
    (1 - fn) / (m * (1 - fn) + 0 * (1 - m)) = 1 / m := by
  have : (1 - fn) ≠ 0 := sub_ne_zero.2 (Ne.symm hfn)
  rw [zero_mul, add_zero, div_mul_cancel_right₀ this, one_div]

/-- lrfpp(): a laboratory false positive rate f ≥ 0 never raises the LR
above 1 / m. -/
theorem lrfpp_le (m f fn : ℝ) (hm : 0 < m) (hm1 : m ≤ 1) (hf : 0 ≤ f) (hfn : fn < 1) :
    (1 - fn) / (m * (1 - fn) + f * (1 - m)) ≤ 1 / m := by
  have h1 : 0 < 1 - fn := by linarith
  have h2 : 0 ≤ f * (1 - m) := mul_nonneg hf (by linarith)
  rw [div_le_div_iff₀ (by positivity) hm]
  nlinarith

/-- lrverb(): the grade sign(l) b(|l|) of l = log10 LR is odd, so the
inverse LR (l to -l) gets the opposite grade. -/
theorem grade_neg (b : ℝ → ℤ) (l : ℝ) :
    (SignType.sign (-l) : ℤ) * b |(-l)| = -((SignType.sign l : ℤ) * b |l|) := by
  rw [abs_neg, Left.sign_neg]; push_cast; ring

/-- lrdec(): the posterior p L / (p L + 1 - p) lies in [0, 1]. -/
theorem post_mem (p L : ℝ) (hp : 0 ≤ p) (hp1 : p < 1) (hL : 0 ≤ L) :
    0 ≤ p * L / (p * L + 1 - p) ∧ p * L / (p * L + 1 - p) ≤ 1 := by
  have h : 0 < p * L + 1 - p := by nlinarith
  exact ⟨div_nonneg (mul_nonneg hp hL) h.le, (div_le_one h).2 (by linarith)⟩

/-- lrdec(): the posterior does not fall as the LR rises. -/
theorem post_mono (p L M : ℝ) (hp : 0 < p) (hp1 : p < 1) (hL : 0 ≤ L) (hLM : L ≤ M) :
    p * L / (p * L + 1 - p) ≤ p * M / (p * M + 1 - p) := by
  have h1 : 0 < p * L + 1 - p := by nlinarith
  have h2 : 0 < p * M + 1 - p := by nlinarith
  rw [div_le_div_iff₀ h1 h2]
  nlinarith [mul_pos hp (by linarith : (0:ℝ) < 1 - p)]

/-- lrdec(rl =): `act` (prior odds times LR above rl) holds exactly when the
LR is above `lrmin` = rl (1 - prior) / prior. -/
theorem act_iff (p L rl : ℝ) (hp : 0 < p) (hp1 : p < 1) :
    rl < p / (1 - p) * L ↔ rl * (1 - p) / p < L := by
  have h : 0 < 1 - p := by linarith
  rw [div_lt_iff₀ hp, div_mul_eq_mul_div, lt_div_iff₀ h]
  constructor <;> intro x <;> linarith

/-- lrdec(): the expected utility of inconclusive, (1 - astar) post + 1 -
post, is at least that of exclusion, 1 - alpha, exactly when post is at
most alpha / astar, the lower cut `lo`. -/
theorem inc_ge_excl (q α a : ℝ) (ha : 0 < a) :
    1 - α ≤ (1 - a) * q + 1 - q ↔ q ≤ α / a := by
  rw [le_div_iff₀ ha]; constructor <;> intro h <;> linarith

/-- bbxerr(): the interval est exp(-z se), est exp(z se) holds est. -/
theorem logci_contains (e z s : ℝ) (he : 0 ≤ e) (hz : 0 ≤ z * s) :
    e * Real.exp (-(z * s)) ≤ e ∧ e ≤ e * Real.exp (z * s) := by
  constructor
  · exact mul_le_of_le_one_right he (Real.exp_le_one_iff.2 (by linarith))
  · exact le_mul_of_one_le_right he (Real.one_le_exp hz)

/-- betaw(): beta = (Mw - Mb) / (1 - Mb) is at most 1 when Mw ≤ 1 and
Mb < 1. -/
theorem beta_le_one (mw mb : ℝ) (hw : mw ≤ 1) (hb : mb < 1) : (mw - mb) / (1 - mb) ≤ 1 := by
  rw [div_le_one (by linarith)]; linarith

/-- betaw(): a population whose pairs all match (Mw = 1) has beta = 1. -/
theorem beta_one (mb : ℝ) (hb : mb ≠ 1) : (1 - mb) / (1 - mb) = 1 :=
  div_self (sub_ne_zero.2 (Ne.symm hb))

/-- ewacc(): the probability of a correct identification
p = (1 - a1) + (p1 + p2 + a1 - 1) t lies in [0, 1] for t in [0, 1] when
1 - a1 and p1 + p2 lie in [0, 1]. -/
theorem ew_mem (a1 p1 p2 t : ℝ) (ha0 : 0 ≤ 1 - a1) (ha1 : 1 - a1 ≤ 1) (hs0 : 0 ≤ p1 + p2)
    (hs1 : p1 + p2 ≤ 1) (ht : 0 ≤ t) (ht1 : t ≤ 1) :
    0 ≤ (1 - a1) + (p1 + p2 + a1 - 1) * t ∧ (1 - a1) + (p1 + p2 + a1 - 1) * t ≤ 1 := by
  have e : (1 - a1) + (p1 + p2 + a1 - 1) * t = (1 - t) * (1 - a1) + t * (p1 + p2) := by ring
  rw [e]; constructor <;> nlinarith

/-- sslr(): the reported log10lr, (l0 - l1) / log 10, is log10 of the
reported lr = exp(l0 - l1). -/
theorem log10_exp (d : ℝ) : Real.logb 10 (Real.exp d) = d / Real.log 10 := by
  rw [Real.logb, Real.log_exp]

/-- cnsamp(): decision d2 has the smaller expected loss, (1 - p) L2 < p L1,
exactly when p is above L2 / (L1 + L2). -/
theorem dec_iff (p l1 l2 : ℝ) (h : 0 < l1 + l2) :
    (1 - p) * l2 < p * l1 ↔ l2 / (l1 + l2) < p := by
  rw [div_lt_iff₀ h]; constructor <;> intro x <;> linarith

end Crimlab.Frs
