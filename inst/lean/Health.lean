/-
  crimlab: inst/lean/Health.lean

  The arithmetic of the alcohol and exposure functions.

    * ebac(): Widmark's concentration g d / (10 r W) - beta t falls with
      time and reaches 0 at t = g d / (10 r W beta).
    * stddrk(): a count of standard drinks of g1 grams converts to a
      standard of g2 grams by the factor g1 / g2.
    * auditc(), dast10(), cudit(), canast(): a total of k items, each
      between lo and hi, lies between k lo and k hi.
    * attrfrac(): the attributable fraction p (RR - 1) / (1 + p (RR - 1))
      lies in [0, 1) for RR from 1, rises with the share exposed and is
      1 - 1 / RR when everyone is exposed.
    * crfpm25(), crfno2(): the log-linear relative risk exp(beta (z - zcf)
      / 10) is 1 at the reference and at least 1 above it; the integrated
      curve 1 + alpha (1 - exp(-gamma t)) lies in [1, 1 + alpha).
    * mortdisp(), polbrdn(), polbrdarea(): deaths avoided y0 N (1 -
      exp(-beta dx)) lie in [0, y0 N) and equal the baseline cases times
      1 - 1 / RR; attributable cases are at most the baseline cases.
    * expconcidx(): the concentration index is 0 for an even exposure and
      does not change when the exposure is rescaled.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Health

/-- Widmark's concentration t hours after drinking. -/
def bac (g d r W beta t : ℝ) : ℝ := g * d / (10 * r * W) - beta * t

/-- The concentration does not rise with time. -/
theorem bac_antitone (g d r W beta : ℝ) (hb : 0 ≤ beta) {s t : ℝ} (h : s ≤ t) :
    bac g d r W beta t ≤ bac g d r W beta s := by
  unfold bac
  nlinarith

/-- The concentration reaches 0 at t = g d / (10 r W beta). -/
theorem bac_zero (g d r W beta : ℝ) (hb : beta ≠ 0) :
    bac g d r W beta (g * d / (10 * r * W) / beta) = 0 := by
  unfold bac
  field_simp
  ring

/-- Standard drinks of g1 grams convert to a standard of g2 grams by the
factor g1 / g2. -/
theorem drinks_convert (vol abv g1 g2 : ℝ) (h1 : g1 ≠ 0) (h2 : g2 ≠ 0) :
    vol * (abv / 100) * 0.789 / g2 = vol * (abv / 100) * 0.789 / g1 * (g1 / g2) := by
  field_simp

/-- A total of k items, each between lo and hi, lies between k lo and
k hi. -/
theorem score_range {k : ℕ} (x : Fin k → ℝ) (lo hi : ℝ) (h0 : ∀ i, lo ≤ x i)
    (h1 : ∀ i, x i ≤ hi) : k * lo ≤ ∑ i, x i ∧ ∑ i, x i ≤ k * hi := by
  constructor
  · calc k * lo = ∑ _i : Fin k, lo := by simp
      _ ≤ ∑ i, x i := Finset.sum_le_sum fun i _ => h0 i
  · calc ∑ i, x i ≤ ∑ _i : Fin k, hi := Finset.sum_le_sum fun i _ => h1 i
      _ = k * hi := by simp

/-- The population attributable fraction. -/
def paf (p rr : ℝ) : ℝ := p * (rr - 1) / (1 + p * (rr - 1))

/-- The attributable fraction lies in [0, 1) for RR from 1 and a share
exposed from 0. -/
theorem paf_mem (p rr : ℝ) (hp : 0 ≤ p) (hr : 1 ≤ rr) : 0 ≤ paf p rr ∧ paf p rr < 1 := by
  have h : 0 ≤ p * (rr - 1) := mul_nonneg hp (by linarith)
  unfold paf
  constructor
  · positivity
  · rw [div_lt_one (by linarith)]
    linarith

/-- With everyone exposed the attributable fraction is 1 - 1 / RR. -/
theorem paf_all (rr : ℝ) (hr : 0 < rr) : paf 1 rr = 1 - 1 / rr := by
  unfold paf
  have : 1 + 1 * (rr - 1) = rr := by ring
  rw [this, one_mul, sub_div, div_self hr.ne']

/-- The attributable fraction does not fall as the share exposed rises. -/
theorem paf_mono (p q rr : ℝ) (hp : 0 ≤ p) (hpq : p ≤ q) (hr : 1 ≤ rr) : paf p rr ≤ paf q rr := by
  have h1 : 0 ≤ p * (rr - 1) := mul_nonneg hp (by linarith)
  have h2 : 0 ≤ q * (rr - 1) := mul_nonneg (hp.trans hpq) (by linarith)
  have h3 : p * (rr - 1) ≤ q * (rr - 1) := mul_le_mul_of_nonneg_right hpq (by linarith)
  unfold paf
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith

/-- The log-linear relative risk is 1 at the reference concentration. -/
theorem rr_ref (beta z : ℝ) : Real.exp (beta * (z - z) / 10) = 1 := by
  simp

/-- The log-linear relative risk is at least 1 above the reference. -/
theorem rr_ge_one (beta z zcf : ℝ) (hb : 0 ≤ beta) (hz : zcf ≤ z) :
    1 ≤ Real.exp (beta * (z - zcf) / 10) := by
  apply Real.one_le_exp
  have : 0 ≤ beta * (z - zcf) := mul_nonneg hb (by linarith)
  linarith

/-- The integrated curve 1 + alpha (1 - exp(-gamma t)), t the excess
exposure raised to its power, lies in [1, 1 + alpha). -/
theorem rr_ier_mem (alpha gamma t : ℝ) (ha : 0 < alpha) (hg : 0 ≤ gamma) (ht : 0 ≤ t) :
    1 ≤ 1 + alpha * (1 - Real.exp (-gamma * t)) ∧
      1 + alpha * (1 - Real.exp (-gamma * t)) < 1 + alpha := by
  have h1 : Real.exp (-gamma * t) ≤ 1 :=
    Real.exp_le_one_iff.mpr (by nlinarith [mul_nonneg hg ht])
  have h2 := Real.exp_pos (-gamma * t)
  constructor <;> nlinarith

/-- Deaths avoided lie in [0, y0 N) for a reduction of exposure. -/
theorem avoided_mem (y0 N beta dx : ℝ) (hy : 0 < y0 * N) (hb : 0 ≤ beta * dx) :
    0 ≤ y0 * N * (1 - Real.exp (-beta * dx)) ∧ y0 * N * (1 - Real.exp (-beta * dx)) < y0 * N := by
  have h1 : Real.exp (-beta * dx) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  have h2 := Real.exp_pos (-beta * dx)
  constructor <;> nlinarith

/-- Deaths avoided are the baseline cases times 1 - 1 / RR, with RR =
exp(beta dx): the attributable fraction of a fully exposed population. -/
theorem avoided_eq_paf (y0 N beta dx : ℝ) :
    y0 * N * (1 - Real.exp (-beta * dx)) = paf 1 (Real.exp (beta * dx)) * (y0 * N) := by
  rw [paf_all _ (Real.exp_pos _), one_div, ← Real.exp_neg]
  ring_nf

/-- Attributable cases PAF y0 N are at most the baseline cases y0 N and not
negative. -/
theorem burden_mem (p rr cases : ℝ) (hp : 0 ≤ p) (hr : 1 ≤ rr) (hc : 0 ≤ cases) :
    0 ≤ paf p rr * cases ∧ paf p rr * cases ≤ cases := by
  obtain ⟨h0, h1⟩ := paf_mem p rr hp hr
  constructor
  · positivity
  · nlinarith

/-- The concentration index (2 / (n mu)) sum (h - mu) (R - Rbar). -/
def cidx {n : ℕ} (h R : Fin n → ℝ) (mu Rbar : ℝ) : ℝ :=
  2 / (n * mu) * ∑ i, (h i - mu) * (R i - Rbar)

/-- An exposure that is the same for everyone has a concentration index
of 0. -/
theorem cidx_even {n : ℕ} (R : Fin n → ℝ) (mu Rbar : ℝ) :
    cidx (fun _ => mu) R mu Rbar = 0 := by
  unfold cidx
  simp

/-- Rescaling the exposure (and with it its mean) by a factor a leaves
the concentration index as it was. -/
theorem cidx_scale {n : ℕ} (h R : Fin n → ℝ) (mu Rbar a : ℝ) (ha : a ≠ 0) :
    cidx (fun i => a * h i) R (a * mu) Rbar = cidx h R mu Rbar := by
  unfold cidx
  have e : ∑ i, (a * h i - a * mu) * (R i - Rbar) = a * ∑ i, (h i - mu) * (R i - Rbar) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [e]
  by_cases hn : (n : ℝ) * mu = 0
  · rw [show (n : ℝ) * (a * mu) = a * (n * mu) by ring, hn]
    simp
  · have h1 : (n : ℝ) ≠ 0 := left_ne_zero_of_mul hn
    have h2 : mu ≠ 0 := right_ne_zero_of_mul hn
    field_simp

end Crimlab.Health
