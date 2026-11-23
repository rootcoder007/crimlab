/-
  crimlab: inst/lean/Life.lean

  Survival, flow and career arithmetic (cumrsk(), lftab(), jpipe(),
  dktflw(), trnmat(), lostay(), spcure(), rptvic(), crcar(), gbtrj(),
  hilltl()).

    * A product of survival factors 1 - h, each hazard in [0, 1], lies in
      [0, 1] and falls with every further factor: the survival column of a
      life table does not rise, the cumulative risk 1 - S does not fall,
      and both stay in [0, 1].
    * The log-log interval 1 - S^exp(w), 1 - S^exp(-w) with w <= 0 contains
      the cumulative risk 1 - S and lies in [0, 1].
    * The life-table median l + h (S0 - 1/2) / (S0 - S1) lies in its band.
    * A ratio of sums lies between the smallest and the largest of the
      period ratios (the windowed rates of jpipe() and dktflw()); the
      clearance rate d / r is the odds of d in d + r.
    * The Theil index sum s log(q s) of shares over q pairs lies in
      [0, log q]; equivalently the entropy of k shares is at most log k
      (the relative entropy of gbtrj()).
    * The exponential rate m / sum x maximises its log-likelihood.
    * A split-population survival curve 1 - delta + delta S never falls
      below 1 - delta.
    * Repeat victimisation: incidence is prevalence times concentration,
      the repeat share lies in [0, 1), and the Poisson share with two or
      more incidents is not negative.
    * crcar(): the rate per person is participation times frequency.
    * hilltl(): Hill's exponent 1 + n / sum log(x / xmin) exceeds 1.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Life

/-- A product of factors 1 - h with hazards in [0, 1] lies in [0, 1]. -/
theorem surv_mem (h : ℕ → ℝ) (j : ℕ) (h0 : ∀ i, 0 ≤ h i) (h1 : ∀ i, h i ≤ 1) :
    0 ≤ ∏ i ∈ Finset.range j, (1 - h i) ∧ ∏ i ∈ Finset.range j, (1 - h i) ≤ 1 :=
  ⟨Finset.prod_nonneg fun i _ => by linarith [h1 i],
    Finset.prod_le_one₀ (fun i _ => by linarith [h1 i]) fun i _ => by linarith [h0 i]⟩

/-- Survival does not rise from one age to the next. -/
theorem surv_step (h : ℕ → ℝ) (j : ℕ) (h0 : ∀ i, 0 ≤ h i) (h1 : ∀ i, h i ≤ 1) :
    ∏ i ∈ Finset.range (j + 1), (1 - h i) ≤ ∏ i ∈ Finset.range j, (1 - h i) := by
  rw [Finset.prod_range_succ]
  have := (surv_mem h j h0 h1).1
  nlinarith [h0 j]

/-- The cumulative risk 1 - S lies in [0, 1] and does not fall with age. -/
theorem cumrisk (h : ℕ → ℝ) (j : ℕ) (h0 : ∀ i, 0 ≤ h i) (h1 : ∀ i, h i ≤ 1) :
    0 ≤ 1 - ∏ i ∈ Finset.range j, (1 - h i) ∧ 1 - ∏ i ∈ Finset.range j, (1 - h i) ≤ 1 ∧
      1 - ∏ i ∈ Finset.range j, (1 - h i) ≤ 1 - ∏ i ∈ Finset.range (j + 1), (1 - h i) := by
  obtain ⟨a, b⟩ := surv_mem h j h0 h1
  have c := surv_step h j h0 h1
  refine ⟨by linarith, by linarith, by linarith⟩

/-- The log-log interval of a cumulative risk 1 - S, 0 < S < 1, with
w <= 0, contains the estimate and lies in [0, 1]. -/
theorem loglog_ci (S w : ℝ) (hS0 : 0 < S) (hS1 : S < 1) (hw : w ≤ 0) :
    0 ≤ 1 - S ^ Real.exp w ∧ 1 - S ^ Real.exp w ≤ 1 - S ∧ 1 - S ≤ 1 - S ^ Real.exp (-w) ∧
      1 - S ^ Real.exp (-w) ≤ 1 := by
  have e1 : Real.exp w ≤ 1 := Real.exp_le_one_iff.mpr hw
  have e2 : 1 ≤ Real.exp (-w) := Real.one_le_exp (by linarith)
  have a : S ^ Real.exp w ≤ 1 := Real.rpow_le_one hS0.le hS1.le (Real.exp_pos _).le
  have b : S ≤ S ^ Real.exp w := by
    have := Real.rpow_le_rpow_of_exponent_ge hS0 hS1.le e1
    rwa [Real.rpow_one] at this
  have c : S ^ Real.exp (-w) ≤ S := by
    have := Real.rpow_le_rpow_of_exponent_ge hS0 hS1.le e2
    rwa [Real.rpow_one] at this
  have d : 0 ≤ S ^ Real.exp (-w) := Real.rpow_nonneg hS0.le _
  refine ⟨by linarith, by linarith, by linarith, by linarith⟩

/-- The life-table median l + h (S0 - 1/2) / (S0 - S1) lies in the band
[l, l + h] in which survival crosses 1 / 2. -/
theorem median_in_band (l h S0 S1 : ℝ) (hh : 0 ≤ h) (h1 : S1 ≤ 1 / 2) (h0 : 1 / 2 ≤ S0)
    (hd : S1 < S0) :
    l ≤ l + h * (S0 - 1 / 2) / (S0 - S1) ∧ l + h * (S0 - 1 / 2) / (S0 - S1) ≤ l + h := by
  have hp : 0 < S0 - S1 := by linarith
  constructor
  · have : 0 ≤ h * (S0 - 1 / 2) / (S0 - S1) :=
      div_nonneg (mul_nonneg hh (by linarith)) hp.le
    linarith
  · have : h * (S0 - 1 / 2) / (S0 - S1) ≤ h := by
      rw [div_le_iff₀ hp]
      nlinarith
    linarith

/-- A ratio of sums lies between bounds on the ratios of the terms. -/
theorem ratio_of_sums {k : ℕ} (y x : Fin k → ℝ) (m M : ℝ) (hx : ∀ s, 0 < x s) (hk : 0 < k)
    (hm : ∀ s, m ≤ y s / x s) (hM : ∀ s, y s / x s ≤ M) :
    m ≤ (∑ s, y s) / ∑ s, x s ∧ (∑ s, y s) / ∑ s, x s ≤ M := by
  have hX : 0 < ∑ s, x s := Finset.sum_pos (fun s _ => hx s) ⟨⟨0, hk⟩, Finset.mem_univ _⟩
  constructor
  · rw [le_div_iff₀ hX, Finset.mul_sum]
    exact Finset.sum_le_sum fun s _ => by
      have := hm s
      rwa [le_div_iff₀ (hx s)] at this
  · rw [div_le_iff₀ hX, Finset.mul_sum]
    exact Finset.sum_le_sum fun s _ => by
      have := hM s
      rwa [div_le_iff₀ (hx s)] at this

/-- The clearance rate d / r is the odds of d successes in d + r trials, so
an interval for that share gives one for the rate. -/
theorem clearance_odds (d r : ℝ) (hr : r ≠ 0) (hs : d + r ≠ 0) :
    d / (d + r) / (1 - d / (d + r)) = d / r := by
  have : 1 - d / (d + r) = r / (d + r) := by
    field_simp
    ring
  rw [this]
  field_simp

/-- One term of the Theil index is at least s - 1 / q. -/
theorem theil_term (s q : ℝ) (hs : 0 ≤ s) (hq : 0 < q) : s - 1 / q ≤ s * Real.log (q * s) := by
  rcases hs.eq_or_lt with h | h
  · rw [← h]
    have : 0 ≤ 1 / q := by positivity
    simp
    linarith
  · have hp : 0 < q * s := mul_pos hq h
    have h1 := Real.log_le_sub_one_of_pos (inv_pos.mpr hp)
    rw [Real.log_inv] at h1
    have h2 : s * (q * s)⁻¹ = 1 / q := by
      field_simp
    nlinarith

/-- The Theil index of q shares from 0 that sum to 1 lies in [0, log q]. -/
theorem theil_mem {q : ℕ} (s : Fin q → ℝ) (hq : 0 < q) (hs : ∀ i, 0 ≤ s i) (h1 : ∑ i, s i = 1) :
    0 ≤ ∑ i, s i * Real.log (q * s i) ∧ ∑ i, s i * Real.log (q * s i) ≤ Real.log q := by
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  constructor
  · calc (0 : ℝ) = ∑ i, (s i - 1 / (q : ℝ)) := by
          rw [Finset.sum_sub_distrib, h1]
          simp [hq'.ne']
      _ ≤ ∑ i, s i * Real.log (q * s i) :=
          Finset.sum_le_sum fun i _ => theil_term (s i) q (hs i) hq'
  · calc ∑ i, s i * Real.log (q * s i) ≤ ∑ i, s i * Real.log q := by
          refine Finset.sum_le_sum fun i _ => ?_
          have hi : s i ≤ 1 := by
            rw [← h1]
            exact Finset.single_le_sum (fun j _ => hs j) (Finset.mem_univ i)
          rcases (hs i).eq_or_lt with h | h
          · rw [← h]
            simp
          · exact mul_le_mul_of_nonneg_left
              (Real.log_le_log (mul_pos hq' h) (by nlinarith)) (hs i)
      _ = Real.log q := by rw [← Finset.sum_mul, h1, one_mul]

/-- The entropy of k shares is at most log k. -/
theorem entropy_le {k : ℕ} (t : Fin k → ℝ) (hk : 0 < k) (ht : ∀ i, 0 ≤ t i) (h1 : ∑ i, t i = 1) :
    -∑ i, t i * Real.log (t i) ≤ Real.log k := by
  have hk' : (0 : ℝ) < k := by exact_mod_cast hk
  have h := (theil_mem t hk ht h1).1
  have e : ∑ i, t i * Real.log (k * t i) = Real.log k + ∑ i, t i * Real.log (t i) := by
    have : ∀ i, t i * Real.log (k * t i) = t i * Real.log k + t i * Real.log (t i) := by
      intro i
      rcases (ht i).eq_or_lt with h0 | h0
      · rw [← h0]
        simp
      · rw [Real.log_mul hk'.ne' h0.ne']
        ring
    simp_rw [this, Finset.sum_add_distrib, ← Finset.sum_mul, h1, one_mul]
  linarith

/-- The exponential rate m / S maximises the log-likelihood
m log(lambda) - lambda S. -/
theorem exp_mle (m S lam : ℝ) (hm : 0 < m) (hS : 0 < S) (hl : 0 < lam) :
    m * Real.log lam - lam * S ≤ m * Real.log (m / S) - m / S * S := by
  have h := Real.log_le_sub_one_of_pos (show 0 < lam * S / m by positivity)
  rw [Real.log_div (by positivity) hm.ne', Real.log_mul hl.ne' hS.ne'] at h
  rw [Real.log_div hm.ne' hS.ne', div_mul_cancel₀ _ hS.ne']
  have h2 : m * (lam * S / m - 1) = lam * S - m := by
    field_simp
  nlinarith

/-- The survival curve of a split population, 1 - delta + delta S, lies
between 1 - delta and 1: it levels off at the share who never fail. -/
theorem cure_plateau (delta S : ℝ) (hd0 : 0 ≤ delta) (hS0 : 0 ≤ S) (hS1 : S ≤ 1) :
    1 - delta ≤ 1 - delta + delta * S ∧ 1 - delta + delta * S ≤ 1 := by
  constructor <;> nlinarith [mul_nonneg hd0 hS0]

/-- Incidence is prevalence times concentration: I / N = (V / N) (I / V). -/
theorem incid_eq (I V N : ℝ) (hV : V ≠ 0) (hN : N ≠ 0) : I / N = V / N * (I / V) := by
  field_simp

/-- The share of incidents that are repeats, (I - V) / I, lies in [0, 1)
when there are at least as many incidents as victims. -/
theorem rshare_mem (I V : ℝ) (hV : 0 < V) (h : V ≤ I) : 0 ≤ (I - V) / I ∧ (I - V) / I < 1 := by
  have hI : 0 < I := lt_of_lt_of_le hV h
  constructor
  · exact div_nonneg (by linarith) hI.le
  · rw [div_lt_one hI]
    linarith

/-- The Poisson share of targets with two or more incidents,
1 - exp(-l) - l exp(-l), is not negative. -/
theorem erep_nonneg (l : ℝ) : 0 ≤ 1 - Real.exp (-l) - l * Real.exp (-l) := by
  have h1 := Real.add_one_le_exp l
  have h2 := Real.exp_pos (-l)
  have h3 : Real.exp l * Real.exp (-l) = 1 := by rw [← Real.exp_add]; simp
  nlinarith

/-- The rate per person is participation times frequency:
(o / n) (Y / o) = Y / n. -/
theorem rate_eq (o n Y : ℝ) (ho : o ≠ 0) (hn : n ≠ 0) : o / n * (Y / o) = Y / n := by
  field_simp

/-- Hill's exponent 1 + n / sum log(x / xmin) exceeds 1 when the sum of
logs is positive. -/
theorem hill_gt_one (n L : ℝ) (hn : 0 < n) (hL : 0 < L) : 1 < 1 + n / L := by
  have : 0 < n / L := by positivity
  linarith

end Crimlab.Life
