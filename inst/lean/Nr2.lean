/-
  crimlab: inst/lean/Nr2.lean

  Estimators, decompositions and test statistics, read from the code.

    * apcie(): the intrinsic estimator removes the component along the
      null vector B0 (b - (B0'b / B0'B0) B0 is orthogonal to B0); the
      effect coding of the code sums to 0 over the levels; the cohort index
      j - i + na - 1 lies in 0..nc-1.
    * dstntst(): Cochran's decomposition sum w (y - m)^2 = Q + (sum w)(m - pe)^2,
      so the pooled estimate minimises the weighted sum of squares; I^2 lies
      in [0, 1].
    * cfair(): |mean diff| <= mean |diff| <= max |diff|.
    * splfit(): with lambda = 0 the effective degrees of freedom
      sum_ij (A^-1)_ij (X'X)_ij equal the number of columns.
    * sarml(): the back-transformation of the centred and scaled
      coefficients gives the same linear predictor.
    * scrdsp(): total sum of squares = within + between.
    * rscchi(): the linearised cell totals of one PSU sum to 0 over the cells.
    * pcdtst(): |sum sqrt(T) rho| <= sum sqrt(T) when |rho| <= 1.
    * bbscal(): the raw-moment correlation (n Sxy - Sx Sy)/sqrt(...) lies
      in [-1, 1].
    * lnkpr(): the Jaccard share a/u lies in [0, 1] and is 1 exactly for
      equal sets.
    * rddens(): the local linear intercept reproduces a straight line; the
      bin heights 1/(n b) of the histogram integrate to 1.
    * rctanc(): with centred covariates the Lin coefficient equals the
      average of the arm-wise predictions' difference.
    * rcttml(): without interactions the g-computation estimate is the
      treatment coefficient.
    * exprspplr(): the DML2 estimate solves the orthogonal moment.
    * ibench(): e/(1 - e) = exp(eta) for the logistic e; the effective
      sample size (sum w)^2 / sum w^2 is at most the count.
    * ccepnl(): the mean-group deviations sum to 0; the variance is >= 0.
    * gmmpnl(): a solution of the GMM normal equations minimises the
      quadratic form J(b) = (g - G b)' W (g - G b) for W >= 0.
    * sglmx(), smixm(): the criterion of the code, m log(2 pi r/m) + m, is
      the Gaussian (REML) likelihood profiled over the scale.
    * mcartst(): each pattern's term n_j d' S^-1 d of Little's statistic
      is >= 0 for positive definite S.
    * sarfc(): BIC = AIC + k (log n - 2) is -2 loglik + k log n.
    * rtmfit(): exp(b - q s) <= exp(b) <= exp(b + q s), product exp(b)^2.
    * tlvc(): the between-item divisor (n^2 - sum n_i^2)/n is >= 0.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Nr2

open Finset Matrix

/-- apcie(): the intrinsic estimator b - (B0'b / B0'B0) B0 is orthogonal to
the null vector B0 of the design. -/
theorem ie_orth {p : ℕ} (b B : Fin p → ℝ) (hB : ∑ k, B k * B k ≠ 0) :
    ∑ k, (b k - (∑ q, B q * b q) / (∑ q, B q * B q) * B k) * B k = 0 := by
  have e : ∑ k, (b k - (∑ q, B q * b q) / (∑ q, B q * B q) * B k) * B k =
      ∑ k, B k * b k - (∑ q, B q * b q) / (∑ q, B q * B q) * ∑ k, B k * B k := by
    rw [mul_sum, ← sum_sub_distrib]
    exact sum_congr rfl fun k _ => by ring
  rw [e, div_mul_cancel₀ _ hB, sub_self]

/-- apcie(): the effect code of level lev in column l: 1 if lev = l, 0 for
the other non-last levels, -1 for the last level. -/
def ecode (nl lev l : ℕ) : ℝ := if lev < nl - 1 then (if lev = l then 1 else 0) else -1

/-- apcie(): the effect coding sums to 0 over the m + 1 levels. -/
theorem ecode_sum (m l : ℕ) (hl : l < m) : ∑ lev ∈ range (m + 1), ecode (m + 1) lev l = 0 := by
  rw [sum_range_succ, sum_congr rfl fun lev h => by rw [ecode, Nat.add_sub_cancel, if_pos (mem_range.1 h)]]
  simp [ecode, hl]

/-- apcie(): the cohort index j - i + na - 1 of age i < na and period
j < np lies in 0..na+np-2. -/
theorem coh_mem (na np i j : ℤ) (hi : 0 ≤ i ∧ i < na) (hj : 0 ≤ j ∧ j < np) :
    0 ≤ j - i + na - 1 ∧ j - i + na - 1 < na + np - 1 := by
  omega

/-- dstntst(): with pe = sum w y / sum w, sum w (y - m)^2 = Q + (sum w)(m - pe)^2
for every m, Q = sum w (y - pe)^2. -/
theorem cochq_decomp {g : ℕ} (w y : Fin g → ℝ) (hw : ∑ i, w i ≠ 0) (m : ℝ) :
    ∑ i, w i * (y i - m) ^ 2 =
      ∑ i, w i * (y i - (∑ i', w i' * y i') / ∑ i', w i') ^ 2 +
        (∑ i, w i) * (m - (∑ i', w i' * y i') / ∑ i', w i') ^ 2 := by
  set pe := (∑ i', w i' * y i') / ∑ i', w i'
  have h0 : ∑ i, w i * (y i - pe) = 0 := by
    have : ∑ i, w i * (y i - pe) = ∑ i, w i * y i - (∑ i, w i) * pe := by
      rw [sum_mul, ← sum_sub_distrib]
      exact sum_congr rfl fun i _ => by ring
    rw [this, mul_div_cancel₀ _ hw, sub_self]
  have e : ∀ i, w i * (y i - m) ^ 2 = w i * (y i - pe) ^ 2 + 2 * (pe - m) * (w i * (y i - pe)) +
      w i * (m - pe) ^ 2 := by
    intro i
    ring
  simp only [e, sum_add_distrib, ← mul_sum, ← sum_mul, h0]
  ring

/-- dstntst(): the pooled estimate minimises the weighted sum of squares
(positive weights). -/
theorem cochq_min {g : ℕ} (w y : Fin g → ℝ) (hw : 0 < ∑ i, w i) (m : ℝ) :
    ∑ i, w i * (y i - (∑ i', w i' * y i') / ∑ i', w i') ^ 2 ≤ ∑ i, w i * (y i - m) ^ 2 := by
  rw [cochq_decomp w y hw.ne' m]
  have := mul_nonneg hw.le (sq_nonneg (m - (∑ i', w i' * y i') / ∑ i', w i'))
  linarith

/-- dstntst(): I^2 = max(0, (Q - df)/Q) lies in [0, 1]. -/
theorem i2_mem (q df : ℝ) (hq : 0 < q) (hdf : 0 ≤ df) :
    0 ≤ max 0 ((q - df) / q) ∧ max 0 ((q - df) / q) ≤ 1 := by
  refine ⟨le_max_left _ _, max_le zero_le_one ?_⟩
  rw [div_le_one hq]
  linarith

/-- cfair(): the absolute mean difference is at most the mean absolute
difference. -/
theorem abs_mean_le {n : ℕ} (x : Fin n → ℝ) : |(∑ i, x i) / n| ≤ (∑ i, |x i|) / n := by
  rw [abs_div, Nat.abs_cast]
  exact div_le_div_of_nonneg_right (abs_sum_le_sum_abs _ _) (Nat.cast_nonneg n)

/-- cfair(): the mean absolute difference is at most the largest. -/
theorem meanabs_le {n : ℕ} (hn : 0 < n) (x : Fin n → ℝ) (M : ℝ) (hM : ∀ i, |x i| ≤ M) :
    (∑ i, |x i|) / n ≤ M := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  rw [div_le_iff₀ hn']
  have := sum_le_sum fun i (_ : i ∈ univ) => hM i
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at this
  linarith

/-- splfit(type = "ns"): with lambda = 0, A = X'X symmetric and invertible,
the effective degrees of freedom sum_ij (A^-1)_ij A_ij of the code equal
the number of columns. -/
theorem edf_ns {p : ℕ} (A : Matrix (Fin p) (Fin p) ℝ) (hs : A.IsSymm) (h : IsUnit A.det) :
    ∑ i, ∑ j, A⁻¹ i j * A i j = p := by
  have e : ∑ i, ∑ j, A⁻¹ i j * A i j = (A⁻¹ * A).trace := by
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by rw [hs.apply i j]
  rw [e, Matrix.nonsing_inv_mul A h, Matrix.trace_one, Fintype.card_fin]

/-- sarml(): the predictor in centred and scaled columns,
b0 + sum b_j (x_j - cm_j)/sc_j, equals the back-transformed one with
slopes b_j/sc_j and intercept b0 - sum b_j cm_j/sc_j. -/
theorem sar_back {p : ℕ} (b0 : ℝ) (b cm sc x : Fin p → ℝ) :
    b0 + ∑ j, b j * ((x j - cm j) / sc j) = (b0 - ∑ j, b j * cm j / sc j) + ∑ j, b j / sc j * x j := by
  have : ∑ j, b j * ((x j - cm j) / sc j) = ∑ j, b j / sc j * x j - ∑ j, b j * cm j / sc j := by
    rw [← sum_sub_distrib]
    exact sum_congr rfl fun j _ => by ring
  rw [this]
  ring

/-- scrdsp(): with group means mu (the residuals of each group sum to 0)
the total sum of squares about any m is within plus between. -/
theorem ss_split {n G : ℕ} (x : Fin n → ℝ) (g : Fin n → Fin G) (mu : Fin G → ℝ) (m : ℝ)
    (hmu : ∀ k, ∑ i ∈ univ.filter (fun i => g i = k), (x i - mu k) = 0) :
    ∑ i, (x i - m) ^ 2 = ∑ i, (x i - mu (g i)) ^ 2 + ∑ i, (mu (g i) - m) ^ 2 := by
  have cross : ∑ i, (x i - mu (g i)) * (mu (g i) - m) = 0 := by
    rw [← sum_fiberwise univ g]
    refine sum_eq_zero fun k _ => ?_
    rw [sum_congr rfl fun i hi => by rw [(mem_filter.1 hi).2], ← sum_mul, hmu k, zero_mul]
  have e : ∀ i, (x i - m) ^ 2 = (x i - mu (g i)) ^ 2 + 2 * ((x i - mu (g i)) * (mu (g i) - m)) +
      (mu (g i) - m) ^ 2 := by
    intro i
    ring
  simp only [e, sum_add_distrib, ← mul_sum, cross]
  ring

/-- scrdsp(): the between part is sum_k n_k (mu_k - m)^2, the code's ssb. -/
theorem ssb_eq {n G : ℕ} (g : Fin n → Fin G) (mu : Fin G → ℝ) (m : ℝ) :
    ∑ i, (mu (g i) - m) ^ 2 = ∑ k, ((univ.filter fun i => g i = k).card : ℝ) * (mu k - m) ^ 2 := by
  rw [← sum_fiberwise univ g]
  refine sum_congr rfl fun k _ => ?_
  rw [sum_congr rfl fun i hi => by rw [(mem_filter.1 hi).2], sum_const, nsmul_eq_mul]

/-- rscchi(): the linearised values (a_k - p_k wa)/sw of one PSU sum to 0
over the cells (sum_k a_k = wa, sum_k p_k = 1). -/
theorem lin_sum {K : ℕ} (a pk : Fin K → ℝ) (wa sw : ℝ) (ha : ∑ k, a k = wa) (hp : ∑ k, pk k = 1) :
    ∑ k, (a k - pk k * wa) / sw = 0 := by
  rw [← sum_div, sum_sub_distrib, ← sum_mul, ha, hp, one_mul, sub_self, zero_div]

/-- pcdtst(): with every |rho| <= 1 the CD sum is at most sum sqrt(T) in
absolute value. -/
theorem cd_bound {m : ℕ} (t rho : Fin m → ℝ) (hr : ∀ p, |rho p| ≤ 1) :
    |∑ p, Real.sqrt (t p) * rho p| ≤ ∑ p, Real.sqrt (t p) := by
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun p _ => ?_)
  rw [abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
  exact mul_le_of_le_one_right (Real.sqrt_nonneg _) (hr p)

/-- bbscal(): the raw-moment form of Cauchy-Schwarz,
(n Sxy - Sx Sy)^2 <= (n Sxx - Sx^2)(n Syy - Sy^2). -/
theorem raw_cs {n : ℕ} (x y : Fin n → ℝ) :
    ((n : ℝ) * ∑ i, x i * y i - (∑ i, x i) * ∑ i, y i) ^ 2 ≤
      ((n : ℝ) * ∑ i, x i ^ 2 - (∑ i, x i) ^ 2) * ((n : ℝ) * ∑ i, y i ^ 2 - (∑ i, y i) ^ 2) := by
  set S := ∑ i, x i
  set T := ∑ i, y i
  have h := Finset.sum_mul_sq_le_sq_mul_sq univ (fun i => (n : ℝ) * x i - S) (fun i => (n : ℝ) * y i - T)
  have c1 : ∀ i, ((n : ℝ) * x i - S) * ((n : ℝ) * y i - T) =
      (n : ℝ) ^ 2 * (x i * y i) - ((n : ℝ) * T) * x i - ((n : ℝ) * S) * y i + S * T := by
    intro i
    ring
  have c2 : ∀ i, ((n : ℝ) * x i - S) ^ 2 = (n : ℝ) ^ 2 * x i ^ 2 - (2 * (n : ℝ) * S) * x i + S ^ 2 := by
    intro i
    ring
  have c3 : ∀ i, ((n : ℝ) * y i - T) ^ 2 = (n : ℝ) ^ 2 * y i ^ 2 - (2 * (n : ℝ) * T) * y i + T ^ 2 := by
    intro i
    ring
  simp only [c1, c2, c3, sum_add_distrib, sum_sub_distrib, ← mul_sum, sum_const, card_univ,
    Fintype.card_fin, nsmul_eq_mul] at h
  rcases Nat.eq_zero_or_pos n with hn | hn
  · subst hn
    simp [S, T]
  · have hn' : (0 : ℝ) < (n : ℝ) ^ 2 := by positivity
    have key : (n : ℝ) ^ 2 * ((n : ℝ) * ∑ i, x i * y i - S * T) ^ 2 ≤
        (n : ℝ) ^ 2 * (((n : ℝ) * ∑ i, x i ^ 2 - S ^ 2) * ((n : ℝ) * ∑ i, y i ^ 2 - T ^ 2)) := by
      nlinarith [h]
    exact le_of_mul_le_mul_left key hn'

/-- bbscal(): the polarity correlation AA / sqrt(BB CC) lies in [-1, 1]. -/
theorem raw_corr {n : ℕ} (x y : Fin n → ℝ)
    (hp : 0 < ((n : ℝ) * ∑ i, x i ^ 2 - (∑ i, x i) ^ 2) * ((n : ℝ) * ∑ i, y i ^ 2 - (∑ i, y i) ^ 2)) :
    |((n : ℝ) * ∑ i, x i * y i - (∑ i, x i) * ∑ i, y i) /
        Real.sqrt (((n : ℝ) * ∑ i, x i ^ 2 - (∑ i, x i) ^ 2) * ((n : ℝ) * ∑ i, y i ^ 2 - (∑ i, y i) ^ 2))| ≤ 1 := by
  rw [abs_div, abs_of_pos (Real.sqrt_pos.mpr hp)]
  exact div_le_one_of_le₀ (Real.abs_le_sqrt (raw_cs x y)) (Real.sqrt_nonneg _)

/-- lnkpr(): the Jaccard share #(A ∩ B) / #(A ∪ B) of the modus operandi
flags lies in [0, 1] and is 1 exactly when the two sets agree. -/
theorem jac_mem {α : Type*} [DecidableEq α] (A B : Finset α) (h : (A ∪ B).Nonempty) :
    0 ≤ ((A ∩ B).card : ℝ) / (A ∪ B).card ∧ ((A ∩ B).card : ℝ) / (A ∪ B).card ≤ 1 ∧
      (((A ∩ B).card : ℝ) / (A ∪ B).card = 1 ↔ A = B) := by
  have hu : (0 : ℝ) < (A ∪ B).card := by exact_mod_cast h.card_pos
  have hle : (A ∩ B).card ≤ (A ∪ B).card := card_le_card (inter_subset_left.trans subset_union_left)
  refine ⟨by positivity, (div_le_one hu).2 (by exact_mod_cast hle), ⟨fun h1 => ?_, fun h1 => ?_⟩⟩
  · rw [div_eq_one_iff_eq hu.ne'] at h1
    have hc : (A ∪ B).card ≤ (A ∩ B).card := by exact_mod_cast h1.symm.le
    have heq : A ∩ B = A ∪ B := eq_of_subset_of_card_le (inter_subset_left.trans subset_union_left) hc
    apply Subset.antisymm
    · intro a ha
      have : a ∈ A ∩ B := heq ▸ mem_union_left B ha
      exact (mem_inter.1 this).2
    · intro a ha
      have : a ∈ A ∩ B := heq ▸ mem_union_right A ha
      exact (mem_inter.1 this).1
  · subst h1
    rw [union_self] at hu
    rw [inter_self, union_self]
    exact div_self hu.ne'

/-- rddens(): the local linear intercept (s2 t0 - s1 t1)/(s0 s2 - s1^2) is
exact for densities that are linear in u = x - c. -/
theorem ll_exact {m : ℕ} (k u : Fin m → ℝ) (al be : ℝ)
    (hdet : (∑ j, k j) * (∑ j, k j * u j * u j) - (∑ j, k j * u j) ^ 2 ≠ 0) :
    ((∑ j, k j * u j * u j) * (∑ j, k j * (al + be * u j)) -
        (∑ j, k j * u j) * (∑ j, k j * u j * (al + be * u j))) /
      ((∑ j, k j) * (∑ j, k j * u j * u j) - (∑ j, k j * u j) ^ 2) = al := by
  have e1 : ∑ j, k j * (al + be * u j) = al * ∑ j, k j + be * ∑ j, k j * u j := by
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    exact sum_congr rfl fun j _ => by ring
  have e2 : ∑ j, k j * u j * (al + be * u j) = al * ∑ j, k j * u j + be * ∑ j, k j * u j * u j := by
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    exact sum_congr rfl fun j _ => by ring
  rw [e1, e2, div_eq_iff hdet]
  ring

/-- rddens(): each of the n points adds 1/(n b) to one bin of width b, so
the histogram integrates to 1. -/
theorem hist_mass (n : ℕ) (hn : 0 < n) (b : ℝ) (hb : 0 < b) : ∑ _i : Fin n, 1 / (n * b) * b = 1 := by
  have : (0 : ℝ) < n := by exact_mod_cast hn
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
  field_simp

/-- rctanc(): with covariates centred at their sample means the average over
units of the arm-wise prediction difference b1 + sum b3_j xc_ij is the
coefficient b1 the code reports (Lin 2013). -/
theorem lin_ate {n p : ℕ} (hn : 0 < n) (x : Fin n → Fin p → ℝ) (b1 : ℝ) (b3 : Fin p → ℝ) :
    (∑ i, (b1 + ∑ j, b3 j * (x i j - (∑ i', x i' j) / n))) / n = b1 := by
  have hn' : (n : ℝ) ≠ 0 := by positivity
  have h : ∀ j, ∑ i, (x i j - (∑ i', x i' j) / n) = 0 := by
    intro j
    rw [sum_sub_distrib]
    simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp
    ring
  have h2 : ∑ i, ∑ j, b3 j * (x i j - (∑ i', x i' j) / n) = 0 := by
    rw [sum_comm]
    exact sum_eq_zero fun j _ => by rw [← mul_sum, h j, mul_zero]
  rw [sum_add_distrib, h2]
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, add_zero]
  field_simp

/-- rcttml(): without interactions q1 - q0 = c1 on every unit, so the
g-computation average is the treatment coefficient. -/
theorem gc_noint {n p : ℕ} (hn : 0 < n) (x : Fin n → Fin p → ℝ) (c0 c1 : ℝ) (cb : Fin p → ℝ) :
    (∑ i, ((c0 + c1 + ∑ j, cb j * x i j) - (c0 + ∑ j, cb j * x i j))) / n = c1 := by
  have hn' : (n : ℝ) ≠ 0 := by positivity
  simp only [add_sub_add_right_eq_sub, add_sub_cancel_left, sum_const, card_univ, Fintype.card_fin,
    nsmul_eq_mul]
  field_simp

/-- exprspplr(): theta = sum V U / sum V^2 of the cross-fitted residuals
solves the orthogonal (Neyman) moment sum (U - theta V) V = 0. -/
theorem dml_moment {m : ℕ} (U V : Fin m → ℝ) (h : ∑ i, V i * V i ≠ 0) :
    ∑ i, (U i - (∑ i', V i' * U i') / (∑ i', V i' * V i') * V i) * V i = 0 := by
  have e : ∑ i, (U i - (∑ i', V i' * U i') / (∑ i', V i' * V i') * V i) * V i =
      ∑ i, V i * U i - (∑ i', V i' * U i') / (∑ i', V i' * V i') * ∑ i, V i * V i := by
    rw [mul_sum, ← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by ring
  rw [e, div_mul_cancel₀ _ h, sub_self]

/-- ibench(): for the logistic e = 1/(1 + exp(-eta)) the weight e/(1 - e)
of the code is exp(eta). -/
theorem odds_exp (eta : ℝ) :
    (1 / (1 + Real.exp (-eta))) / (1 - 1 / (1 + Real.exp (-eta))) = Real.exp eta := by
  have h1 : 0 < Real.exp (-eta) := Real.exp_pos _
  have h2 : Real.exp (-eta) * Real.exp eta = 1 := by rw [← Real.exp_add, neg_add_cancel, Real.exp_zero]
  have h3 : (1 : ℝ) + Real.exp (-eta) ≠ 0 := by positivity
  rw [show (1 : ℝ) - 1 / (1 + Real.exp (-eta)) = Real.exp (-eta) / (1 + Real.exp (-eta)) by
    field_simp; ring]
  rw [div_div_div_cancel_right₀ h3, eq_comm, eq_div_iff h1.ne']
  linarith

/-- ibench(): the effective sample size (sum w)^2 / sum w^2 of m weights is
at most m. -/
theorem ess_le {m : ℕ} (w : Fin m → ℝ) (hw : 0 < ∑ i, w i ^ 2) : (∑ i, w i) ^ 2 / ∑ i, w i ^ 2 ≤ m := by
  have hcs := sq_sum_le_card_mul_sum_sq (s := univ) (f := w)
  simp only [card_univ, Fintype.card_fin] at hcs
  rw [div_le_iff₀ hw]
  exact hcs

/-- ccepnl(): the unit estimates' deviations from the mean-group estimate
sum to 0. -/
theorem mg_dev {nu : ℕ} (hn : 0 < nu) (b : Fin nu → ℝ) : ∑ i, (b i - (∑ i', b i') / nu) = 0 := by
  have hn' : (nu : ℝ) ≠ 0 := by positivity
  rw [sum_sub_distrib]
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
  field_simp
  ring

/-- ccepnl(): the mean-group variance sum (b_i - m)^2 / (nu (nu - 1)) is
not negative. -/
theorem mg_var_nonneg {nu : ℕ} (h : 1 < nu) (b : Fin nu → ℝ) (m : ℝ) :
    0 ≤ ∑ i, (b i - m) * (b i - m) / (nu * (nu - 1)) := by
  have : (1 : ℝ) < nu := by exact_mod_cast h
  exact sum_nonneg fun i _ => div_nonneg (mul_self_nonneg _) (by nlinarith)

/-- gmmpnl(): for a symmetric W with v'Wv >= 0 a solution bh of the normal
equations G'W(g - G bh) = 0 (the step of the code,
b = (X'Z A Z'X)^-1 X'Z A Z'y) minimises J(b) = (g - G b)' W (g - G b). -/
theorem gmm_min {m k : ℕ} (W : Matrix (Fin m) (Fin m) ℝ) (G : Matrix (Fin m) (Fin k) ℝ) (g : Fin m → ℝ)
    (hs : Wᵀ = W) (hpsd : ∀ v, 0 ≤ v ⬝ᵥ (W *ᵥ v)) (bh : Fin k → ℝ)
    (hne : Gᵀ *ᵥ (W *ᵥ (g - G *ᵥ bh)) = 0) (b : Fin k → ℝ) :
    (g - G *ᵥ bh) ⬝ᵥ (W *ᵥ (g - G *ᵥ bh)) ≤ (g - G *ᵥ b) ⬝ᵥ (W *ᵥ (g - G *ᵥ b)) := by
  set r := g - G *ᵥ bh
  set v := G *ᵥ (b - bh)
  have hr : g - G *ᵥ b = r - v := by
    simp only [r, v, mulVec_sub]
    abel
  have sym : ∀ a c : Fin m → ℝ, a ⬝ᵥ (W *ᵥ c) = c ⬝ᵥ (W *ᵥ a) := by
    intro a c
    rw [dotProduct_mulVec, dotProduct_comm, ← mulVec_transpose, hs]
  have zero : v ⬝ᵥ (W *ᵥ r) = 0 := by
    rw [dotProduct_comm, dotProduct_mulVec, ← mulVec_transpose, hne, zero_dotProduct]
  have expand : ∀ a c : Fin m → ℝ,
      (a - c) ⬝ᵥ (W *ᵥ (a - c)) = a ⬝ᵥ (W *ᵥ a) - 2 * (c ⬝ᵥ (W *ᵥ a)) + c ⬝ᵥ (W *ᵥ c) := by
    intro a c
    rw [mulVec_sub, dotProduct_sub, sub_dotProduct, sub_dotProduct, sym a c]
    ring
  rw [hr, expand r v, zero]
  linarith [hpsd v]

/-- sglmx(), smixm(): for r > 0 the criterion of the code,
m log(2 pi r/m) + m, is at most m log(2 pi s) + r/s for every scale s > 0
(m = n for ML, m = n - p for REML, r the GLS residual sum of squares). -/
theorem prof_min (m r s : ℝ) (hm : 0 < m) (hr : 0 < r) (hs : 0 < s) :
    m * Real.log (2 * Real.pi * (r / m)) + m ≤ m * Real.log (2 * Real.pi * s) + r / s := by
  have ht : 0 < r / (m * s) := by positivity
  have hl := Real.log_le_sub_one_of_pos ht
  have e : Real.log (2 * Real.pi * (r / m)) = Real.log (2 * Real.pi * s) + Real.log (r / (m * s)) := by
    rw [← Real.log_mul (by positivity) (by positivity)]
    congr 1
    field_simp
  have e2 : m * (r / (m * s)) = r / s := by
    field_simp
  rw [e]
  nlinarith [mul_le_mul_of_nonneg_left hl hm.le]

/-- sglmx(), smixm(): the bound is attained at s = r/m, so the code's value
is the minimum over the scale (the profile). -/
theorem prof_eq (m r : ℝ) (hm : 0 < m) (hr : 0 < r) :
    m * Real.log (2 * Real.pi * (r / m)) + r / (r / m) = m * Real.log (2 * Real.pi * (r / m)) + m := by
  congr 1
  field_simp

/-- mcartst(): one pattern's term n_j d' S^-1 d of Little's statistic is not
negative when S is positive definite (the code adds a ridge for this). -/
theorem little_term {p : ℕ} (S : Matrix (Fin p) (Fin p) ℝ) (hS : S.PosDef) (d : Fin p → ℝ) (nj : ℝ)
    (hn : 0 ≤ nj) : 0 ≤ nj * (d ⬝ᵥ (S⁻¹ *ᵥ d)) := by
  have := (hS.inv.posSemidef).dotProduct_mulVec_nonneg d
  simp only [star_trivial] at this
  exact mul_nonneg hn this

/-- sarfc(): with AIC = -2 ll + 2 k the code's AIC + k (log n - 2) is the
BIC -2 ll + k log n. -/
theorem bic_aic (ll k ln : ℝ) : (-2 * ll + 2 * k) + k * (ln - 2) = -2 * ll + k * ln := by ring

/-- rtmfit(): the relative risk value exp(b) lies in its Wald interval
[exp(b - q s), exp(b + q s)], whose ends multiply to exp(b)^2. -/
theorem rrv_mem (b q s : ℝ) (hq : 0 ≤ q) (hs : 0 ≤ s) :
    Real.exp (b - q * s) ≤ Real.exp b ∧ Real.exp b ≤ Real.exp (b + q * s) ∧
      Real.exp (b - q * s) * Real.exp (b + q * s) = Real.exp b ^ 2 := by
  have h := mul_nonneg hq hs
  refine ⟨Real.exp_le_exp.2 (by linarith), Real.exp_le_exp.2 (by linarith), ?_⟩
  rw [← Real.exp_add, sq, ← Real.exp_add]
  ring_nf

/-- tlvc(): with item counts c_i summing to n the divisor n^2 - sum c_i^2 of
the between-item covariance is not negative. -/
theorem tlv_den {m : ℕ} (c : Fin m → ℕ) : ∑ i, c i ^ 2 ≤ (∑ i, c i) ^ 2 := by
  rw [sq, sum_mul_sum]
  exact sum_le_sum fun i _ => by
    rw [sq]
    exact single_le_sum (f := fun j => c i * c j) (fun j _ => Nat.zero_le _) (mem_univ i)

end Crimlab.Nr2
