/-
  crimlab: inst/lean/Prim.lean

  The summary statistics of the compiled core, as functions of n real
  values.

    * cmn(): the mean of a x + b is a mean(x) + b, and the mean lies between
      any bounds on the values. A bootstrap replicate mean (cbootmean()) and
      a trimmed mean (ctrmmean()) are means of values of x, so they lie in
      the range of x; a winsorized mean (cwinsmean()) is the mean of the
      values clamped to [lo, hi], and lies there.
    * cvari(), csdev(): the sum of squares about the mean is not negative
      and the variance of a x + b is a^2 var(x); the standard deviation is
      |a| times the old one.
    * ccorr(): Cauchy-Schwarz puts the exact correlation in [-1, 1], so the
      clamp in the code removes rounding only; a positive affine change of
      either variable leaves it unchanged. ccovm(): the matrix is symmetric,
      its diagonal holds the variances and its quadratic forms are not
      negative.
    * cdistm(): the distance is symmetric, not negative, zero only between
      equal vectors, and obeys the triangle inequality.
    * cnormpdf(), cnormlpdf(): the density is positive, largest at the
      mean, and its logarithm is the formula cnormlpdf() evaluates.
    * cmom(): the excess kurtosis m4 / m2^2 - 3 is at least -2 and does not
      change under x -> a x + b.
    * cqnt(), cmed(), ciqr(), ctkyfnc(), cmad(): the type-7 quantile at
      position h, x(j) + (h - j)(x(j+1) - x(j)) with j = floor(h), lies
      between the two order statistics, does not decrease in h, returns the
      order statistic at a whole h and their midpoint at j + 1/2; so the
      interquartile range and the scaled median deviation are not negative
      and the fences enclose the quartiles.
    * cwtd(): the weighted mean lies between bounds on the values, the
      denominator of the reliability-weight variance is not negative, and
      unit weights give the mean and the n - 1 variance.
    * cipw(): a weight from a propensity clamped to [l, u] lies between 1
      and the larger of 1 / l and 1 / (1 - u).
    * cmidrk(), cspr(): midranks sum to n (n + 1) / 2 whatever the ties.
    * cunif(): the top 53 bits of a 64-bit word over 2^53 lie in [0, 1).
    * Mahalanobis distance (mahaoutl()): for a positive definite
      covariance the squared distance v' S^-1 v is not negative, and
      positive for v other than 0.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Prim

variable {n : ℕ}

/-- The mean of n values. -/
def mean (x : Fin n → ℝ) : ℝ := (∑ i, x i) / n

/-- The sum of squares about the mean. -/
def ss (x : Fin n → ℝ) : ℝ := ∑ i, (x i - mean x) ^ 2

/-- The sample variance, divisor n - 1. -/
def var (x : Fin n → ℝ) : ℝ := ss x / (n - 1)

/-- The sum of cross products about the means. -/
def sxy (x y : Fin n → ℝ) : ℝ := ∑ i, (x i - mean x) * (y i - mean y)

/-- The Pearson correlation. -/
def corr (x y : Fin n → ℝ) : ℝ := sxy x y / Real.sqrt (ss x * ss y)

/-- The mean of a x + b is a mean(x) + b. -/
theorem mean_affine (x : Fin n → ℝ) (a b : ℝ) (hn : 0 < n) :
    mean (fun i => a * x i + b) = a * mean x + b := by
  have h : (n : ℝ) ≠ 0 := by positivity
  unfold mean
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul]
  field_simp

/-- Values all at most M have a mean at most M. -/
theorem mean_le (x : Fin n → ℝ) (M : ℝ) (hn : 0 < n) (h : ∀ i, x i ≤ M) : mean x ≤ M := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  unfold mean
  rw [div_le_iff₀ hn']
  calc ∑ i, x i ≤ ∑ _i : Fin n, M := Finset.sum_le_sum fun i _ => h i
    _ = M * n := by simp [mul_comm]

/-- Values all at least m have a mean at least m. -/
theorem le_mean (x : Fin n → ℝ) (m : ℝ) (hn : 0 < n) (h : ∀ i, m ≤ x i) : m ≤ mean x := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  unfold mean
  rw [le_div_iff₀ hn']
  calc m * n = ∑ _i : Fin n, m := by simp [mul_comm]
    _ ≤ ∑ i, x i := Finset.sum_le_sum fun i _ => h i

/-- A bootstrap replicate mean, the mean of n values of x drawn at the
indices idx, lies in the range of x. -/
theorem boot_mean_mem {k : ℕ} (x : Fin k → ℝ) (idx : Fin n → Fin k) (m M : ℝ) (hn : 0 < n)
    (hm : ∀ i, m ≤ x i) (hM : ∀ i, x i ≤ M) :
    m ≤ mean (fun b => x (idx b)) ∧ mean (fun b => x (idx b)) ≤ M :=
  ⟨le_mean _ m hn fun b => hm (idx b), mean_le _ M hn fun b => hM (idx b)⟩

/-- The winsorized mean, the mean of the values clamped to [lo, hi], lies
in [lo, hi]. -/
theorem wins_mean_mem (x : Fin n → ℝ) (lo hi : ℝ) (hn : 0 < n) (h : lo ≤ hi) :
    lo ≤ mean (fun i => max lo (min hi (x i))) ∧ mean (fun i => max lo (min hi (x i))) ≤ hi :=
  ⟨le_mean _ lo hn fun _ => le_max_left _ _,
    mean_le _ hi hn fun _ => max_le h (min_le_left _ _)⟩

/-- Clamping leaves a value already in [lo, hi] as it is: winsorizing
changes the trimmed values only. -/
theorem wins_fix (v lo hi : ℝ) (h1 : lo ≤ v) (h2 : v ≤ hi) : max lo (min hi v) = v := by
  rw [min_eq_right h2, max_eq_right h1]

/-- The sum of squares about the mean is not negative. -/
theorem ss_nonneg (x : Fin n → ℝ) : 0 ≤ ss x :=
  Finset.sum_nonneg fun _ _ => sq_nonneg _

/-- The sample variance of two or more values is not negative. -/
theorem var_nonneg (x : Fin n → ℝ) (hn : 1 < n) : 0 ≤ var x := by
  have h : (1 : ℝ) < n := by exact_mod_cast hn
  exact div_nonneg (ss_nonneg x) (by linarith)

/-- The sum of squares of a x + b is a^2 times that of x. -/
theorem ss_affine (x : Fin n → ℝ) (a b : ℝ) (hn : 0 < n) :
    ss (fun i => a * x i + b) = a ^ 2 * ss x := by
  unfold ss
  rw [mean_affine x a b hn, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  ring

/-- The variance of a x + b is a^2 var(x): a shift changes nothing. -/
theorem var_affine (x : Fin n → ℝ) (a b : ℝ) (hn : 0 < n) :
    var (fun i => a * x i + b) = a ^ 2 * var x := by
  unfold var
  rw [ss_affine x a b hn, mul_div_assoc]

/-- The standard deviation with divisor n - ddof of a x + b is |a| times
that of x. -/
theorem sd_affine (x : Fin n → ℝ) (a b d : ℝ) (hn : 0 < n) :
    Real.sqrt (ss (fun i => a * x i + b) / (n - d)) = |a| * Real.sqrt (ss x / (n - d)) := by
  rw [ss_affine x a b hn, mul_div_assoc, Real.sqrt_mul (sq_nonneg a), Real.sqrt_sq_eq_abs]

/-- Cauchy-Schwarz for the centred sums. -/
theorem sxy_sq_le (x y : Fin n → ℝ) : sxy x y ^ 2 ≤ ss x * ss y :=
  Finset.sum_mul_sq_le_sq_mul_sq _ _ _

/-- The correlation lies in [-1, 1]. -/
theorem corr_abs_le_one (x y : Fin n → ℝ) : |corr x y| ≤ 1 := by
  unfold corr
  rw [abs_div, abs_of_nonneg (Real.sqrt_nonneg _)]
  exact div_le_one_of_le₀ (Real.abs_le_sqrt (sxy_sq_le x y)) (Real.sqrt_nonneg _)

/-- The cross products of a x + b and c y + d are a c times those of x and y. -/
theorem sxy_affine (x y : Fin n → ℝ) (a b c d : ℝ) (hn : 0 < n) :
    sxy (fun i => a * x i + b) (fun i => c * y i + d) = a * c * sxy x y := by
  unfold sxy
  rw [mean_affine x a b hn, mean_affine y c d hn, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  ring

/-- The correlation does not change when either variable is rescaled by a
positive factor and shifted. -/
theorem corr_affine (x y : Fin n → ℝ) (a b c d : ℝ) (hn : 0 < n) (ha : 0 < a) (hc : 0 < c) :
    corr (fun i => a * x i + b) (fun i => c * y i + d) = corr x y := by
  unfold corr
  have hac : 0 < a * c := mul_pos ha hc
  rw [sxy_affine x y a b c d hn, ss_affine x a b hn, ss_affine y c d hn,
    show a ^ 2 * ss x * (c ^ 2 * ss y) = (a * c) ^ 2 * (ss x * ss y) by ring,
    Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq hac.le, mul_div_mul_left _ _ hac.ne']

/-- The covariance of columns j and k of a table X of n rows. -/
def cov {p : ℕ} (X : Fin n → Fin p → ℝ) (j k : Fin p) : ℝ :=
  sxy (fun i => X i j) (fun i => X i k) / (n - 1)

/-- The covariance matrix is symmetric. -/
theorem cov_symm {p : ℕ} (X : Fin n → Fin p → ℝ) (j k : Fin p) : cov X j k = cov X k j := by
  unfold cov sxy
  congr 1
  exact Finset.sum_congr rfl fun i _ => mul_comm _ _

/-- The diagonal of the covariance matrix holds the column variances. -/
theorem cov_diag {p : ℕ} (X : Fin n → Fin p → ℝ) (j : Fin p) :
    cov X j j = var (fun i => X i j) := by
  unfold cov var sxy ss
  congr 1
  exact Finset.sum_congr rfl fun i _ => (sq _).symm

/-- A quadratic form in a matrix of cross products is a sum of squares. -/
theorem gram_quad {p : ℕ} (d : Fin n → Fin p → ℝ) (c : Fin p → ℝ) :
    ∑ j, ∑ k, c j * c k * (∑ i, d i j * d i k) = ∑ i, (∑ j, c j * d i j) ^ 2 := by
  symm
  simp_rw [sq, Finset.sum_mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- The covariance matrix of two or more rows is positive semidefinite:
every quadratic form c' S c is not negative. -/
theorem cov_psd {p : ℕ} (X : Fin n → Fin p → ℝ) (c : Fin p → ℝ) (hn : 1 < n) :
    0 ≤ ∑ j, ∑ k, c j * c k * cov X j k := by
  have h : (0 : ℝ) < (n : ℝ) - 1 := by
    have : (1 : ℝ) < n := by exact_mod_cast hn
    linarith
  have e : ∑ j, ∑ k, c j * c k * cov X j k =
      (∑ j, ∑ k, c j * c k *
        (∑ i, (X i j - mean fun i => X i j) * (X i k - mean fun i => X i k))) / (n - 1) := by
    rw [Finset.sum_div]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Finset.sum_div]
    refine Finset.sum_congr rfl fun k _ => ?_
    unfold cov sxy
    rw [mul_div_assoc]
  rw [e, gram_quad (fun i j => X i j - mean fun i => X i j) c]
  exact div_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _) h.le

/-- The Euclidean distance between two vectors. -/
def euc (a b : Fin n → ℝ) : ℝ := Real.sqrt (∑ i, (a i - b i) ^ 2)

/-- The distance is not negative. -/
theorem euc_nonneg (a b : Fin n → ℝ) : 0 ≤ euc a b := Real.sqrt_nonneg _

/-- The distance is symmetric. -/
theorem euc_comm (a b : Fin n → ℝ) : euc a b = euc b a := by
  unfold euc
  congr 1
  exact Finset.sum_congr rfl fun i _ => by ring

/-- The distance is zero exactly between equal vectors. -/
theorem euc_eq_zero (a b : Fin n → ℝ) : euc a b = 0 ↔ a = b := by
  unfold euc
  rw [Real.sqrt_eq_zero (Finset.sum_nonneg fun _ _ => sq_nonneg _),
    Finset.sum_eq_zero_iff_of_nonneg fun _ _ => sq_nonneg _]
  constructor
  · intro h
    funext i
    have := h i (Finset.mem_univ i)
    nlinarith [sq_nonneg (a i - b i)]
  · intro h i _
    rw [h]
    ring

/-- The triangle inequality. -/
theorem euc_triangle (a b c : Fin n → ℝ) : euc a c ≤ euc a b + euc b c := by
  have h (u v : Fin n → ℝ) :
      euc u v = dist (WithLp.toLp 2 u : EuclideanSpace ℝ (Fin n)) (WithLp.toLp 2 v) := by
    rw [EuclideanSpace.dist_eq]
    simp [euc, Real.dist_eq, sq_abs]
  rw [h, h, h]
  exact dist_triangle _ _ _

/-- The normal density with mean mu and standard deviation sigma. -/
def npdf (mu sigma x : ℝ) : ℝ :=
  Real.exp (-(x - mu) ^ 2 / (2 * sigma ^ 2)) / (sigma * Real.sqrt (2 * Real.pi))

/-- The density is positive. -/
theorem npdf_pos (mu sigma x : ℝ) (hs : 0 < sigma) : 0 < npdf mu sigma x := by
  unfold npdf
  have : 0 < Real.sqrt (2 * Real.pi) := Real.sqrt_pos.mpr (by positivity)
  positivity

/-- The logarithm of the density is the formula cnormlpdf() evaluates. -/
theorem npdf_log (mu sigma x : ℝ) (hs : 0 < sigma) :
    Real.log (npdf mu sigma x) =
      -Real.log sigma - Real.log (2 * Real.pi) / 2 - (x - mu) ^ 2 / (2 * sigma ^ 2) := by
  have h2 : 0 < Real.sqrt (2 * Real.pi) := Real.sqrt_pos.mpr (by positivity)
  unfold npdf
  rw [Real.log_div (Real.exp_pos _).ne' (by positivity), Real.log_exp,
    Real.log_mul hs.ne' h2.ne', Real.log_sqrt (by positivity)]
  ring

/-- The density is largest at the mean. -/
theorem npdf_le_mode (mu sigma x : ℝ) (hs : 0 < sigma) : npdf mu sigma x ≤ npdf mu sigma mu := by
  have h2 : 0 < Real.sqrt (2 * Real.pi) := Real.sqrt_pos.mpr (by positivity)
  unfold npdf
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply Real.exp_le_exp.mpr
  have : 0 ≤ (x - mu) ^ 2 / (2 * sigma ^ 2) := by positivity
  have e : -(x - mu) ^ 2 / (2 * sigma ^ 2) = -((x - mu) ^ 2 / (2 * sigma ^ 2)) := by ring
  rw [e]
  simp only [sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, neg_zero, zero_div]
  linarith

/-- The k-th central moment, divisor n. -/
def cm (k : ℕ) (x : Fin n → ℝ) : ℝ := (∑ i, (x i - mean x) ^ k) / n

/-- The excess kurtosis m4 / m2^2 - 3. -/
def kurt (x : Fin n → ℝ) : ℝ := cm 4 x / cm 2 x ^ 2 - 3

/-- The fourth moment is at least the square of the second. -/
theorem cm2_sq_le_cm4 (x : Fin n → ℝ) (hn : 0 < n) : cm 2 x ^ 2 ≤ cm 4 x := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have h := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := fun i => (x i - mean x) ^ 2)
  simp only [Finset.card_univ, Fintype.card_fin] at h
  have e : ∑ i, ((x i - mean x) ^ 2) ^ 2 = ∑ i, (x i - mean x) ^ 4 :=
    Finset.sum_congr rfl fun i _ => by ring
  rw [e] at h
  unfold cm
  rw [div_pow, div_le_div_iff₀ (by positivity) hn']
  calc (∑ i, (x i - mean x) ^ 2) ^ 2 * n ≤ (n * ∑ i, (x i - mean x) ^ 4) * n :=
        mul_le_mul_of_nonneg_right h hn'.le
    _ = (∑ i, (x i - mean x) ^ 4) * (n : ℝ) ^ 2 := by ring

/-- The excess kurtosis of values that are not all equal is at least -2. -/
theorem kurt_ge (x : Fin n → ℝ) (hn : 0 < n) (h2 : 0 < cm 2 x) : -2 ≤ kurt x := by
  unfold kurt
  have : 1 ≤ cm 4 x / cm 2 x ^ 2 := by
    rw [le_div_iff₀ (by positivity), one_mul]
    exact cm2_sq_le_cm4 x hn
  linarith

/-- The k-th central moment of a x + b is a^k times that of x. -/
theorem cm_affine (k : ℕ) (x : Fin n → ℝ) (a b : ℝ) (hn : 0 < n) :
    cm k (fun i => a * x i + b) = a ^ k * cm k x := by
  unfold cm
  rw [mean_affine x a b hn, ← mul_div_assoc, Finset.mul_sum]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← mul_pow]
  ring

/-- The excess kurtosis does not change under x -> a x + b, a not 0. -/
theorem kurt_affine (x : Fin n → ℝ) (a b : ℝ) (hn : 0 < n) (ha : a ≠ 0) :
    kurt (fun i => a * x i + b) = kurt x := by
  unfold kurt
  rw [cm_affine 4 x a b hn, cm_affine 2 x a b hn,
    show (a ^ 2 * cm 2 x) ^ 2 = a ^ 4 * cm 2 x ^ 2 by ring,
    mul_div_mul_left _ _ (pow_ne_zero 4 ha)]

/-- The type-7 quantile at position h of order statistics x(0), x(1), ...:
x(j) + (h - j) (x(j+1) - x(j)) with j = floor(h). -/
def q7 (x : ℕ → ℝ) (h : ℝ) : ℝ := x ⌊h⌋₊ + (h - ⌊h⌋₊) * (x (⌊h⌋₊ + 1) - x ⌊h⌋₊)

/-- The quantile lies between the two order statistics it interpolates. -/
theorem q7_mem (x : ℕ → ℝ) (h : ℝ) (hx : Monotone x) (h0 : 0 ≤ h) :
    x ⌊h⌋₊ ≤ q7 x h ∧ q7 x h ≤ x (⌊h⌋₊ + 1) := by
  have h1 := Nat.floor_le h0
  have h2 := Nat.lt_floor_add_one h
  have h3 : x ⌊h⌋₊ ≤ x (⌊h⌋₊ + 1) := hx (Nat.le_succ _)
  unfold q7
  constructor <;> nlinarith

/-- At a whole position the quantile is the order statistic itself: the
minimum at p = 0 and the maximum at p = 1. -/
theorem q7_int (x : ℕ → ℝ) (j : ℕ) : q7 x (j : ℝ) = x j := by
  unfold q7
  simp

/-- Half way between two positions the quantile is the midpoint of the two
order statistics: the median of an even number of values. -/
theorem q7_half (x : ℕ → ℝ) (j : ℕ) : q7 x ((j : ℝ) + 1 / 2) = (x j + x (j + 1)) / 2 := by
  have hf : ⌊(j : ℝ) + 1 / 2⌋₊ = j := by
    rw [Nat.floor_eq_iff (by positivity)]
    constructor <;> linarith
  unfold q7
  rw [hf]
  ring

/-- The quantile does not decrease in the position, so not in p. -/
theorem q7_mono (x : ℕ → ℝ) (h h' : ℝ) (hx : Monotone x) (h0 : 0 ≤ h) (hh : h ≤ h') :
    q7 x h ≤ q7 x h' := by
  have h0' : 0 ≤ h' := h0.trans hh
  have hj : ⌊h⌋₊ ≤ ⌊h'⌋₊ := Nat.floor_le_floor hh
  rcases hj.eq_or_lt with e | l
  · have h3 : x ⌊h⌋₊ ≤ x (⌊h⌋₊ + 1) := hx (Nat.le_succ _)
    unfold q7
    rw [← e]
    nlinarith
  · exact (q7_mem x h hx h0).2.trans ((hx l).trans (q7_mem x h' hx h0').1)

/-- The interquartile range is not negative. -/
theorem iqr_nonneg (x : ℕ → ℝ) (m : ℝ) (hx : Monotone x) (hm : 0 ≤ m) :
    0 ≤ q7 x (m * 0.75) - q7 x (m * 0.25) := by
  have := q7_mono x (m * 0.25) (m * 0.75) hx (by positivity) (by nlinarith)
  linarith

/-- Tukey's fences enclose the quartiles q1 <= q3 for k from 0. -/
theorem fences (q1 q3 k : ℝ) (hq : q1 ≤ q3) (hk : 0 ≤ k) :
    q1 - k * (q3 - q1) ≤ q1 ∧ q3 ≤ q3 + k * (q3 - q1) := by
  constructor <;> nlinarith

/-- The scaled median absolute deviation is not negative: a quantile of
ordered absolute deviations d, times a constant from 0. -/
theorem mad_nonneg (d : ℕ → ℝ) (c h : ℝ) (hd : Monotone d) (h0 : 0 ≤ h) (hc : 0 ≤ c)
    (hp : ∀ j, 0 ≤ d j) : 0 ≤ c * q7 d h :=
  mul_nonneg hc ((hp _).trans (q7_mem d h hd h0).1)

/-- The weighted mean. -/
def wmean (w x : Fin n → ℝ) : ℝ := (∑ i, w i * x i) / ∑ i, w i

/-- The weighted mean is at most any upper bound on the values. -/
theorem wmean_le (w x : Fin n → ℝ) (M : ℝ) (hw : ∀ i, 0 ≤ w i) (hW : 0 < ∑ i, w i)
    (h : ∀ i, x i ≤ M) : wmean w x ≤ M := by
  unfold wmean
  rw [div_le_iff₀ hW, Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => by nlinarith [hw i, h i]

/-- The weighted mean is at least any lower bound on the values. -/
theorem le_wmean (w x : Fin n → ℝ) (m : ℝ) (hw : ∀ i, 0 ≤ w i) (hW : 0 < ∑ i, w i)
    (h : ∀ i, m ≤ x i) : m ≤ wmean w x := by
  unfold wmean
  rw [le_div_iff₀ hW, Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => by nlinarith [hw i, h i]

/-- Weights from 0 have a sum of squares at most the square of their sum. -/
theorem sum_sq_le_sq_sum (w : Fin n → ℝ) (hw : ∀ i, 0 ≤ w i) :
    ∑ i, w i ^ 2 ≤ (∑ i, w i) ^ 2 := by
  rw [sq (∑ i, w i), Finset.sum_mul]
  refine Finset.sum_le_sum fun i _ => ?_
  have : w i ≤ ∑ j, w j := Finset.single_le_sum (fun j _ => hw j) (Finset.mem_univ i)
  nlinarith [hw i]

/-- The divisor of the reliability-weight variance, sum w - sum w^2 / sum w,
is not negative, so neither is the weighted variance. -/
theorem wvar_den_nonneg (w : Fin n → ℝ) (hw : ∀ i, 0 ≤ w i) (hW : 0 < ∑ i, w i) :
    0 ≤ ∑ i, w i - (∑ i, w i ^ 2) / ∑ i, w i := by
  rw [sub_nonneg, div_le_iff₀ hW, ← sq]
  exact sum_sq_le_sq_sum w hw

/-- With every weight 1 the weighted mean is the mean. -/
theorem wmean_one (x : Fin n → ℝ) : wmean (fun _ => 1) x = mean x := by
  unfold wmean mean
  simp

/-- With every weight 1 the divisor of the weighted variance is n - 1. -/
theorem wvar_den_one (hn : 0 < n) :
    ∑ _i : Fin n, (1 : ℝ) - (∑ _i : Fin n, (1 : ℝ) ^ 2) / ∑ _i : Fin n, (1 : ℝ) = n - 1 := by
  have h : (n : ℝ) ≠ 0 := by positivity
  simp [h]

/-- The inverse-probability weight of a propensity e clamped to [l, u]. -/
def ipw (t : Bool) (e l u : ℝ) : ℝ :=
  if t then 1 / min (max e l) u else 1 / (1 - min (max e l) u)

/-- A clamped weight is at least 1 and at most the larger of 1 / l and
1 / (1 - u): 100 with the default bounds. -/
theorem ipw_bounds (t : Bool) (e l u : ℝ) (hl : 0 < l) (hlu : l ≤ u) (hu : u < 1) :
    1 ≤ ipw t e l u ∧ ipw t e l u ≤ max (1 / l) (1 / (1 - u)) := by
  have h1 : l ≤ min (max e l) u := le_min (le_max_right _ _) hlu
  have h2 : min (max e l) u ≤ u := min_le_right _ _
  unfold ipw
  cases t
  · simp only [Bool.false_eq_true, ↓reduceIte]
    constructor
    · rw [le_div_iff₀ (by linarith)]
      linarith
    · exact le_max_of_le_right (one_div_le_one_div_of_le (by linarith) (by linarith))
  · simp only [↓reduceIte]
    constructor
    · rw [le_div_iff₀ (by linarith)]
      linarith
    · exact le_max_of_le_left (one_div_le_one_div_of_le hl h1)

/-- The midrank of value i: the number of smaller values plus half of one
more than the number of values equal to it. -/
def mrk (x : Fin n → ℝ) (i : Fin n) : ℝ :=
  (∑ j, if x j < x i then (1 : ℝ) else 0) + ((∑ j, if x j = x i then (1 : ℝ) else 0) + 1) / 2

/-- Midranks sum to n (n + 1) / 2 whatever the ties. -/
theorem mrk_sum (x : Fin n → ℝ) : ∑ i, mrk x i = (n : ℝ) * (n + 1) / 2 := by
  have key : ∀ i j, (if x j < x i then (1 : ℝ) else 0) + (if x i < x j then (1 : ℝ) else 0) +
      (if x j = x i then (1 : ℝ) else 0) = 1 := by
    intro i j
    rcases lt_trichotomy (x j) (x i) with h | h | h
    · simp [h, h.ne, h.not_gt]
    · simp [h]
    · simp [h, h.ne', h.not_gt]
  have hA : ∑ i, ∑ j, (if x j < x i then (1 : ℝ) else 0) =
      ∑ i, ∑ j, (if x i < x j then (1 : ℝ) else 0) := Finset.sum_comm
  have hT : ∑ i, ∑ j, ((if x j < x i then (1 : ℝ) else 0) + (if x i < x j then (1 : ℝ) else 0) +
      (if x j = x i then (1 : ℝ) else 0)) = (n : ℝ) * n := by
    simp [key]
  simp only [Finset.sum_add_distrib] at hT
  unfold mrk
  rw [Finset.sum_add_distrib, ← Finset.sum_div, Finset.sum_add_distrib]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one]
  linarith

/-- The top 53 bits of a 64-bit word, over 2^53, lie in [0, 1). -/
theorem unif_mem (z : ℕ) (hz : z < 2 ^ 64) :
    0 ≤ ((z / 2 ^ 11 : ℕ) : ℝ) / 2 ^ 53 ∧ ((z / 2 ^ 11 : ℕ) : ℝ) / 2 ^ 53 < 1 := by
  have h : z / 2 ^ 11 < 2 ^ 53 := by
    rw [Nat.div_lt_iff_lt_mul (by norm_num)]
    calc z < 2 ^ 64 := hz
      _ = 2 ^ 53 * 2 ^ 11 := by norm_num
  have h' : ((z / 2 ^ 11 : ℕ) : ℝ) < 2 ^ 53 := by exact_mod_cast h
  constructor
  · positivity
  · rw [div_lt_one (by positivity)]
    exact h'

open Matrix in
/-- mahaoutl(): for a positive definite covariance S the squared
Mahalanobis distance v' S^-1 v is not negative, and positive for every v
other than 0, so the square root the code takes is a real distance. This is
exact arithmetic: a rounded inverse can still give a tiny negative value. -/
theorem maha_pos {p : ℕ} (S : Matrix (Fin p) (Fin p) ℝ) (hS : S.PosDef) (v : Fin p → ℝ) :
    0 ≤ v ⬝ᵥ (S⁻¹ *ᵥ v) ∧ (v ≠ 0 → 0 < v ⬝ᵥ (S⁻¹ *ᵥ v)) := by
  have h := hS.inv
  refine ⟨by simpa using h.posSemidef.dotProduct_mulVec_nonneg v, fun hv => by simpa using h.dotProduct_mulVec_pos hv⟩

end Crimlab.Prim
