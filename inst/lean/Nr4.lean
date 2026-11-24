/-
  crimlab: inst/lean/Nr4.lean

  Kernels, likelihood pieces, samplers' steps and series, read from the code.

    * chmb(): the window statistic s - w m1 m2 of the code is the centred
      cross product.
    * dstfit(): the Hill estimate k / sum log(x_(n-i)/x_(n-k)) does not change
      when the data are rescaled.
    * gmixlr(): the stable log-sum-exp m + log1p(exp(min - m)) is
      log(exp a + exp b); shape s/omega^2 and scale mu omega^2 give the mean
      peak height s mu.
    * gmmubm(): the adaptation weight ng/(ng + tau) lies in [0, 1) and the
      adapted mean lies between the data mean and the background mean.
    * ltrlrng(): the inverse cube lateral range 1 - exp(-W^2/(4 pi d^2)) and
      the navigation-smeared definite range h (F(x + r) - F(x - r)) lie in
      [0, 1].
    * swpwdth(): the trapezoid sum of the code is exact for a constant
      detection probability and not negative for p >= 0 on sorted x.
    * optsqr(): e0 = sqrt(2 log 2) is the median radius of the circular
      normal; the remaining probability stays in [0, 1] and the cumulative
      success does not fall.
    * pedlr(): every row of the mutation matrices (equal and stepwise)
      sums to 1.
    * semilr(): 10^(sum (log10 lp - log10 ld)) = prod lp/ld.
    * sfrail(), sfcure(): the gradients of the code are the derivatives of
      its log-likelihood terms (in eta, in log rho, in the cure parameter).
    * sthwk(): the conditional intensity is at least the background mu;
      the logit transform of the branching ratio is undone exactly.
    * mvhwk(): one power-iteration value with a normalised vector is >= 1,
      so the reported branching estimate lambda - 1 is >= 0.
    * synexp(): the synthetic exposure logistic(eta) pop lies in [0, pop].
    * tfrp(): the recursion p_y = p_(y-1) v / y from exp(-v) is the Poisson
      probability; the persistence products stay in [0, 1].
    * tlvlr(): log10 LR = l / log 10 for the natural-log LR l.
    * tpsurf(): the side conditions make the radial part orthogonal to
      every affine function; affine data are reproduced by a = 0.
    * cgamcdf(): the series of P(a, x) for a >= 1, x < a + 1: its terms
      t_n = t_(n-1) x/(a + n) are >= 0 and grow with x; the partial sums are
      >= 1 and grow with x and with the number of terms.
    * wrdfsh(): the curvature -1 - sum beta^2 mu is <= -1, and the Newton
      step -g/h is an ascent direction no longer than |g|.
    * amscal(): the stimulus weights |b_i| / sum |b| * n sum to n.
    * bamscl(), dynirt(): standardised positions sum to 0.
    * bmdsf(), bunfld(): log D - 0.5 log d2 = log(D / sqrt d2).
    * cjrirt(): the conditional precision v'(X'X + I/bv)v > 0 for v /= 0.
    * anomin(): the minority share min(y, c - y)/max(c, 1) is at most 1/2.
    * ordirt(), dynirt(): the truncated draw min(max(o, lo), hi) lies in
      [lo, hi]; category intervals of increasing cutpoints do not overlap.
    * bayord(): step size eps > 0 and ceil(1.5/eps) leapfrog steps give a
      trajectory length of at least 1.5.
    * nombt(): the simulated vote probability exceeds 1/2 exactly when the
      projection exceeds the cutting point.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Nr4

open Finset

/-- chmb(): the code's s - w m1 m2 (s the raw window cross product, m1, m2
the window means) is the centred cross product. -/
theorem win_cov {w : ℕ} (hw : 0 < w) (a b : Fin w → ℝ) :
    ∑ k, (a k - (∑ k', a k') / w) * (b k - (∑ k', b k') / w) =
      ∑ k, a k * b k - w * ((∑ k, a k) / w) * ((∑ k, b k) / w) := by
  set ma := (∑ k', a k') / w
  set mb := (∑ k', b k') / w
  have hw' : (w : ℝ) ≠ 0 := by positivity
  have ha : ∑ k, a k = w * ma := by simp only [ma]; field_simp
  have hb : ∑ k, b k = w * mb := by simp only [mb]; field_simp
  have e : ∀ k, (a k - ma) * (b k - mb) = a k * b k - mb * a k - ma * b k + ma * mb := by
    intro k
    ring
  simp only [e, sum_add_distrib, sum_sub_distrib, ← mul_sum, sum_const, card_univ, Fintype.card_fin,
    nsmul_eq_mul, ha, hb]
  ring

/-- dstfit(): the Hill estimate k / sum log(x_i / x0) is unchanged when the
upper order statistics x_i and the threshold x0 are scaled by c > 0. -/
theorem hill_scale {k : ℕ} (x : Fin k → ℝ) (x0 c : ℝ) (hc : 0 < c) :
    (k : ℝ) / ∑ i, Real.log (c * x i / (c * x0)) = k / ∑ i, Real.log (x i / x0) := by
  congr 2
  ext i
  rw [mul_div_mul_left _ _ hc.ne']

/-- gmixlr(): the stable form max + log(1 + exp(min - max)) of the code is
log(exp a + exp b). -/
theorem lse_eq (a b : ℝ) :
    max a b + Real.log (1 + Real.exp (min a b - max a b)) = Real.log (Real.exp a + Real.exp b) := by
  rcases le_total a b with h | h
  · rw [max_eq_right h, min_eq_left h]
    have e : Real.exp a + Real.exp b = Real.exp b * (1 + Real.exp (a - b)) := by
      rw [mul_add, mul_one, ← Real.exp_add]
      ring_nf
    rw [e, Real.log_mul (Real.exp_pos _).ne' (add_pos one_pos (Real.exp_pos _)).ne', Real.log_exp]
  · rw [max_eq_left h, min_eq_right h]
    have e : Real.exp a + Real.exp b = Real.exp a * (1 + Real.exp (b - a)) := by
      rw [mul_add, mul_one, ← Real.exp_add]
      ring_nf
    rw [e, Real.log_mul (Real.exp_pos _).ne' (add_pos one_pos (Real.exp_pos _)).ne', Real.log_exp]

/-- gmixlr(): with shape s / omega^2 and scale mu omega^2 the gamma mean of a
peak is s mu (s the contributed dose). -/
theorem gam_mean (s mu om : ℝ) (h : om ≠ 0) : s / (om * om) * (mu * om * om) = s * mu := by
  field_simp

/-- gmmubm(): the adaptation weight al = ng/(ng + tau) lies in [0, 1) and
the adapted mean al em + (1 - al) mu lies between em and mu. -/
theorem map_mem (ng tau em mu : ℝ) (hn : 0 ≤ ng) (ht : 0 < tau) :
    0 ≤ ng / (ng + tau) ∧ ng / (ng + tau) < 1 ∧
      min em mu ≤ ng / (ng + tau) * em + (1 - ng / (ng + tau)) * mu ∧
      ng / (ng + tau) * em + (1 - ng / (ng + tau)) * mu ≤ max em mu := by
  have hd : 0 < ng + tau := by linarith
  have h0 : 0 ≤ ng / (ng + tau) := div_nonneg hn hd.le
  have h1 : ng / (ng + tau) < 1 := by
    rw [div_lt_one hd]
    linarith
  have hb : 0 ≤ 1 - ng / (ng + tau) := by linarith
  refine ⟨h0, h1, ?_, ?_⟩
  · nlinarith [mul_le_mul_of_nonneg_left (min_le_left em mu) h0,
      mul_le_mul_of_nonneg_left (min_le_right em mu) hb]
  · nlinarith [mul_le_mul_of_nonneg_left (le_max_left em mu) h0,
      mul_le_mul_of_nonneg_left (le_max_right em mu) hb]

/-- ltrlrng(model = "invcube"): 1 - exp(-W^2/(4 pi d^2)) lies in [0, 1]. -/
theorem lr_inv_mem (W d : ℝ) :
    0 ≤ 1 - Real.exp (-(W * W) / (4 * Real.pi * (d * d))) ∧
      1 - Real.exp (-(W * W) / (4 * Real.pi * (d * d))) ≤ 1 := by
  have h : 0 ≤ (W * W) / (4 * Real.pi * (d * d)) :=
    div_nonneg (mul_self_nonneg W) (mul_nonneg (by positivity) (mul_self_nonneg d))
  rw [neg_div]
  constructor
  · have := Real.exp_le_one_iff.2 (neg_nonpos.2 h)
    linarith
  · have := Real.exp_pos (-((W * W) / (4 * Real.pi * (d * d))))
    linarith

/-- ltrlrng(model = "definite" or "mbeta", navsd > 0): with a distribution
function F (values in [0, 1], nondecreasing) and 0 <= h <= 1, r >= 0 the
smeared range h (F(x + r) - F(x - r)) lies in [0, 1]. -/
theorem lr_def_mem (F : ℝ → ℝ) (hF : Monotone F) (h0 : ∀ x, 0 ≤ F x) (h1 : ∀ x, F x ≤ 1) (h x r : ℝ)
    (hh : 0 ≤ h) (hh1 : h ≤ 1) (hr : 0 ≤ r) :
    0 ≤ h * (F (x + r) - F (x - r)) ∧ h * (F (x + r) - F (x - r)) ≤ 1 := by
  have hm : F (x - r) ≤ F (x + r) := hF (by linarith)
  have hd : F (x + r) - F (x - r) ≤ 1 := by linarith [h0 (x - r), h1 (x + r)]
  exact ⟨mul_nonneg hh (by linarith), by nlinarith⟩

/-- swpwdth(): the trapezoid sum of the code is exact for a constant
probability c: c (x_n - x_0). -/
theorem trap_const (x : ℕ → ℝ) (c : ℝ) (n : ℕ) :
    ∑ i ∈ range n, (x (i + 1) - x i) * (c + c) / 2 = c * (x n - x 0) := by
  have e : ∀ i, (x (i + 1) - x i) * (c + c) / 2 = c * (x (i + 1) - x i) := by
    intro i
    ring
  simp only [e, ← mul_sum, sum_range_sub]

/-- swpwdth(): on sorted x with p >= 0 the sweep width is not negative. -/
theorem trap_nonneg (x p : ℕ → ℝ) (n : ℕ) (hx : ∀ i, x i ≤ x (i + 1)) (hp : ∀ i, 0 ≤ p i) :
    0 ≤ ∑ i ∈ range n, (x (i + 1) - x i) * (p (i + 1) + p i) / 2 :=
  sum_nonneg fun i _ => div_nonneg (mul_nonneg (by linarith [hx i]) (add_nonneg (hp _) (hp _))) zero_le_two

/-- optsqr(): e0 = sqrt(2 log 2): the circular normal puts half its mass
within e0 standard deviations, 1 - exp(-e0^2/2) = 1/2. -/
theorem e0_half : 1 - Real.exp (-(Real.sqrt (2 * Real.log 2)) ^ 2 / 2) = 1 / 2 := by
  have h2 : 0 ≤ 2 * Real.log 2 := by have := Real.log_nonneg (by norm_num : (1 : ℝ) ≤ 2); linarith
  rw [Real.sq_sqrt h2, show -(2 * Real.log 2) / 2 = -Real.log 2 by ring, Real.exp_neg,
    Real.exp_log (by norm_num)]
  norm_num

/-- optsqr(): with mass 0 <= ms <= left and detection 0 <= pd <= 1 the
remaining probability left - ms pd stays in [0, left], so the cumulative
success 1 - left does not fall. -/
theorem left_step (left ms pd : ℝ) (h0 : 0 ≤ ms) (h1 : ms ≤ left) (p0 : 0 ≤ pd) (p1 : pd ≤ 1) :
    0 ≤ left - ms * pd ∧ left - ms * pd ≤ left ∧ 1 - left ≤ 1 - (left - ms * pd) := by
  have := mul_nonneg h0 p0
  have : ms * pd ≤ ms := mul_le_of_le_one_right h0 p1
  refine ⟨by linarith, by linarith, by linarith⟩

/-- pedlr(): the equal mutation model, 1 - rate on the diagonal and
rate/(na - 1) elsewhere: every row sums to 1. -/
theorem mut_eq_row {na : ℕ} (h : 2 ≤ na) (rate : ℝ) (i : Fin na) :
    ∑ j, (if j = i then 1 - rate else rate / ((na : ℝ) - 1)) = 1 := by
  rw [← add_sum_erase _ _ (mem_univ i), if_pos rfl,
    sum_congr rfl fun j hj => if_neg (ne_of_mem_erase hj), sum_const, card_erase_of_mem (mem_univ i),
    card_univ, Fintype.card_fin, nsmul_eq_mul]
  have h1 : (1 : ℝ) < na := by exact_mod_cast (show 1 < na by omega)
  have hc : ((na - 1 : ℕ) : ℝ) = (na : ℝ) - 1 := by
    rw [Nat.cast_sub (by omega)]
    simp
  rw [hc]
  have h2 : (na : ℝ) - 1 ≠ 0 := (by linarith : (0 : ℝ) < na - 1).ne'
  field_simp
  ring

/-- pedlr(): the stepwise model, 1 - rate on the diagonal and
rate r_j / sum_(j /= i) r_j elsewhere: every row sums to 1. -/
theorem mut_step_row {na : ℕ} (rate : ℝ) (i : Fin na) (r : Fin na → ℝ)
    (ht : ∑ j ∈ univ.erase i, r j ≠ 0) :
    ∑ j, (if j = i then 1 - rate else rate * r j / ∑ j' ∈ univ.erase i, r j') = 1 := by
  rw [← add_sum_erase _ _ (mem_univ i), if_pos rfl,
    sum_congr rfl fun j hj => if_neg (ne_of_mem_erase hj), ← sum_div, ← mul_sum, mul_div_assoc,
    div_self ht]
  ring

/-- semilr(): the likelihood ratio 10^(sum_l (log10 lp_l - log10 ld_l)) of
the code is the product of the per-locus ratios. -/
theorem lr_prod {L : ℕ} (lp ld : Fin L → ℝ) (hp : ∀ l, 0 < lp l) (hd : ∀ l, 0 < ld l) :
    (10 : ℝ) ^ (∑ l, (Real.logb 10 (lp l) - Real.logb 10 (ld l))) = ∏ l, lp l / ld l := by
  rw [Real.rpow_sum_of_pos (by norm_num)]
  refine prod_congr rfl fun l _ => ?_
  rw [Real.rpow_sub (by norm_num), Real.rpow_logb (by norm_num) (by norm_num) (hp l),
    Real.rpow_logb (by norm_num) (by norm_num) (hd l)]

/-- sfrail(), sfcure(): the derivative in the linear predictor eta of the
term d (c + eta) - exp(a + eta) is d - exp(a + eta), the code's d - hc. -/
theorem wb_deta (d c a eta : ℝ) :
    HasDerivAt (fun e => d * (c + e) - Real.exp (a + e)) (d - Real.exp (a + eta)) eta := by
  have h1 := ((hasDerivAt_id' eta).const_add c).const_mul d
  have h2 := ((hasDerivAt_id' eta).const_add a).exp
  convert h1.sub h2 using 1
  ring

/-- sfrail(): the derivative in v = log rho of the Weibull term
d (v + (e^v - 1) log t + eta) - exp(e^v log t + eta) is
d (1 + rho log t) - hc rho log t, the code's g[0] (rho = e^v). -/
theorem wb_dv0 (d lt eta v : ℝ) :
    HasDerivAt (fun v => d * (v + (Real.exp v - 1) * lt + eta) - Real.exp (Real.exp v * lt + eta))
      (d * (1 + Real.exp v * lt) - Real.exp (Real.exp v * lt + eta) * (Real.exp v * lt)) v := by
  have he := Real.hasDerivAt_exp v
  have h1 := ((((hasDerivAt_id' v).add ((he.sub_const 1).mul_const lt)).add_const eta)).const_mul d
  have h2 := ((he.mul_const lt).add_const eta).exp
  convert h1.sub h2 using 1

/-- sfcure(): the derivative in the cure parameter v of
d (k + v - G) - exp(eta) (1 - exp(-G)), G = exp(v + c), is
d (1 - G) - exp(eta) exp(-G) G, the code's g[1]. -/
theorem cure_dv1 (d k c eta v : ℝ) :
    HasDerivAt (fun v => d * (k + v - Real.exp (v + c)) - Real.exp eta * (1 - Real.exp (-Real.exp (v + c))))
      (d * (1 - Real.exp (v + c)) - Real.exp eta * (Real.exp (-Real.exp (v + c)) * Real.exp (v + c))) v := by
  have hG := ((hasDerivAt_id' v).add_const c).exp
  have h1 := (((hasDerivAt_id' v).const_add k).sub hG).const_mul d
  have h2 := ((hG.fun_neg.exp).const_sub 1).const_mul (Real.exp eta)
  convert h1.sub h2 using 1
  ring

/-- sthwk(): with alpha, omega >= 0 and sigma^2 > 0 the conditional
intensity mu + sum alpha omega exp(-omega dt) exp(-dd/(2 s2))/(2 pi s2) is at
least the background mu. -/
theorem st_lam_ge {n : ℕ} (mu al om s2 : ℝ) (dt dd : Fin n → ℝ) (hal : 0 ≤ al) (hom : 0 ≤ om)
    (hs : 0 < s2) :
    mu ≤ mu + ∑ j, al * om * Real.exp (-om * dt j) * Real.exp (-(dd j) / (2 * s2)) / (2 * Real.pi * s2) :=
  le_add_of_nonneg_right (sum_nonneg fun j _ => div_nonneg (mul_nonneg (mul_nonneg (mul_nonneg hal hom)
    (Real.exp_pos _).le) (Real.exp_pos _).le) (by positivity))

/-- sthwk(): the branching ratio s in (0, 1) is optimised on the logit scale
u = log(s/(1 - s)); the back-transform 1/(1 + exp(-u)) returns s. -/
theorem logit_inv (s : ℝ) (h0 : 0 < s) (h1 : s < 1) :
    1 / (1 + Real.exp (-Real.log (s / (1 - s)))) = s := by
  have h2 : 0 < 1 - s := by linarith
  rw [Real.exp_neg, Real.exp_log (div_pos h0 h2)]
  field_simp
  ring

/-- mvhwk(): with a nonnegative excitation matrix and a nonnegative vector
whose largest entry v_c is 1, the power-iteration value v_c + sum A v is at
least 1, so the reported spectral estimate lambda - 1 is not negative. -/
theorem pw_ge {k : ℕ} (A : Fin k → Fin k → ℝ) (v : Fin k → ℝ) (hA : ∀ c l, 0 ≤ A c l) (hv : ∀ l, 0 ≤ v l)
    (c : Fin k) (hc : v c = 1) : 1 ≤ v c + ∑ l, A c l * v l := by
  have := sum_nonneg fun l (_ : l ∈ univ) => mul_nonneg (hA c l) (hv l)
  linarith

/-- synexp(): the synthetic exposure logistic(eta) pop lies in [0, pop]. -/
theorem syn_mem (eta pop : ℝ) (hp : 0 ≤ pop) :
    0 ≤ 1 / (1 + Real.exp (-eta)) * pop ∧ 1 / (1 + Real.exp (-eta)) * pop ≤ pop := by
  have h1 : 0 < 1 + Real.exp (-eta) := by positivity
  have h2 : 1 / (1 + Real.exp (-eta)) ≤ 1 := by
    rw [div_le_one h1]
    linarith [Real.exp_pos (-eta)]
  exact ⟨by positivity, mul_le_of_le_one_left hp h2⟩

/-- tfrp(): the recursion of the code, p_0 = exp(-v), p_(y+1) = p_y v/(y + 1). -/
def pk (v : ℝ) : ℕ → ℝ
  | 0 => Real.exp (-v)
  | y + 1 => pk v y * (v / (y + 1))

/-- tfrp(): the recursion gives the Poisson probability exp(-v) v^y / y!. -/
theorem pk_eq (v : ℝ) (y : ℕ) : pk v y = Real.exp (-v) * v ^ y / y.factorial := by
  induction y with
  | zero => simp [pk]
  | succ y ih =>
    rw [pk, ih, Nat.factorial_succ]
    push_cast
    field_simp
    ring

/-- tfrp(): the persistence product prod (1 - l_h) with losses in [0, 1]
lies in [0, 1]. -/
theorem pers_mem {H : ℕ} (l : Fin H → ℝ) (h0 : ∀ h, 0 ≤ l h) (h1 : ∀ h, l h ≤ 1) :
    0 ≤ ∏ h, (1 - l h) ∧ ∏ h, (1 - l h) ≤ 1 :=
  ⟨prod_nonneg fun h _ => by linarith [h1 h],
    prod_le_one₀ (fun h _ => by linarith [h1 h]) fun h _ => by linarith [h0 h]⟩

/-- tlvlr(): the reported log10 LR l / log 10 is log10 of the LR exp(l). -/
theorem l10 (l : ℝ) : Real.logb 10 (Real.exp l) = l / Real.log 10 := by
  rw [Real.logb, Real.log_exp]

/-- tpsurf(): the side conditions sum a = 0, sum a x = 0, sum a y = 0 of the
code's system make the radial coefficients orthogonal to every affine
function. -/
theorem tps_side {n : ℕ} (a x y : Fin n → ℝ) (h0 : ∑ j, a j = 0) (h1 : ∑ j, a j * x j = 0)
    (h2 : ∑ j, a j * y j = 0) (c0 c1 c2 : ℝ) : ∑ j, a j * (c0 + c1 * x j + c2 * y j) = 0 := by
  have e : ∀ j, a j * (c0 + c1 * x j + c2 * y j) = c0 * a j + c1 * (a j * x j) + c2 * (a j * y j) := by
    intro j
    ring
  simp only [e, sum_add_distrib, ← mul_sum, h0, h1, h2]
  ring

/-- tpsurf(): affine data z = b0 + b1 x + b2 y solve the code's system with
a = 0: every interpolation row and every side condition holds. -/
theorem tps_affine {n : ℕ} (phi : Fin n → Fin n → ℝ) (lam : ℝ) (x y : Fin n → ℝ) (b0 b1 b2 : ℝ) (i : Fin n) :
    ∑ j, (phi i j + if i = j then lam else 0) * 0 + (b0 + b1 * x i + b2 * y i) = b0 + b1 * x i + b2 * y i ∧
      ∑ _j : Fin n, (0 : ℝ) * 1 = 0 ∧ ∑ j, (0 : ℝ) * x j = 0 ∧ ∑ j, (0 : ℝ) * y j = 0 := by
  simp

/-- cgamcdf(): the terms of the series branch (a >= 1, x < a + 1): t_0 = 1,
t_(n+1) = t_n x/(a + n + 1), as in the loop (ap += 1; t *= x/ap). -/
def gterm (a x : ℝ) : ℕ → ℝ
  | 0 => 1
  | n + 1 => gterm a x n * (x / (a + (n + 1)))

theorem gterm_nonneg (a x : ℝ) (ha : 0 ≤ a) (hx : 0 ≤ x) : ∀ n, 0 ≤ gterm a x n
  | 0 => by simp [gterm]
  | n + 1 => by
    rw [gterm]
    exact mul_nonneg (gterm_nonneg a x ha hx n) (div_nonneg hx (by positivity))

/-- cgamcdf(): every term grows with x (x >= 0). -/
theorem gterm_mono (a : ℝ) (ha : 0 ≤ a) {x y : ℝ} (hx : 0 ≤ x) (hxy : x ≤ y) :
    ∀ n, gterm a x n ≤ gterm a y n
  | 0 => le_rfl
  | n + 1 => by
    rw [gterm, gterm]
    have hd : 0 < a + ((n : ℝ) + 1) := by positivity
    exact mul_le_mul (gterm_mono a ha hx hxy n) (div_le_div_of_nonneg_right hxy hd.le)
      (div_nonneg hx hd.le) (gterm_nonneg a y ha (hx.trans hxy) n)

/-- cgamcdf(): the partial sums are >= 1, grow with the number of terms and
with x; P(a, x) of the code is dpois(a, x) times this sum. -/
theorem gsum_props (a : ℝ) (ha : 0 ≤ a) {x y : ℝ} (hx : 0 ≤ x) (hxy : x ≤ y) (N : ℕ) :
    1 ≤ ∑ n ∈ range (N + 1), gterm a x n ∧
      ∑ n ∈ range (N + 1), gterm a x n ≤ ∑ n ∈ range (N + 2), gterm a x n ∧
      ∑ n ∈ range (N + 1), gterm a x n ≤ ∑ n ∈ range (N + 1), gterm a y n := by
  refine ⟨?_, ?_, sum_le_sum fun n _ => gterm_mono a ha hx hxy n⟩
  · rw [sum_range_succ']
    have := sum_nonneg fun n (_ : n ∈ range N) => gterm_nonneg a x ha hx (n + 1)
    simp only [gterm] at this ⊢
    linarith
  · rw [sum_range_succ _ (N + 1)]
    linarith [gterm_nonneg a x ha hx (N + 1)]

/-- wrdfsh(): the curvature of the omega step, -1 - sum beta^2 mu with
mu = exp(...) > 0, is at most -1. -/
theorem wf_h {m : ℕ} (be mu : Fin m → ℝ) (hmu : ∀ j, 0 < mu j) : -1 - ∑ j, be j * be j * mu j ≤ -1 := by
  have := sum_nonneg fun j (_ : j ∈ univ) => mul_nonneg (mul_self_nonneg (be j)) (hmu j).le
  linarith

/-- wrdfsh(): with curvature h <= -1 the Newton step -g/h is an ascent
direction (g (-g/h) >= 0) and no longer than |g|. -/
theorem newton_ascent (g h : ℝ) (hh : h ≤ -1) : 0 ≤ g * (-g / h) ∧ |(-g / h)| ≤ |g| := by
  have hp : 0 < -h := by linarith
  have e : -g / h = g / (-h) := by ring
  rw [e]
  refine ⟨?_, ?_⟩
  · rw [← mul_div_assoc]
    exact div_nonneg (mul_self_nonneg g) hp.le
  · rw [abs_div, abs_of_pos hp, div_le_iff₀ hp]
    nlinarith [abs_nonneg g]

/-- amscal(): the stimulus weights |b_i| / sum |b| * n average 1 (they sum
to n). -/
theorem am_w {n : ℕ} (be : Fin n → ℝ) (h : 0 < ∑ i, |be i|) : ∑ i, |be i| / (∑ i', |be i'|) * n = n := by
  rw [← sum_mul, ← sum_div, div_self h.ne', one_mul]

/-- bamscl(), dynirt(): positions standardised as (e - mean)/sd sum to 0. -/
theorem std_sum {n : ℕ} (hn : 0 < n) (e : Fin n → ℝ) (sd : ℝ) : ∑ i, (e i - (∑ i', e i') / n) / sd = 0 := by
  have hn' : (n : ℝ) ≠ 0 := by positivity
  rw [← sum_div, sum_sub_distrib]
  simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
  rw [mul_div_cancel₀ _ hn', sub_self, zero_div]

/-- bmdsf(), bunfld(): the residual log D - 0.5 log d2 of the code is
log(D / d), d = sqrt d2 the model distance. -/
theorem logres (D d2 : ℝ) (hD : 0 < D) (hd : 0 < d2) :
    Real.log D - 0.5 * Real.log d2 = Real.log (D / Real.sqrt d2) := by
  rw [Real.log_div hD.ne' (Real.sqrt_pos.mpr hd).ne', Real.log_sqrt hd.le]
  ring

/-- cjrirt(): the conditional precision of the roll-call parameters,
v'(X'X + I/bv)v = sum_i (X v)_i^2 + |v|^2/bv, is positive for v /= 0, so the
Gibbs draw is defined. -/
theorem prec_pos {N K : ℕ} (X : Fin N → Fin K → ℝ) (bv : ℝ) (hb : 0 < bv) (v : Fin K → ℝ) (hv : v ≠ 0) :
    0 < ∑ i, (∑ d, X i d * v d) ^ 2 + (1 / bv) * ∑ d, v d ^ 2 := by
  obtain ⟨d, hd⟩ := Function.ne_iff.1 hv
  have h1 : 0 < ∑ d, v d ^ 2 :=
    sum_pos' (fun d _ => sq_nonneg (v d)) ⟨d, mem_univ d, lt_of_le_of_ne (sq_nonneg _) (Ne.symm (pow_ne_zero 2 hd))⟩
  have h2 : 0 ≤ ∑ i, (∑ d, X i d * v d) ^ 2 := sum_nonneg fun i _ => sq_nonneg _
  have h3 : 0 < (1 / bv) * ∑ d, v d ^ 2 := mul_pos (by positivity) h1
  linarith

/-- anomin(): the minority share min(y, c - y)/max(c, 1) used to drop
lopsided votes is at most 1/2 (0 <= y <= c). -/
theorem minor_le (y c : ℝ) (hyc : y ≤ c) (hy : 0 ≤ y) : min y (c - y) / max c 1 ≤ 1 / 2 := by
  have hm : 0 < max c 1 := lt_of_lt_of_le one_pos (le_max_right c 1)
  rw [div_le_iff₀ hm]
  have h1 := min_le_left y (c - y)
  have h2 := min_le_right y (c - y)
  have h3 := le_max_left c 1
  linarith

/-- ordirt(), dynirt(): the clamped truncated-normal draw lies in [lo, hi]
(for a yea lo = 0, for a nay hi = 0). -/
theorem rtn_mem (o lo hi : ℝ) (h : lo ≤ hi) : lo ≤ min (max o lo) hi ∧ min (max o lo) hi ≤ hi :=
  ⟨le_min (le_max_right o lo) h, min_le_right _ _⟩

/-- ordirt(): with nondecreasing cutpoints the latent interval of category
y lies below that of every higher category y' (upper end gam y <= lower end
gam (y' - 1)). -/
theorem cat_order (gam : ℕ → ℝ) (hg : Monotone gam) (y y' : ℕ) (h : y < y') : gam y ≤ gam (y' - 1) :=
  hg (by omega)

/-- bayord(): any step size eps > 0 with ceil(1.5/eps) leapfrog steps gives
a trajectory of length at least 1.5. -/
theorem hmc_len (eps : ℝ) (he : 0 < eps) : 1.5 ≤ eps * ⌈1.5 / eps⌉ := by
  have h := Int.le_ceil (1.5 / eps)
  have := mul_le_mul_of_nonneg_left h he.le
  rw [mul_div_cancel₀ _ he.ne'] at this
  exact this

/-- bayord(): the code's step size min(1, P^(-1/4)) is positive. -/
theorem hmc_eps (P : ℕ) (hP : 0 < P) : 0 < min 1 ((P : ℝ) ^ (-(0.25 : ℝ))) :=
  lt_min one_pos (Real.rpow_pos_of_pos (by exact_mod_cast hP) _)

/-- nombt(): the simulated yea probability 1/(1 + exp(-beta (p - c)))
exceeds 1/2 exactly when the projection p exceeds the cutting point c. -/
theorem vote_half (be p c : ℝ) (hb : 0 < be) : 1 / 2 < 1 / (1 + Real.exp (-(be * (p - c)))) ↔ c < p := by
  have h1 : 0 < 1 + Real.exp (-(be * (p - c))) := by positivity
  rw [lt_div_iff₀ h1]
  constructor
  · intro h
    have : Real.exp (-(be * (p - c))) < 1 := by linarith
    rw [Real.exp_lt_one_iff, neg_lt_zero] at this
    have := (mul_pos_iff_of_pos_left hb).1 this
    linarith
  · intro h
    have : 0 < be * (p - c) := mul_pos hb (by linarith)
    have : Real.exp (-(be * (p - c))) < 1 := Real.exp_lt_one_iff.2 (by linarith)
    linarith

end Crimlab.Nr4
