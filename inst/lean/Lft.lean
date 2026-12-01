/-
  crimlab: inst/lean/Lft.lean

  Round 4, facts left from round 3: lnnidx(), grfsim(), detcrv(),
  pwr2s(), ldafit(), cldfr(), jacknw(), evfac(), as coded.

    * lnnidx(): with E = 0.5 L/(N − 1) > 0 the index m/E is 1 iff the mean
      nearest-neighbour distance is E, and t = (m − E)/se is 0 iff the
      index is 1 (lnn_one).
    * grfsim(): kriging weights solving A λ = A e_k (A invertible) are e_k
      (kr_unit), and then the conditional draw p(s0; Z) + S(s0) − p(s0; S)
      is the datum v_k when S(s0) = S(s_k) (kr_draw). The code refuses a
      target on a datum with nugget 0 (singular covariance): see FINDINGS3.
    * detcrv(): if both hull points of the crossing segment lie on or below
      the chord pfa + pmiss = 1, the EER is at most 1/2 (eer_half).
    * pwr2s(two-sided): for a distribution function with even, on [0, ∞)
      non-increasing density, F(u − z) + F(−u − z) does not decrease in
      u = |δ|/se ≥ 0 when z ≥ 0 (pw_mono); se falls as n1, n2 grow.
    * ldafit(LDA): the log odds of two Gaussian classes with one symmetric
      precision S is affine in x (lda_affine).
    * cldfr(): with S_w = U'U, U⁻¹ and an orthogonal eigenbasis Q of
      U⁻ᵀ S_b U⁻¹, W = U⁻¹ Q gives W' S_w W = I and W' S_b W = D (cl_white).
    * jacknw(): R ≥ 0, λ ≥ 0 and λ = γ + λ R give λ ≥ γ (jk_ge).
    * evfac(): a product W of p-values in (0, 1] lies in (0, 1] and
      −2 log W ≥ 0 (ev_stat).
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Lft

/-- lnnidx() (src/lnn.cpp): with E = 0.5 L/(N − 1), L > 0, N ≥ 2 and se > 0,
index = m/E equals 1 iff m = E, and t = (m − E)/se is 0 iff the index is 1;
not the network distances. -/
theorem lnn_one (m L se : ℝ) (N : ℕ) (hL : 0 < L) (hN : 2 ≤ N) (hse : 0 < se) :
    (m / (0.5 * L / (N - 1)) = 1 ↔ m = 0.5 * L / (N - 1)) ∧
      ((m - 0.5 * L / (N - 1)) / se = 0 ↔ m / (0.5 * L / (N - 1)) = 1) := by
  have hN' : (0 : ℝ) < N - 1 := by
    have : (2 : ℝ) ≤ N := by exact_mod_cast hN
    linarith
  have hE : 0 < 0.5 * L / (N - 1) := by positivity
  have h1 : m / (0.5 * L / (N - 1)) = 1 ↔ m = 0.5 * L / (N - 1) := div_eq_one_iff_eq hE.ne'
  refine ⟨h1, ?_⟩
  rw [h1, div_eq_zero_iff, sub_eq_zero]
  exact ⟨fun h => h.resolve_right hse.ne', Or.inl⟩

/-- grfsim(): if A is invertible and A λ = A e_k (the target's covariance
column equals datum k's), the kriging weights are e_k; not the case the
code refuses (coincident points without nugget). -/
theorem kr_unit {n : ℕ} (A : Matrix (Fin n) (Fin n) ℝ) (hA : IsUnit A.det) (l : Fin n → ℝ) (k : Fin n)
    (h : A.mulVec l = A.mulVec (Pi.single k 1)) : l = Pi.single k 1 := by
  have := congrArg (A⁻¹).mulVec h
  rwa [Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, Matrix.nonsing_inv_mul _ hA,
    Matrix.one_mulVec, Matrix.one_mulVec] at this

/-- grfsim(simple): with weights e_k the draw m0 + ∑ λ_i (v_i − m0) + S(s0) − ∑ λ_i S_i
is v_k + S(s0) − S_k, the datum when S(s0) = S_k. -/
theorem kr_draw {n : ℕ} (v S : Fin n → ℝ) (m0 s0 : ℝ) (k : Fin n) (hs : s0 = S k) :
    m0 + ∑ i, (Pi.single k (1 : ℝ) : Fin n → ℝ) i * (v i - m0) + s0 - ∑ i, (Pi.single k (1 : ℝ) : Fin n → ℝ) i * S i = v k := by
  simp only [Pi.single_apply, ite_mul, one_mul, zero_mul, sum_ite_eq', mem_univ, ite_true, hs]; ring

/-- detcrv(): if the crossing point x = y = e lies on the segment between
two hull points with x + y ≤ 1, then e ≤ 1/2; not that the hull points
satisfy this (the lower-hull invariant of .dethull, not formalised). -/
theorem eer_half (x0 y0 x1 y1 l e : ℝ) (h0 : 0 ≤ l) (h1 : l ≤ 1) (hp : x0 + y0 ≤ 1) (hq : x1 + y1 ≤ 1)
    (hx : e = x0 + l * (x1 - x0)) (hy : e = y0 + l * (y1 - y0)) : e ≤ 1 / 2 := by
  nlinarith [mul_le_mul_of_nonneg_left hq h0, mul_le_mul_of_nonneg_left hp (by linarith : 0 ≤ 1 - l)]

/-- pwr2s(two-sided): if F' = f with f even and non-increasing on [0, ∞)
(as pnorm, dnorm), then u ↦ F(u − z) + F(−u − z) does not decrease on
u ≥ 0 for z ≥ 0; with u = |δ|/se and se = sd √(1/n1 + 1/n2) falling in
n1, n2, power rises with the sample sizes. F = pnorm is assumed, not built. -/
theorem pw_mono (F f : ℝ → ℝ) (hF : ∀ x, HasDerivAt F (f x) x) (he : ∀ x, f (-x) = f x)
    (ha : AntitoneOn f (Set.Ici 0)) (z : ℝ) (hz : 0 ≤ z) :
    MonotoneOn (fun u => F (u - z) + F (-u - z)) (Set.Ici 0) := by
  have hd : ∀ u, HasDerivAt (fun u => F (u - z) + F (-u - z)) (f (u - z) - f (-u - z)) u := by
    intro u
    have h1 := (hF (u - z)).comp u ((hasDerivAt_id u).sub_const z)
    have h2 := (hF (-u - z)).comp u ((hasDerivAt_id u).neg.sub_const z)
    have h3 := h1.add h2
    simp only [Function.comp_def, id_eq, Pi.neg_apply, mul_one, mul_neg] at h3
    rw [sub_eq_add_neg]; exact h3
  apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
  · exact fun u _ => (hd u).continuousAt.continuousWithinAt
  · exact fun u _ => (hd u).differentiableAt.differentiableWithinAt
  · intro u hu
    rw [interior_Ici, Set.mem_Ioi] at hu
    rw [(hd u).deriv]
    have habs : f (u - z) = f |u - z| := by
      rcases abs_cases (u - z) with ⟨h, _⟩ | ⟨h, _⟩ <;> rw [h]; rw [he]
    have hn : f (-u - z) = f (u + z) := by rw [show -u - z = -(u + z) by ring, he]
    have hle : f (u + z) ≤ f |u - z| :=
      ha (Set.mem_Ici.mpr (abs_nonneg _)) (by simp only [Set.mem_Ici]; linarith) (abs_le.mpr ⟨by linarith, by linarith⟩)
    rw [habs, hn]; linarith

/-- The Gaussian quadratic form ∑_ij S_ij (x_i − m_i)(x_j − m_j). -/
def qf {p : ℕ} (S : Fin p → Fin p → ℝ) (x m : Fin p → ℝ) : ℝ :=
  ∑ i, ∑ j, S i j * (x i - m i) * (x j - m j)

lemma qf_exp {p : ℕ} (S : Fin p → Fin p → ℝ) (hS : ∀ i j, S i j = S j i) (x m : Fin p → ℝ) :
    qf S x m = ∑ i, ∑ j, S i j * x i * x j - 2 * ∑ i, ∑ j, S i j * x i * m j +
      ∑ i, ∑ j, S i j * m i * m j := by
  have e : ∑ i, ∑ j, S i j * m i * x j = ∑ i, ∑ j, S i j * x i * m j := by
    rw [sum_comm]; apply sum_congr rfl; intro i _; apply sum_congr rfl; intro j _; rw [hS]; ring
  have t : ∀ i j, S i j * (x i - m i) * (x j - m j) =
      S i j * x i * x j - S i j * x i * m j - S i j * m i * x j + S i j * m i * m j := by
    intros; ring
  unfold qf; simp only [t, sum_add_distrib, sum_sub_distrib]; rw [e]; ring

/-- ldafit(LDA): with one symmetric precision S, −½Q(x, μ2) + ½Q(x, μ1) equals
∑_i x_i c_i + const, c = S(μ2 − μ1): the log odds (sm_logodds plus the log
priors) is affine in x; not QDA. -/
theorem lda_affine {p : ℕ} (S : Fin p → Fin p → ℝ) (hS : ∀ i j, S i j = S j i) (x m1 m2 : Fin p → ℝ) :
    -(1 / 2) * qf S x m2 + (1 / 2) * qf S x m1 =
      ∑ i, x i * ∑ j, S i j * (m2 j - m1 j) -
        (1 / 2) * (∑ i, ∑ j, S i j * m2 i * m2 j - ∑ i, ∑ j, S i j * m1 i * m1 j) := by
  have h : ∑ i, x i * ∑ j, S i j * (m2 j - m1 j) =
      ∑ i, ∑ j, S i j * x i * m2 j - ∑ i, ∑ j, S i j * x i * m1 j := by
    rw [← sum_sub_distrib]; apply sum_congr rfl; intro i _
    rw [mul_sum, ← sum_sub_distrib]; apply sum_congr rfl; intro j _; ring
  rw [qf_exp S hS, qf_exp S hS, h]; ring

open Matrix in
/-- cldfr() (src/ivec.cpp): with S_w = U'U (Cholesky), Ui U = 1, Q'Q = 1 and
(Ui' S_b Ui) Q = Q D (eigsym), W = Ui Q satisfies W' S_w W = I and
W' S_b W = D; not the eigen-solver's accuracy. -/
theorem cl_white {p : ℕ} (Sw Sb U Ui Q D : Matrix (Fin p) (Fin p) ℝ) (hU : Sw = Uᵀ * U)
    (hi : Ui * U = 1) (hQ : Qᵀ * Q = 1) (hA : Uiᵀ * Sb * Ui * Q = Q * D) :
    (Ui * Q)ᵀ * Sw * (Ui * Q) = 1 ∧ (Ui * Q)ᵀ * Sb * (Ui * Q) = D := by
  have hUi : U * Ui = 1 := mul_eq_one_comm.mp hi
  constructor
  · rw [hU]; simp only [transpose_mul, Matrix.mul_assoc]
    rw [← Matrix.mul_assoc U Ui Q, hUi, Matrix.one_mul, ← Matrix.mul_assoc Uiᵀ Uᵀ Q,
      ← transpose_mul, hUi, transpose_one, Matrix.one_mul, hQ]
  · have e : (Ui * Q)ᵀ * Sb * (Ui * Q) = Qᵀ * (Uiᵀ * Sb * Ui * Q) := by
      simp only [transpose_mul, Matrix.mul_assoc]
    rw [e, hA, ← Matrix.mul_assoc, hQ, Matrix.one_mul]

/-- jacknw(): if R ≥ 0, λ ≥ 0 and λ = γ + λ R, then λ_j ≥ γ_j; not λ ≥ 0
itself (it needs (I − R)⁻¹ ≥ 0, a Neumann-series fact not in Mathlib's
matrix library). -/
theorem jk_ge {n : ℕ} (R : Matrix (Fin n) (Fin n) ℝ) (γ l : Fin n → ℝ) (hR : ∀ i j, 0 ≤ R i j)
    (hl : ∀ i, 0 ≤ l i) (h : l = γ + Matrix.vecMul l R) (j : Fin n) : γ j ≤ l j := by
  have : 0 ≤ Matrix.vecMul l R j := by
    simp only [Matrix.vecMul, dotProduct]; exact sum_nonneg fun i _ => mul_nonneg (hl i) (hR i j)
  have e := congrFun h j
  simp only [Pi.add_apply] at e
  linarith

/-- evfac(): for p-values in (0, 1] the product W is in (0, 1] and the
statistic −2 log W is ≥ 0; its law under the null is Tpm2.tpm_law (τ = 1 for
Fisher's method). -/
theorem ev_stat {K : ℕ} (p : Fin K → ℝ) (h0 : ∀ i, 0 < p i) (h1 : ∀ i, p i ≤ 1) :
    0 < ∏ i, p i ∧ ∏ i, p i ≤ 1 ∧ 0 ≤ -2 * Real.log (∏ i, p i) := by
  have hp := prod_pos fun i (_ : i ∈ univ) => h0 i
  have hq : ∏ i, p i ≤ 1 := prod_le_one₀ (fun i _ => (h0 i).le) fun i _ => h1 i
  exact ⟨hp, hq, by nlinarith [Real.log_nonpos hp.le hq]⟩

end Crimlab.Lft
