/-
  crimlab: inst/lean/Lrn.lean

  Learning functions of the book packages: cnfprd(), rcalib(), ldafit(),
  bartfx(), qrfor(), rfcls(), xgbst(), as coded.

    * cnfprd(): the guarded index k = ⌈(n + 1)(1 − α) − ε⌉ gives a rank
      share k / (n + 1) in [1 − α − ε/(n + 1), 1 − α + 1/(n + 1)) (cf_k), the
      share of the n + 1 equally likely ranks at most k is k / (n + 1)
      (cf_rank), and the prediction set grows with q (cf_set).
    * rcalib(isotonic): the block stack of .rciso has strictly rising block
      means after every push, so the recalibrated output is increasing
      (iso_inc).
    * ldafit(): the posterior rows sum to 1 (Base.share_sum via sm_sum), are
      unchanged by subtracting the largest score (sm_shift), and the log
      odds of two classes is the difference of their scores (sm_logodds).
    * bartfx(multinom): the stick-breaking probabilities sum to 1 (stick_sum)
      and are non-negative (stick_nonneg).
    * qrfor(): the forest weights are non-negative and sum to 1 (qr_w).
    * rfcls(prox): proximities are symmetric and in [0, 1] (prox_mem).
    * xgbst(alpha = 0): the leaf value −G/(H + λ) minimises G w + (H + λ) w²/2
      with minimum −G²/(2(H + λ)) (leaf_min).

  Not proved here: exchangeability itself and the reduction of the
  conformal event to the rank, the least-squares optimality of the
  isotonic fit (Ayer et al. 1955), dnnfit()'s back-propagation (checked
  numerically), any statistical property of the forests.
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Lrn

/-- cnfprd() .cfk: with t = (n + 1)(1 − α) and the guard ε in [0, 1),
k = ⌈t − ε⌉ satisfies 1 − α − ε/(n + 1) ≤ k/(n + 1) < 1 − α + (1 − ε)/(n + 1);
not the k > n case (infinite quantile). -/
theorem cf_k (n : ℕ) (α ε : ℝ) :
    1 - α - ε / (n + 1) ≤ (⌈(n + 1) * (1 - α) - ε⌉ : ℝ) / (n + 1) ∧
      (⌈(n + 1) * (1 - α) - ε⌉ : ℝ) / (n + 1) < 1 - α + (1 - ε) / (n + 1) := by
  have hp : (0 : ℝ) < n + 1 := by positivity
  have h1 := Int.le_ceil ((n + 1) * (1 - α) - ε)
  have h2 := Int.ceil_lt_add_one ((n + 1) * (1 - α) - ε)
  have e1 : (1 - α - ε / (n + 1)) * (n + 1) = (n + 1) * (1 - α) - ε := by field_simp
  have e2 : (1 - α + (1 - ε) / (n + 1)) * (n + 1) = (n + 1) * (1 - α) - ε + 1 := by field_simp; ring
  constructor
  · rw [le_div_iff₀ hp, e1]; linarith
  · rw [div_lt_iff₀ hp, e2]; linarith

/-- cnfprd(): of the n + 1 equally likely ranks 0..n of the new score, those
below k (k ≤ n + 1) number exactly k, the share k/(n + 1); not the
exchangeability that makes the ranks equally likely. -/
theorem cf_rank (n k : ℕ) (hk : k ≤ n + 1) : ((range (n + 1)).filter (· < k)).card = k := by
  have : (range (n + 1)).filter (· < k) = range k := by
    ext r; simp only [mem_filter, mem_range]; omega
  rw [this, card_range]

/-- cnfprd(): the set {c : 1 − p_c ≤ q} grows with q; not its coverage. -/
theorem cf_set {K : ℕ} (p : Fin K → ℝ) {q1 q2 : ℝ} (h : q1 ≤ q2) :
    univ.filter (fun c => 1 - p c ≤ q1) ⊆ univ.filter (fun c => 1 - p c ≤ q2) := by
  intro c; simp only [mem_filter, mem_univ, true_and]; intro hc; linarith

section iso

/-- A block of .rciso: (weight sum, weighted y sum); its mean. -/
def mn (b : ℝ × ℝ) : ℝ := b.2 / b.1

/-- One push of .rciso: merge into the block below while its mean is at least
the new block's mean (head = top of the stack). -/
def push : List (ℝ × ℝ) → ℝ × ℝ → List (ℝ × ℝ)
  | [], b => [b]
  | c :: s, b => if mn b ≤ mn c then push s (c.1 + b.1, c.2 + b.2) else b :: c :: s

/-- Block means strictly fall from the top of the stack down. -/
def dec : List (ℝ × ℝ) → Prop
  | a :: b :: s => mn b < mn a ∧ dec (b :: s)
  | _ => True

lemma dec_tail (c : ℝ × ℝ) (s : List (ℝ × ℝ)) (h : dec (c :: s)) : dec s := by
  match s, h with
  | [], _ => trivial
  | _ :: _, h => exact h.2

lemma push_dec (s : List (ℝ × ℝ)) (b : ℝ × ℝ) (h : dec s) : dec (push s b) := by
  induction s generalizing b with
  | nil => trivial
  | cons c s ih =>
    unfold push; split_ifs with hc
    · exact ih _ (dec_tail c s h)
    · exact ⟨lt_of_not_ge hc, h⟩

/-- rcalib(method = "isotonic") .rciso: after pushing the distinct-score
blocks in score order, the block means strictly fall from the top, i.e. the
reported prob rises strictly with lo; not the least-squares optimality
(Ayer et al. 1955). -/
theorem iso_inc (l : List (ℝ × ℝ)) : dec (l.foldl push []) := by
  suffices ∀ s, dec s → dec (l.foldl push s) from this [] trivial
  induction l with
  | nil => exact fun s h => h
  | cons b l ih => exact fun s h => ih _ (push_dec s b h)

end iso

/-- ldafit(): posterior exp(δ_k − M) / ∑_l exp(δ_l − M) sums to 1 over the
classes; not the discriminant scores. -/
theorem sm_sum {K : ℕ} (hK : 0 < K) (d : Fin K → ℝ) (M : ℝ) :
    ∑ k, Real.exp (d k - M) / ∑ l, Real.exp (d l - M) = 1 :=
  Base.share_sum _ (ne_of_gt (sum_pos (fun _ _ => Real.exp_pos _) ⟨⟨0, hK⟩, mem_univ _⟩))

/-- ldafit(): subtracting the largest score M changes no posterior. -/
theorem sm_shift {K : ℕ} (d : Fin K → ℝ) (M : ℝ) (k : Fin K) :
    Real.exp (d k - M) / ∑ l, Real.exp (d l - M) = Real.exp (d k) / ∑ l, Real.exp (d l) := by
  simp only [Real.exp_sub, ← sum_div]
  rw [div_div_div_cancel_right₀ (Real.exp_pos M).ne']

/-- ldafit(): log(P(k | x) / P(j | x)) = δ_k − δ_j, so with LDA's linear
scores the log odds of two classes is affine in x; not QDA. -/
theorem sm_logodds {K : ℕ} (d : Fin K → ℝ) (k j : Fin K) :
    Real.log ((Real.exp (d k) / ∑ l, Real.exp (d l)) / (Real.exp (d j) / ∑ l, Real.exp (d l))) =
      d k - d j := by
  have hS : (∑ l, Real.exp (d l)) ≠ 0 := (sum_pos (fun _ _ => Real.exp_pos _) ⟨j, mem_univ _⟩).ne'
  rw [div_div_div_cancel_right₀ hS, ← Real.exp_sub, Real.log_exp]

/-- bartfx(fam = "multinom"): ∑_{k<m} q_k ∏_{j<k} (1 − q_j) = 1 − ∏_{j<m} (1 − q_j). -/
lemma stick_part (q : ℕ → ℝ) (m : ℕ) :
    ∑ k ∈ range m, q k * ∏ j ∈ range k, (1 - q j) = 1 - ∏ j ∈ range m, (1 - q j) := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ, ih, prod_range_succ]; ring

/-- bartfx(fam = "multinom"): p_k = q_k ∏_{j<k}(1 − q_j), k < K − 1 = m, and
p_K = ∏_{j<m}(1 − q_j) sum to 1 for any q; not the posterior of q. -/
theorem stick_sum (q : ℕ → ℝ) (m : ℕ) :
    ∑ k ∈ range m, q k * ∏ j ∈ range k, (1 - q j) + ∏ j ∈ range m, (1 - q j) = 1 := by
  rw [stick_part]; ring

/-- bartfx(fam = "multinom"): with every q_j in [0, 1] each p_k is ≥ 0. -/
theorem stick_nonneg (q : ℕ → ℝ) (h0 : ∀ j, 0 ≤ q j) (h1 : ∀ j, q j ≤ 1) (k : ℕ) :
    0 ≤ q k * ∏ j ∈ range k, (1 - q j) ∧ 0 ≤ ∏ j ∈ range k, (1 - q j) :=
  ⟨mul_nonneg (h0 k) (prod_nonneg fun j _ => by linarith [h1 j]),
    prod_nonneg fun j _ => by linarith [h1 j]⟩

/-- qrfor() kernel: over the used trees U (leaf of x with in-bag count sum
s_t > 0), w_i = (1/|U|) ∑_t c_ti 1[i in leaf] / s_t is non-negative and sums
to 1, so the weighted F(· | x) is a distribution function; not the
quantile search tolerance. -/
theorem qr_w {n B : ℕ} (U : Finset (Fin B)) (hU : U.Nonempty) (inl : Fin B → Fin n → Prop)
    [∀ t i, Decidable (inl t i)] (c : Fin B → Fin n → ℝ) (hc : ∀ t i, 0 ≤ c t i)
    (hs : ∀ t ∈ U, 0 < ∑ i, if inl t i then c t i else 0) :
    (∀ i, 0 ≤ (∑ t ∈ U, (if inl t i then c t i else 0) / ∑ i', (if inl t i' then c t i' else 0)) / U.card) ∧
      ∑ i, (∑ t ∈ U, (if inl t i then c t i else 0) / ∑ i', (if inl t i' then c t i' else 0)) / U.card = 1 := by
  refine ⟨fun i => div_nonneg (sum_nonneg fun t ht => div_nonneg ?_ (hs t ht).le) (Nat.cast_nonneg _), ?_⟩
  · split_ifs; exacts [hc t i, le_refl 0]
  rw [← sum_div, sum_comm]
  have h1 : ∀ t ∈ U, ∑ i, (if inl t i then c t i else 0) / ∑ i', (if inl t i' then c t i' else 0) = 1 :=
    fun t ht => by rw [← sum_div, div_self (hs t ht).ne']
  rw [sum_congr rfl h1, sum_const, nsmul_eq_mul, mul_one,
    div_self (Nat.cast_ne_zero.mpr hU.card_pos.ne')]

/-- rfcls(prox = TRUE) .rfprx: over the trees T_ij that left both rows out, the
share #{b : same leaf} / max(|T_ij|, 1) is symmetric and in [0, 1]; with all
trees (no inb) and B ≥ 1 the diagonal is 1; not the forest's fit. -/
theorem prox_mem {n B : ℕ} (nd : Fin n → Fin B → ℕ) (o : Fin n → Fin B → Prop)
    [∀ i b, Decidable (o i b)] (i j : Fin n) :
    let T := fun i j => univ.filter fun b => o i b ∧ o j b
    let P := fun i j => (((T i j).filter fun b => nd i b = nd j b).card : ℝ) / max ((T i j).card : ℝ) 1
    P i j = P j i ∧ 0 ≤ P i j ∧ P i j ≤ 1 := by
  intro T P
  have hT : T i j = T j i := by ext b; simp only [T, mem_filter, mem_univ, true_and, and_comm]
  have hF : ((T i j).filter fun b => nd i b = nd j b) = (T j i).filter fun b => nd j b = nd i b := by
    rw [hT]; ext b; simp only [mem_filter, eq_comm]
  refine ⟨by simp only [P]; rw [hF, hT], by positivity, ?_⟩
  rw [div_le_one (by positivity)]
  exact (Nat.cast_le.mpr (card_filter_le _ _)).trans (le_max_left _ _)

/-- rfcls(prox = TRUE), all trees: the diagonal B / max(B, 1) is 1 for B ≥ 1. -/
theorem prox_diag (B : ℕ) (hB : 1 ≤ B) : (B : ℝ) / max (B : ℝ) 1 = 1 := by
  rw [max_eq_left (by exact_mod_cast hB), div_self (by positivity)]

/-- xgbst(alpha = 0): with c = H + λ > 0 the leaf value −G/c minimises
G w + c w²/2 and the minimum is −G²/(2c); not the soft-thresholded α > 0
case or the split search. -/
theorem leaf_min (G c w : ℝ) (hc : 0 < c) :
    G * (-G / c) + c * (-G / c) ^ 2 / 2 = -G ^ 2 / (2 * c) ∧
      G * (-G / c) + c * (-G / c) ^ 2 / 2 ≤ G * w + c * w ^ 2 / 2 := by
  have e : G * (-G / c) + c * (-G / c) ^ 2 / 2 = -G ^ 2 / (2 * c) := by field_simp; ring
  refine ⟨e, ?_⟩
  rw [e, div_le_iff₀ (by positivity)]
  nlinarith [sq_nonneg (c * w + G)]

end Crimlab.Lrn
