/-
  crimlab: inst/lean/Ipf.lean

  Uniqueness of the doubly constrained gravity table of grvty(cons = "both")
  (src/grv.cpp, Furness balancing T_ij = A_i O_i B_j D_j f(c_ij)): any two
  tables a_i b_j K_ij and a'_i b'_j K_ij with a, b, a', b' > 0, K ≥ 0 and the
  same row and column sums coincide (ipf_unique). Proof by the log-linear
  form: ∑ (T − T')(log(ab) − log(a'b')) K = 0 because the log difference is
  u_i + v_j, while every term is ≥ 0 and 0 only at equality. In the code
  a_i = A_i O_i, b_j = B_j D_j, K_ij = f(c_ij) ≥ 0; zones with O_i = 0 or
  D_j = 0 have zero rows or columns in every non-negative table with those
  margins, so the theorem is stated for the zones with positive totals.

  One Furness step (row_step, row_mono): the row step T'_ij = T_ij O_i / R_i
  (R_i the row sums, T > 0) satisfies D(S || T) = D(S || T') + D(O || R) for
  every table S with row sums O, D the generalised Kullback-Leibler divergence
  sum S (log S - log T) - S + T; so D(S || T') <= D(S || T) (kv_nonneg). The
  column step is the row step of the transposed table.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset Real

namespace Crimlab.Ipf

/-- (x − y)(log x − log y) ≥ 0 for x, y > 0. -/
lemma mono_nonneg {x y : ℝ} (hx : 0 < x) (hy : 0 < y) : 0 ≤ (x - y) * (log x - log y) := by
  rcases le_total x y with h | h
  · exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith [log_le_log hx h])
  · exact mul_nonneg (by linarith) (by linarith [log_le_log hy h])

/-- (x − y)(log x − log y) = 0 with x, y > 0 forces x = y. -/
lemma mono_eq {x y : ℝ} (hx : 0 < x) (hy : 0 < y) (h0 : (x - y) * (log x - log y) = 0) :
    x = y := by
  by_contra hne
  rcases lt_or_gt_of_ne hne with h | h
  · have := mul_pos_of_neg_of_neg (by linarith : x - y < 0) (by linarith [log_lt_log hx h] : log x - log y < 0)
    linarith
  · have := mul_pos (by linarith : 0 < x - y) (by linarith [log_lt_log hy h] : 0 < log x - log y)
    linarith

variable {I J : ℕ} (a a' : Fin I → ℝ) (b b' : Fin J → ℝ) (K : Fin I → Fin J → ℝ)

/-- ∑_i u_i ∑_j (T − T') + ∑_j v_j ∑_i (T − T') = 0 under equal margins. -/
lemma lin_zero (u : Fin I → ℝ) (v : Fin J → ℝ) (T T' : Fin I → Fin J → ℝ)
    (hr : ∀ i, ∑ j, T i j = ∑ j, T' i j) (hc : ∀ j, ∑ i, T i j = ∑ i, T' i j) :
    ∑ i, ∑ j, (u i + v j) * (T i j - T' i j) = 0 := by
  simp_rw [add_mul, sum_add_distrib]
  rw [sum_comm (f := fun i j => v j * (T i j - T' i j))]
  simp_rw [← mul_sum, sum_sub_distrib, hr, hc, sub_self, mul_zero, sum_const_zero, add_zero]

/-- grvty(cons = "both") uniqueness: two positive tables a_i b_j K_ij and
a'_i b'_j K_ij (K ≥ 0) with the same row and column sums are equal. -/
theorem ipf_unique (ha : ∀ i, 0 < a i) (ha' : ∀ i, 0 < a' i) (hb : ∀ j, 0 < b j)
    (hb' : ∀ j, 0 < b' j) (hK : ∀ i j, 0 ≤ K i j)
    (hr : ∀ i, ∑ j, a i * b j * K i j = ∑ j, a' i * b' j * K i j)
    (hc : ∀ j, ∑ i, a i * b j * K i j = ∑ i, a' i * b' j * K i j) :
    ∀ i j, a i * b j * K i j = a' i * b' j * K i j := by
  have hp : ∀ i j, 0 < a i * b j := fun i j => mul_pos (ha i) (hb j)
  have hp' : ∀ i j, 0 < a' i * b' j := fun i j => mul_pos (ha' i) (hb' j)
  set f : Fin I → Fin J → ℝ := fun i j =>
    (a i * b j - a' i * b' j) * (log (a i * b j) - log (a' i * b' j)) * K i j with hf
  have hf0 : ∀ i j, 0 ≤ f i j := fun i j => mul_nonneg (mono_nonneg (hp i j) (hp' i j)) (hK i j)
  have he : ∀ i j, f i j = ((log (a i) - log (a' i)) + (log (b j) - log (b' j))) *
      (a i * b j * K i j - a' i * b' j * K i j) := by
    intro i j
    simp only [hf]; rw [log_mul (ha i).ne' (hb j).ne', log_mul (ha' i).ne' (hb' j).ne']; ring
  have hs : ∑ i, ∑ j, f i j = 0 := by simp_rw [he]; exact lin_zero _ _ _ _ hr hc
  have hz : ∀ i j, f i j = 0 := by
    intro i j
    have h1 := (sum_eq_zero_iff_of_nonneg (fun i _ => sum_nonneg fun j _ => hf0 i j)).1 hs i (mem_univ _)
    exact (sum_eq_zero_iff_of_nonneg (fun j _ => hf0 i j)).1 h1 j (mem_univ _)
  intro i j
  rcases mul_eq_zero.1 (hz i j) with h | h
  · rw [mono_eq (hp i j) (hp' i j) h]
  · rw [h, mul_zero, mul_zero]

/-- The hypotheses are satisfiable (a 1 × 1 table of ones). -/
example : ∀ i j, (fun _ : Fin 1 => (1 : ℝ)) i * (fun _ : Fin 1 => (1 : ℝ)) j * 1 =
    (fun _ : Fin 1 => (1 : ℝ)) i * (fun _ : Fin 1 => (1 : ℝ)) j * 1 :=
  ipf_unique _ _ _ _ (fun _ _ => 1) (fun _ => one_pos) (fun _ => one_pos) (fun _ => one_pos)
    (fun _ => one_pos) (fun _ _ => zero_le_one) (fun _ => rfl) (fun _ => rfl)

/-- Generalised Kullback-Leibler divergence ∑ S (log S − log T) − S + T of tables. -/
def kl {m n : ℕ} (S T : Fin m → Fin n → ℝ) : ℝ :=
  ∑ i, ∑ j, (S i j * (log (S i j) - log (T i j)) - S i j + T i j)

/-- The same for vectors (the margins). -/
def kv {m : ℕ} (o r : Fin m → ℝ) : ℝ := ∑ i, (o i * (log (o i) - log (r i)) - o i + r i)

lemma kv_nonneg {m : ℕ} (o r : Fin m → ℝ) (ho : ∀ i, 0 ≤ o i) (hr : ∀ i, 0 < r i) : 0 ≤ kv o r := by
  refine sum_nonneg fun i _ => ?_
  rcases (ho i).eq_or_lt with h | h
  · rw [← h]; simp only [log_zero, zero_sub, mul_neg, zero_mul, neg_zero, sub_self, zero_add]; exact (hr i).le
  · have := log_le_sub_one_of_pos (div_pos (hr i) h)
    rw [log_div (hr i).ne' h.ne'] at this
    have h2 : o i * (log (r i) - log (o i)) ≤ o i * (r i / o i - 1) := mul_le_mul_of_nonneg_left this h.le
    have h3 : o i * (r i / o i - 1) = r i - o i := by field_simp
    nlinarith

/-- grvty(cons = "both"), one row step of the Furness iteration, T'_ij = T_ij O_i / R_i
(R_i the row sums of T > 0): for every table S with row sums O,
D(S ‖ T) = D(S ‖ T') + D(O ‖ R) (a Pythagorean identity). -/
theorem row_step {m n : ℕ} (T S : Fin m → Fin n → ℝ) (O : Fin m → ℝ) (hT : ∀ i j, 0 < T i j)
    (hO : ∀ i, 0 < O i) (hn : ∀ i, 0 < ∑ j, T i j) (hS : ∀ i, ∑ j, S i j = O i) :
    kl S T = kl S (fun i j => T i j * O i / ∑ j, T i j) + kv O (fun i => ∑ j, T i j) := by
  unfold kl kv
  rw [← sum_add_distrib]
  refine sum_congr rfl fun i _ => ?_
  beta_reduce
  have hS' := hS i
  generalize hR : ∑ j, T i j = R
  have hRp : 0 < R := hR ▸ hn i
  have hl : ∀ j, log (T i j * O i / R) = log (T i j) + log (O i) - log R := fun j => by
    rw [log_div (mul_pos (hT i j) (hO i)).ne' hRp.ne', log_mul (hT i j).ne' (hO i).ne']
  have hT' : ∑ j, T i j * O i / R = O i := by
    rw [← sum_div, ← sum_mul, hR, mul_div_cancel_left₀ _ hRp.ne']
  simp only [hl]
  have e : ∀ j, S i j * (log (S i j) - log (T i j)) - S i j + T i j =
      (S i j * (log (S i j) - (log (T i j) + log (O i) - log R)) - S i j + T i j * O i / R) +
      S i j * (log (O i) - log R) + (T i j - T i j * O i / R) := fun j => by ring
  rw [sum_congr rfl fun j _ => e j]
  simp only [sum_add_distrib, sum_sub_distrib, ← sum_mul, hS', hT', hR]
  ring

/-- Hence one Furness step never increases the divergence from any table with the
target row sums: D(S ‖ T') ≤ D(S ‖ T). The column step is the row step of the transpose. -/
theorem row_mono {m n : ℕ} (T S : Fin m → Fin n → ℝ) (O : Fin m → ℝ) (hT : ∀ i j, 0 < T i j)
    (hO : ∀ i, 0 < O i) (hn : ∀ i, 0 < ∑ j, T i j) (hS : ∀ i, ∑ j, S i j = O i) :
    kl S (fun i j => T i j * O i / ∑ j, T i j) ≤ kl S T := by
  rw [row_step T S O hT hO hn hS]
  linarith [kv_nonneg O (fun i => ∑ j, T i j) (fun i => (hO i).le) hn]

end Crimlab.Ipf
