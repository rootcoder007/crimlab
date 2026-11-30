/-
  crimlab: inst/lean/Det.lean

  detcrv() (R/detcrv.R): the ROC convex hull and its equal error rate.
  The points (pfa, pmiss) include the two trivial decisions (1, 0)
  (threshold −Inf) and (0, 1) (the largest threshold). .dethull() keeps the
  lower monotone chain (strict left turns) and drops a vertical end above
  (1, 0); .deteer() interpolates where pmiss − pfa changes sign.

    * cheb: increasing slopes, the partial sums lie below the chord.
    * hull_below: every vertex of a strictly convex chain from (0, y₀),
      y₀ ≤ 1, to (1, 0) has pfa + pmiss ≤ 1.
    * eer_half: hence the reported EER is at most 1/2.
-/
import Mathlib

open Finset

namespace Crimlab.Det

/-- Increasing slopes s with positive steps dx: the partial sum after i steps
lies below the chord of the whole chain (cross-multiplied). -/
theorem cheb (dx s : ℕ → ℝ) (i N : ℕ) (hi : i ≤ N) (hd : ∀ j < N, 0 ≤ dx j)
    (hs : ∀ a b, a ≤ b → b < N → s a ≤ s b) :
    (∑ j ∈ range N, dx j) * (∑ j ∈ range i, s j * dx j) ≤
      (∑ j ∈ range i, dx j) * (∑ j ∈ range N, s j * dx j) := by
  rw [← sum_range_add_sum_Ico _ hi, ← sum_range_add_sum_Ico (fun j => s j * dx j) hi]
  have key : 0 ≤ (∑ a ∈ range i, dx a) * (∑ b ∈ Ico i N, s b * dx b) -
      (∑ b ∈ Ico i N, dx b) * (∑ a ∈ range i, s a * dx a) := by
    rw [sum_mul_sum, sum_mul_sum, sum_comm (s := Ico i N), ← sum_sub_distrib]
    refine sum_nonneg fun a ha => ?_
    rw [← sum_sub_distrib]
    refine sum_nonneg fun b hb => ?_
    have hab : a ≤ b := by
      have := mem_range.1 ha; have := (mem_Ico.1 hb).1; omega
    have ha' : 0 ≤ dx a := hd a (by have := mem_range.1 ha; omega)
    nlinarith [hs a b hab (mem_Ico.1 hb).2, mul_nonneg ha' (hd b (mem_Ico.1 hb).2)]
  nlinarith [key]

/-- The chain's strict left turns at every interior vertex make the edge
slopes increase: s a ≤ s b for a ≤ b < N. -/
theorem slope_mono (x y : ℕ → ℝ) (N : ℕ) (hx : ∀ j < N, x j < x (j + 1))
    (ht : ∀ j, j + 2 ≤ N → 0 < (x (j + 1) - x j) * (y (j + 2) - y j) -
      (y (j + 1) - y j) * (x (j + 2) - x j)) :
    ∀ a b, a ≤ b → b < N →
      (y (a + 1) - y a) / (x (a + 1) - x a) ≤ (y (b + 1) - y b) / (x (b + 1) - x b) := by
  intro a b hab hb
  induction b, hab using Nat.le_induction with
  | base => exact le_rfl
  | succ b hab ih =>
    refine (ih (by omega)).trans ?_
    have h1 := sub_pos.2 (hx b (by omega)); have h2 := sub_pos.2 (hx (b + 1) hb)
    have h := ht b (by omega)
    rw [div_le_div_iff₀ h1 h2]; nlinarith

/-- Every vertex of a chain with increasing x, strict left turns, from
(0, y₀) with y₀ ≤ 1 to (1, 0) has x + y ≤ 1 (on or below the chance line). -/
theorem hull_below (x y : ℕ → ℝ) (N : ℕ) (h0 : x 0 = 0) (hN : x N = 1)
    (hyN : y N = 0) (hy0 : y 0 ≤ 1) (hx : ∀ j < N, x j < x (j + 1))
    (ht : ∀ j, j + 2 ≤ N → 0 < (x (j + 1) - x j) * (y (j + 2) - y j) -
      (y (j + 1) - y j) * (x (j + 2) - x j)) :
    ∀ i ≤ N, x i + y i ≤ 1 := by
  intro i hi
  have tx : ∀ k, ∑ j ∈ range k, (x (j + 1) - x j) = x k - x 0 :=
    fun k => sum_range_sub x k
  have ty : ∀ k ≤ N, ∑ j ∈ range k, (y (j + 1) - y j) / (x (j + 1) - x j) *
      (x (j + 1) - x j) = y k - y 0 := by
    intro k hk; rw [← sum_range_sub y k]; refine sum_congr rfl fun j hj => ?_
    have := sub_pos.2 (hx j (by have := mem_range.1 hj; omega))
    field_simp
  have c := cheb (fun j => x (j + 1) - x j) (fun j => (y (j + 1) - y j) / (x (j + 1) - x j))
    i N hi (fun j hj => (sub_pos.2 (hx j hj)).le) (slope_mono x y N hx ht)
  simp only [tx, ty i hi, ty N le_rfl, h0, hN, hyN] at c
  have mono : ∀ k, i ≤ k → k ≤ N → x i ≤ x k := by
    intro k hk; induction k, hk using Nat.le_induction with
    | base => intro _; exact le_rfl
    | succ k _ ih => intro hk; exact (ih (by omega)).trans (hx k (by omega)).le
  have hxi : x i ≤ 1 := hN ▸ mono N hi le_rfl
  nlinarith

/-- .deteer(), interpolation branch: d = pmiss − pfa positive at hull vertex k
and negative at k + 1; the reported EER x_k + l (x_{k+1} − x_k),
l = d_k / (d_k − d_{k+1}), is at most 1/2. -/
theorem eer_half (x y : ℕ → ℝ) (N : ℕ) (h0 : x 0 = 0) (hN : x N = 1)
    (hyN : y N = 0) (hy0 : y 0 ≤ 1) (hx : ∀ j < N, x j < x (j + 1))
    (ht : ∀ j, j + 2 ≤ N → 0 < (x (j + 1) - x j) * (y (j + 2) - y j) -
      (y (j + 1) - y j) * (x (j + 2) - x j))
    (k : ℕ) (hk : k + 1 ≤ N) (hp : 0 < y k - x k) (hn : y (k + 1) - x (k + 1) < 0) :
    x k + (y k - x k) / ((y k - x k) - (y (k + 1) - x (k + 1))) * (x (k + 1) - x k)
      ≤ 1 / 2 := by
  have hb := hull_below x y N h0 hN hyN hy0 hx ht
  have b0 := hb k (by omega); have b1 := hb (k + 1) hk
  have hd : 0 < (y k - x k) - (y (k + 1) - x (k + 1)) := by linarith
  generalize hL : (y k - x k) / ((y k - x k) - (y (k + 1) - x (k + 1))) = L
  have l0 : 0 ≤ L := hL ▸ (div_pos hp hd).le
  have l1 : L ≤ 1 := hL ▸ (div_le_one hd).2 (by linarith)
  have hm : L * ((y k - x k) - (y (k + 1) - x (k + 1))) = y k - x k := by
    rw [← hL]; exact div_mul_cancel₀ _ hd.ne'
  have key : (x k + y k) + L * ((x (k + 1) + y (k + 1)) - (x k + y k)) =
      2 * (x k + L * (x (k + 1) - x k)) := by linear_combination (-1 : ℝ) * hm
  nlinarith [mul_le_mul_of_nonneg_left b1 l0, mul_le_mul_of_nonneg_left b0 (sub_nonneg.2 l1)]

/-- .deteer(), vertex branch: the first vertex with d ≤ 0 is the first vertex
(then pmiss = pfa = 0) or has d = 0; the reported EER x_k is at most 1/2. -/
theorem eer_vtx (x y : ℕ → ℝ) (N : ℕ) (h0 : x 0 = 0) (hN : x N = 1)
    (hyN : y N = 0) (hy0 : y 0 ≤ 1) (hx : ∀ j < N, x j < x (j + 1))
    (ht : ∀ j, j + 2 ≤ N → 0 < (x (j + 1) - x j) * (y (j + 2) - y j) -
      (y (j + 1) - y j) * (x (j + 2) - x j))
    (k : ℕ) (hk : k ≤ N) (hc : k = 0 ∨ y k = x k) : x k ≤ 1 / 2 := by
  rcases hc with rfl | hc
  · rw [h0]; norm_num
  · have := hull_below x y N h0 hN hyN hy0 hx ht k hk; linarith

end Crimlab.Det
