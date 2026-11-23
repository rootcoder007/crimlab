/-
  crimlab: inst/lean/Assoc.lean

  Pearson's statistic of an r x c table and the measures built on it
  (cramerv(), drftchisq(), drfthomog(), drftks(), drftpsi(), crsev(),
  zcomp()).

  With counts o(i, j) from 0, positive margins R(i), C(j) and total n,
  the statistic X^2 = sum (o - e)^2 / e with e = R C / n equals
  n (sum o^2 / (R C) - 1), and the sum is at most the number of rows and
  at most the number of columns. So X^2 <= n (k - 1) for k the smaller
  dimension, and Cramer's V = sqrt(X^2 / (n (k - 1))) is at most 1.

  A goodness-of-fit statistic is not negative and its expected counts
  N e_j / sum e add up to the observed total. The gap between two
  distribution functions is at most 1. Each term (p - q) log(p / q) of the
  population stability index is not negative, and the index is symmetric
  in the two samples. A severity index does not change when every weight
  is multiplied by the same positive number; standardised counts sum to 0
  over the units, and so does their weighted composite.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Assoc

variable {r c : ℕ}

/-- One cell of Pearson's statistic, expanded. -/
theorem cell (o e : ℝ) (he : e ≠ 0) : (o - e) ^ 2 / e = o ^ 2 / e - 2 * o + e := by
  field_simp
  ring

/-- Pearson's statistic with expected counts R C / n. -/
def chi2 (o : Fin r → Fin c → ℝ) (R : Fin r → ℝ) (C : Fin c → ℝ) (n : ℝ) : ℝ :=
  ∑ i, ∑ j, (o i j - R i * C j / n) ^ 2 / (R i * C j / n)

/-- The sum of o^2 / (R C) over the cells. -/
def sq (o : Fin r → Fin c → ℝ) (R : Fin r → ℝ) (C : Fin c → ℝ) : ℝ :=
  ∑ i, ∑ j, o i j ^ 2 / (R i * C j)

/-- Pearson's statistic is n (sum o^2 / (R C) - 1). -/
theorem chi2_eq (o : Fin r → Fin c → ℝ) (R : Fin r → ℝ) (C : Fin c → ℝ) (n : ℝ)
    (hR : ∀ i, 0 < R i) (hC : ∀ j, 0 < C j) (hn : 0 < n)
    (hr : ∀ i, ∑ j, o i j = R i) (sR : ∑ i, R i = n) (sC : ∑ j, C j = n) :
    chi2 o R C n = n * (sq o R C - 1) := by
  have h1 : ∀ i j, (o i j - R i * C j / n) ^ 2 / (R i * C j / n) =
      n * (o i j ^ 2 / (R i * C j)) - 2 * o i j + R i * C j / n := by
    intro i j
    have := hR i
    have := hC j
    rw [cell _ _ (by positivity)]
    field_simp
  have h2 : ∑ i, ∑ j, o i j = n := by
    rw [← sR]
    exact Finset.sum_congr rfl fun i _ => hr i
  have h3 : ∑ i, ∑ j, R i * C j / n = n := by
    have : ∀ i, ∑ j, R i * C j / n = R i := by
      intro i
      rw [← Finset.sum_div, ← Finset.mul_sum, sC]
      field_simp
    rw [Finset.sum_congr rfl fun i _ => this i, sR]
  unfold chi2 sq
  simp_rw [h1, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
  rw [h2, h3]
  ring

/-- The sum of o^2 / (R C) is at most the number of columns. -/
theorem sq_le_cols (o : Fin r → Fin c → ℝ) (R : Fin r → ℝ) (C : Fin c → ℝ)
    (ho : ∀ i j, 0 ≤ o i j) (hR : ∀ i, 0 < R i) (hC : ∀ j, 0 < C j)
    (hr : ∀ i, ∑ j, o i j = R i) (hc : ∀ j, ∑ i, o i j = C j) : sq o R C ≤ c := by
  unfold sq
  rw [Finset.sum_comm]
  calc ∑ j, ∑ i, o i j ^ 2 / (R i * C j) ≤ ∑ j, ∑ i, o i j / C j := by
        refine Finset.sum_le_sum fun j _ => Finset.sum_le_sum fun i _ => ?_
        have h1 : o i j ≤ R i := by
          rw [← hr i]
          exact Finset.single_le_sum (fun k _ => ho i k) (Finset.mem_univ j)
        have := hR i
        have := hC j
        rw [div_le_div_iff₀ (by positivity) (hC j)]
        nlinarith [mul_nonneg (ho i j) (hC j).le, mul_nonneg (mul_nonneg (ho i j) (hC j).le)
          (sub_nonneg.mpr h1)]
    _ = ∑ _j : Fin c, (1 : ℝ) := by
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [← Finset.sum_div, hc j, div_self (hC j).ne']
    _ = c := by simp

/-- The sum of o^2 / (R C) is at most the number of rows. -/
theorem sq_le_rows (o : Fin r → Fin c → ℝ) (R : Fin r → ℝ) (C : Fin c → ℝ)
    (ho : ∀ i j, 0 ≤ o i j) (hR : ∀ i, 0 < R i) (hC : ∀ j, 0 < C j)
    (hr : ∀ i, ∑ j, o i j = R i) (hc : ∀ j, ∑ i, o i j = C j) : sq o R C ≤ r := by
  unfold sq
  calc ∑ i, ∑ j, o i j ^ 2 / (R i * C j) ≤ ∑ i, ∑ j, o i j / R i := by
        refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => ?_
        have h1 : o i j ≤ C j := by
          rw [← hc j]
          exact Finset.single_le_sum (fun k _ => ho k j) (Finset.mem_univ i)
        have := hR i
        have := hC j
        rw [div_le_div_iff₀ (by positivity) (hR i)]
        nlinarith [mul_nonneg (ho i j) (hR i).le, mul_nonneg (mul_nonneg (ho i j) (hR i).le)
          (sub_nonneg.mpr h1)]
    _ = ∑ _i : Fin r, (1 : ℝ) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [← Finset.sum_div, hr i, div_self (hR i).ne']
    _ = r := by simp

/-- Pearson's statistic is at most n (k - 1), k the smaller dimension. -/
theorem chi2_le (o : Fin r → Fin c → ℝ) (R : Fin r → ℝ) (C : Fin c → ℝ) (n : ℝ)
    (ho : ∀ i j, 0 ≤ o i j) (hR : ∀ i, 0 < R i) (hC : ∀ j, 0 < C j) (hn : 0 < n)
    (hr : ∀ i, ∑ j, o i j = R i) (hc : ∀ j, ∑ i, o i j = C j)
    (sR : ∑ i, R i = n) (sC : ∑ j, C j = n) :
    chi2 o R C n ≤ n * (min (r : ℝ) c - 1) := by
  rw [chi2_eq o R C n hR hC hn hr sR sC]
  have := le_min (sq_le_rows o R C ho hR hC hr hc) (sq_le_cols o R C ho hR hC hr hc)
  exact mul_le_mul_of_nonneg_left (by linarith) hn.le

/-- Cramer's V, the root of X^2 / (n (k - 1)), is at most 1 once X^2 is at
most n (k - 1). -/
theorem cramer_le_one (x2 n k : ℝ) (hn : 0 < n) (hk : 1 < k) (h : x2 ≤ n * (k - 1)) :
    Real.sqrt (x2 / (n * (k - 1))) ≤ 1 := by
  have : 0 < n * (k - 1) := mul_pos hn (by linarith)
  rw [Real.sqrt_le_iff]
  refine ⟨by norm_num, ?_⟩
  rw [one_pow, div_le_one this]
  exact h

/-- A chi-square statistic sum (O - E)^2 / E with positive expected counts
is not negative. -/
theorem gof_nonneg {k : ℕ} (O E : Fin k → ℝ) (hE : ∀ j, 0 < E j) :
    0 ≤ ∑ j, (O j - E j) ^ 2 / E j :=
  Finset.sum_nonneg fun j _ => div_nonneg (sq_nonneg _) (hE j).le

/-- The expected counts N e_j / sum e add up to the observed total N. -/
theorem gof_expected_sum {k : ℕ} (e : Fin k → ℝ) (N : ℝ) (h : ∑ j, e j ≠ 0) :
    ∑ j, N * e j / ∑ i, e i = N := by
  rw [← Finset.sum_div, ← Finset.mul_sum]
  field_simp

/-- The gap between two distribution functions, each in [0, 1], is at most
1: the Kolmogorov-Smirnov statistic lies in [0, 1]. -/
theorem ks_gap (a b : ℝ) (a0 : 0 ≤ a) (a1 : a ≤ 1) (b0 : 0 ≤ b) (b1 : b ≤ 1) :
    0 ≤ |a - b| ∧ |a - b| ≤ 1 :=
  ⟨abs_nonneg _, abs_le.mpr ⟨by linarith, by linarith⟩⟩

/-- Each term of the population stability index is not negative. -/
theorem psi_term_nonneg (p q : ℝ) (hp : 0 < p) (hq : 0 < q) : 0 ≤ (p - q) * Real.log (p / q) := by
  rcases le_total q p with h | h
  · exact mul_nonneg (by linarith) (Real.log_nonneg (by rw [le_div_iff₀ hq]; linarith))
  · exact mul_nonneg_of_nonpos_of_nonpos (by linarith)
      (Real.log_nonpos (by positivity) (by rw [div_le_one hq]; exact h))

/-- The population stability index is symmetric in the two samples. -/
theorem psi_symm (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (q - p) * Real.log (q / p) = (p - q) * Real.log (p / q) := by
  rw [Real.log_div hq.ne' hp.ne', Real.log_div hp.ne' hq.ne']
  ring

/-- A severity index 100 (per sev / P) / (per sev_b / P_b), sev = sum w x,
does not change when every weight is multiplied by a positive number. -/
theorem sev_index_scale {k : ℕ} (w x xb : Fin k → ℝ) (per P Pb a : ℝ) (ha : a ≠ 0) :
    100 * (per * (∑ o, a * w o * x o) / P) / (per * (∑ o, a * w o * xb o) / Pb) =
      100 * (per * (∑ o, w o * x o) / P) / (per * (∑ o, w o * xb o) / Pb) := by
  have e1 : ∑ o, a * w o * x o = a * ∑ o, w o * x o := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun o _ => by ring
  have e2 : ∑ o, a * w o * xb o = a * ∑ o, w o * xb o := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun o _ => by ring
  rw [e1, e2]
  have e3 : ∀ u v : ℝ, 100 * (per * (a * u) / P) / (per * (a * v) / Pb) =
      a * (100 * (per * u / P)) / (a * (per * v / Pb)) := fun u v => by ring
  rw [e3, mul_div_mul_left _ _ ha]

/-- Standardised values (x - mean) / s sum to 0 over the m units. -/
theorem z_sum_zero {m : ℕ} (x : Fin m → ℝ) (s : ℝ) (hm : 0 < m) :
    ∑ u, (x u - (∑ v, x v) / m) / s = 0 := by
  have h : (m : ℝ) ≠ 0 := by positivity
  rw [← Finset.sum_div, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul, mul_div_cancel₀ _ h, sub_self, zero_div]

/-- A weighted composite of columns that each sum to 0 over the units sums
to 0 over the units. -/
theorem comp_sum_zero {m k : ℕ} (z : Fin m → Fin k → ℝ) (w : Fin k → ℝ)
    (hz : ∀ cc, ∑ u, z u cc = 0) : ∑ u, ∑ cc, w cc * z u cc = 0 := by
  rw [Finset.sum_comm]
  refine Finset.sum_eq_zero fun cc _ => ?_
  rw [← Finset.mul_sum, hz cc, mul_zero]

/-- The confidence N_ab / N_a of an association rule lies in [0, 1]. -/
theorem conf_mem (nab na : ℝ) (h0 : 0 ≤ nab) (h1 : nab ≤ na) : 0 ≤ nab / na ∧ nab / na ≤ 1 :=
  ⟨div_nonneg h0 (h0.trans h1), div_le_one_of_le₀ h1 (h0.trans h1)⟩

/-- The lift N_ab N / (N_a N_b) is the confidence over the share of b. -/
theorem lift_eq (nab na nb n : ℝ) (ha : na ≠ 0) (hb : nb ≠ 0) (hn : n ≠ 0) :
    nab * n / (na * nb) = nab / na / (nb / n) := by
  field_simp

/-- The lift is the same for a => b and b => a. -/
theorem lift_symm (nab na nb n : ℝ) : nab * n / (na * nb) = nab * n / (nb * na) := by
  rw [mul_comm na nb]

/-- The support N_ab / N of a rule is at most its coverage N_a / N. -/
theorem supp_le_cov (nab na n : ℝ) (hn : 0 < n) (h : nab ≤ na) : nab / n ≤ na / n :=
  div_le_div_of_nonneg_right h hn.le

end Crimlab.Assoc
