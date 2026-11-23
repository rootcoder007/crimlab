/-
  crimlab: inst/lean/Sketch.lean

  One-pass summaries (onlsmry(), smryupd(), smrymrg(), smrystat(),
  rsvidx(), rsvsmp(), dstnskch(), skchmrg(), dstncnt()).

    * Two blocks of a and b values with means mA, mB and sums of squares
      about their own means M2A, M2B merge exactly: the pooled mean is
      mA + d b / (a + b), d = mB - mA, and the pooled sum of squares is
      M2A + M2B + d^2 a b / (a + b).
    * Reservoir sampling: an item that enters at step i with probability
      k / i and survives each later step t with probability 1 - 1 / t is in
      the sample after n steps with probability k / n.
    * A distinct-count sketch keeps, in each register, the largest rank
      seen; the registers of two sketches merged by the larger value are
      the registers of the pooled values. The raw estimate alpha m^2 /
      sum 2^(-M) is at least alpha m, and linear counting m log(m / V) is
      not negative.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

namespace Crimlab.Sketch

/-- The sum of squares of x about any point c is the sum about the mean m
plus n (m - c)^2. -/
theorem ss_about {n : ℕ} (x : Fin n → ℝ) (m c : ℝ) (hm : ∑ i, x i = n * m) :
    ∑ i, (x i - c) ^ 2 = ∑ i, (x i - m) ^ 2 + n * (m - c) ^ 2 := by
  have h : ∀ i, (x i - c) ^ 2 = (x i - m) ^ 2 + 2 * (m - c) * (x i - m) + (m - c) ^ 2 :=
    fun i => by ring
  simp_rw [h, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib, hm]
  simp

/-- The mean of two merged blocks is mA + d b / (a + b), d = mB - mA. -/
theorem merge_mean (a b mA mB : ℝ) (h : a + b ≠ 0) :
    (a * mA + b * mB) / (a + b) = mA + (mB - mA) * b / (a + b) := by
  field_simp
  ring

/-- The sum of squares of two merged blocks about the pooled mean is
M2A + M2B + d^2 a b / (a + b). -/
theorem merge_m2 {a b : ℕ} (x : Fin a → ℝ) (y : Fin b → ℝ) (mA mB : ℝ) (hab : 0 < a + b)
    (hA : ∑ i, x i = a * mA) (hB : ∑ j, y j = b * mB) :
    ∑ i, (x i - (a * mA + b * mB) / (a + b)) ^ 2 + ∑ j, (y j - (a * mA + b * mB) / (a + b)) ^ 2 =
      ∑ i, (x i - mA) ^ 2 + ∑ j, (y j - mB) ^ 2 + (mB - mA) ^ 2 * (a * b) / (a + b) := by
  have h : (a : ℝ) + b ≠ 0 := by
    have : (0 : ℝ) < a + b := by exact_mod_cast hab
    exact this.ne'
  rw [ss_about x mA _ hA, ss_about y mB _ hB]
  field_simp
  ring

/-- Reservoir sampling: surviving steps i + 1, ..., n, each with
probability 1 - 1 / t, has probability i / n. -/
theorem survive (i n : ℕ) (hi : 0 < i) (h : i ≤ n) :
    ∏ t ∈ Finset.Ioc i n, (1 - 1 / (t : ℝ)) = i / n := by
  induction n, h using Nat.le_induction with
  | base =>
    have : (i : ℝ) ≠ 0 := by positivity
    simp [this]
  | succ n hn ih =>
    have h1 : (n : ℝ) ≠ 0 := by
      have : 0 < n := lt_of_lt_of_le hi hn
      positivity
    rw [Finset.prod_Ioc_succ_top hn, ih]
    push_cast
    field_simp
    ring

/-- An item entering at step i with probability k / i is in the sample
after n steps with probability k / n. -/
theorem reservoir (k i n : ℕ) (hi : 0 < i) (h : i ≤ n) :
    (k : ℝ) / i * ∏ t ∈ Finset.Ioc i n, (1 - 1 / (t : ℝ)) = k / n := by
  have : (i : ℝ) ≠ 0 := by positivity
  rw [survive i n hi h]
  field_simp

/-- The register of the pooled values is the larger of the two registers:
merging two sketches gives the sketch of both streams together. -/
theorem register_merge {α : Type*} [DecidableEq α] (s t : Finset α) (rank : α → ℕ) :
    (s ∪ t).sup rank = max (s.sup rank) (t.sup rank) :=
  Finset.sup_union

/-- The raw estimate alpha m^2 / sum 2^(-M) is at least alpha m. -/
theorem raw_ge {m : ℕ} (M : Fin m → ℕ) (alpha : ℝ) (ha : 0 ≤ alpha) (hm : 0 < m) :
    alpha * m ≤ alpha * (m : ℝ) ^ 2 / ∑ j, (2 : ℝ)⁻¹ ^ M j := by
  have hm' : (0 : ℝ) < m := by exact_mod_cast hm
  have hpos : 0 < ∑ j, (2 : ℝ)⁻¹ ^ M j :=
    Finset.sum_pos (fun j _ => by positivity) ⟨⟨0, hm⟩, Finset.mem_univ _⟩
  have hle : ∑ j, (2 : ℝ)⁻¹ ^ M j ≤ m := by
    calc ∑ j, (2 : ℝ)⁻¹ ^ M j ≤ ∑ _j : Fin m, (1 : ℝ) :=
          Finset.sum_le_sum fun j _ => pow_le_one₀ (by norm_num) (by norm_num)
      _ = m := by simp
  rw [le_div_iff₀ hpos]
  nlinarith [mul_nonneg ha hm'.le]

/-- Linear counting m log(m / V) with V of the m registers empty is not
negative. -/
theorem linear_count_nonneg (m V : ℝ) (hV : 0 < V) (h : V ≤ m) : 0 ≤ m * Real.log (m / V) :=
  mul_nonneg (hV.le.trans h) (Real.log_nonneg (by rw [le_div_iff₀ hV]; linarith))

end Crimlab.Sketch
