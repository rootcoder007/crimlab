/-
  crimlab: inst/lean/Tpm.lean

  evfac() (R/evfac.R, .eftpm()): the truncated product P-value of
  Zaykin et al. (2002), W = ∏_{p_k ≤ τ} p_k.

    * vol_cube: for u uniform on [0, 1]^k (Lebesgue measure on the cube),
      P(∏ u_i ≤ y) = F_k(y) = y ∑_{s<k} (−log y)^s / s! for 0 < y < 1 and 1
      for y ≥ 1. Proof by induction on k: Fubini over the first coordinate
      (cube_split, slice_in, slice_out) and the recursion
      F_{k+1}(y) = y + ∫_y^1 F_k(y/t) dt (fp_rec, psi_step), whose terms are
      integrated by the fundamental theorem of calculus (term_int).
    * tot_law: the sum .eftpm() accumulates,
      ∑_{j=1}^K C(K, j)(1 − τ)^(K−j) [w ∑_{s<j} (j log τ − log w)^s / s! if
      w ≤ τ^j, else τ^j], equals ∑_j C(K, j) τ^j (1 − τ)^(K−j) P(∏_{i<j} U_i ≤
      w / τ^j) (fp_scale), the law of total probability over the number j of
      p-values at or below τ; tm_eq is the code's exp(lw + s log q − lgamma(s+1))
      = w q^s / s! (lgamma(s + 1) = log s!).
    * Tpm2.lean proves the law from the model itself (K independent
      uniforms on (0, 1)), the conditioning step included: P(W ≤ w) =
      tot K τ w for 0 < τ ≤ 1 and 0 < w < 1 (tpm_law); the j = 0 term
      (W = 1 > w) is 0.
-/
import Mathlib

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset Real MeasureTheory

namespace Crimlab.Tpm

/-- ∫_x^1 (x/t) (log t − log x)^s / s! dt = x (−log x)^(s+1) / (s+1)! for 0 < x ≤ 1. -/
lemma term_int {x : ℝ} (hx : 0 < x) (hx1 : x ≤ 1) (s : ℕ) :
    ∫ t in x..1, x / t * ((log t - log x) ^ s / s.factorial) =
      x * ((-log x) ^ (s + 1) / (s + 1).factorial) := by
  have hpos : ∀ t ∈ Set.uIcc x 1, 0 < t := fun t ht => by
    rw [Set.uIcc_of_le hx1] at ht; exact hx.trans_le ht.1
  have hd : ∀ t ∈ Set.uIcc x 1, HasDerivAt (fun t => x * ((log t - log x) ^ (s + 1) / (s + 1).factorial))
      (x / t * ((log t - log x) ^ s / s.factorial)) t := by
    intro t ht
    have h0 := hpos t ht
    have := (((hasDerivAt_log h0.ne').sub_const (log x)).pow (s + 1)).div_const ((s + 1).factorial : ℝ) |>.const_mul x
    convert this using 1
    rw [Nat.factorial_succ]; push_cast; field_simp
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd]
  · simp
  · apply ContinuousOn.intervalIntegrable
    apply ContinuousOn.mul (continuousOn_const.div continuousOn_id fun t ht => (hpos t ht).ne')
    exact ((continuousOn_log.mono fun t ht => (hpos t ht).ne').sub continuousOn_const).pow s |>.div_const _

/-- The distribution function of a product of k independent uniforms on (0, 1),
F_k(x) = x ∑_{s<k} (−log x)^s / s! for 0 < x ≤ 1. -/
def fp (k : ℕ) (x : ℝ) : ℝ := x * ∑ s ∈ range k, (-log x) ^ s / s.factorial

/-- Conditioning on the last factor t: P(U t ≤ x) = x + ∫_x^1 F_k(x/t) dt
(for t ≤ x the event is sure, for t > x it has probability F_k(x/t)). -/
theorem fp_rec {x : ℝ} (hx : 0 < x) (hx1 : x ≤ 1) (k : ℕ) :
    fp (k + 1) x = x + ∫ t in x..1, fp k (x / t) := by
  have hpos : ∀ t ∈ Set.uIcc x 1, 0 < t := fun t ht => by
    rw [Set.uIcc_of_le hx1] at ht; exact hx.trans_le ht.1
  have heq : Set.EqOn (fun t => fp k (x / t))
      (fun t => ∑ s ∈ range k, x / t * ((log t - log x) ^ s / s.factorial)) (Set.uIcc x 1) := by
    intro t ht
    simp only [fp, mul_sum]
    rw [log_div hx.ne' (hpos t ht).ne', neg_sub]
  rw [intervalIntegral.integral_congr heq, intervalIntegral.integral_finsetSum]
  · simp only [term_int hx hx1]
    rw [fp, sum_range_succ', mul_add, mul_sum]
    simp
    ring
  · intro s _
    apply ContinuousOn.intervalIntegrable
    apply ContinuousOn.mul (continuousOn_const.div continuousOn_id fun t ht => (hpos t ht).ne')
    exact ((continuousOn_log.mono fun t ht => (hpos t ht).ne').sub continuousOn_const).pow s |>.div_const _

/-- The scaling the code applies: given k p-values below τ they are τ U_i, so
P(τ^k ∏ U ≤ w) = F_k(w / τ^k); times τ^k this is w ∑_{s<k} (k log τ − log w)^s / s!. -/
lemma fp_scale {τ w : ℝ} (ht : 0 < τ) (hw : 0 < w) (k : ℕ) :
    τ ^ k * fp k (w / τ ^ k) = w * ∑ s ∈ range k, (k * log τ - log w) ^ s / s.factorial := by
  have hk : 0 < τ ^ k := pow_pos ht k
  have hl : -log (w / τ ^ k) = k * log τ - log w := by
    rw [log_div hw.ne' hk.ne', log_pow]; ring
  rw [fp, hl, ← mul_assoc, mul_div_cancel₀ _ hk.ne']

/-- The term of .eftpm(): exp(lw + s log q − log s!) = e^lw q^s / s! for q > 0. -/
theorem tm_eq (lw q : ℝ) (hq : 0 < q) (s : ℕ) :
    exp (lw + s * log q - log s.factorial) = exp lw * (q ^ s / s.factorial) := by
  have hf : (0 : ℝ) < s.factorial := by exact_mod_cast s.factorial_pos
  rw [exp_sub, exp_add, exp_log hf, ← log_pow, exp_log (pow_pos hq s)]
  ring

/-- P(∏_{i<k} U_i ≤ y) for y > 0: F_k(y) below 1, 1 from 1 on. -/
def phi (k : ℕ) (y : ℝ) : ℝ := if y ≤ 1 then fp k y else 1

/-- .eftpm(): the sum the code accumulates before min(1, ·), for K p-values,
truncation τ and observed w = ∏_{p_k ≤ τ} p_k = exp(lw). -/
def tot (K : ℕ) (τ w : ℝ) : ℝ :=
  ∑ j ∈ Icc 1 K, (K.choose j : ℝ) * (1 - τ) ^ (K - j) *
    (if w ≤ τ ^ j then w * ∑ s ∈ range j, (j * log τ - log w) ^ s / s.factorial else τ ^ j)

/-- evfac(): the code's sum is the law of total probability over the number j ≥ 1
of p-values at or below τ: binomial weight C(K, j) τ^j (1 − τ)^(K−j) times
P(τ^j ∏_{i<j} U_i ≤ w) = F_j(w / τ^j) (capped at 1). -/
theorem tot_law {τ w : ℝ} (ht : 0 < τ) (hw : 0 < w) (K : ℕ) :
    tot K τ w = ∑ j ∈ Icc 1 K, ((K.choose j : ℝ) * τ ^ j * (1 - τ) ^ (K - j)) * phi j (w / τ ^ j) := by
  unfold tot
  refine sum_congr rfl fun j _ => ?_
  have hk : 0 < τ ^ j := pow_pos ht j
  unfold phi
  by_cases h : w ≤ τ ^ j
  · rw [ite_eq_left h, ite_eq_left ((div_le_one hk).2 h), ← fp_scale ht hw j]; ring
  · rw [ite_eq_right h, ite_eq_right (by rwa [div_le_one hk]), mul_one]; ring

/-- The event ∏ u_i ≤ y on the unit cube [0, 1]^k. -/
def cube (k : ℕ) (y : ℝ) : Set (Fin k → ℝ) := {u | (∀ i, u i ∈ Set.Icc (0 : ℝ) 1) ∧ ∏ i, u i ≤ y}

/-- The same event for (t, v) ∈ ℝ × ℝ^k with u = (t, v): t ∏ v ≤ y. -/
def cubT (k : ℕ) (y : ℝ) : Set (ℝ × (Fin k → ℝ)) :=
  {p | p.1 ∈ Set.Icc (0 : ℝ) 1 ∧ (∀ i, p.2 i ∈ Set.Icc (0 : ℝ) 1) ∧ p.1 * ∏ i, p.2 i ≤ y}

lemma cubT_meas (k : ℕ) (y : ℝ) : MeasurableSet (cubT k y) := by
  have h1 : MeasurableSet {p : ℝ × (Fin k → ℝ) | p.1 ∈ Set.Icc (0 : ℝ) 1} :=
    measurableSet_Icc.preimage measurable_fst
  have h2 : MeasurableSet {p : ℝ × (Fin k → ℝ) | ∀ i, p.2 i ∈ Set.Icc (0 : ℝ) 1} := by
    rw [Set.ofPred_forall]
    exact MeasurableSet.iInter fun i => measurableSet_Icc.preimage ((measurable_pi_apply i).comp measurable_snd)
  have h3 : MeasurableSet {p : ℝ × (Fin k → ℝ) | p.1 * ∏ i, p.2 i ≤ y} :=
    measurableSet_le (by fun_prop : Continuous fun p : ℝ × (Fin k → ℝ) => p.1 * ∏ i, p.2 i).measurable
      measurable_const
  exact h1.inter (h2.inter h3)

lemma cube_split (k : ℕ) (y : ℝ) :
    volume (cube (k + 1) y) = (volume.prod volume) (cubT k y) := by
  have hm := MeasureTheory.measurePreserving_piFinSuccAbove (fun _ : Fin (k + 1) => (volume : Measure ℝ)) 0
  have he : cube (k + 1) y = (MeasurableEquiv.piFinSuccAbove (fun _ => ℝ) 0) ⁻¹' cubT k y := by
    ext u
    simp [cube, cubT, MeasurableEquiv.piFinSuccAbove_apply, Fin.prod_univ_succ, Fin.forall_fin_succ, Fin.tail, and_assoc]
  rw [he]
  exact hm.measure_preimage (cubT_meas k y).nullMeasurableSet

lemma slice_in {k : ℕ} {y t : ℝ} (ht : t ∈ Set.Ioc (0 : ℝ) 1) :
    Prod.mk t ⁻¹' cubT k y = cube k (y / t) := by
  ext v
  simp only [cubT, cube, Set.mem_preimage, Set.mem_ofPred_eq]
  rw [le_div_iff₀ ht.1, mul_comm (∏ i, v i) t]
  exact ⟨fun h => ⟨h.2.1, h.2.2⟩, fun h => ⟨⟨ht.1.le, ht.2⟩, h.1, h.2⟩⟩

lemma slice_out {k : ℕ} {y t : ℝ} (ht : t ∉ Set.Icc (0 : ℝ) 1) :
    Prod.mk t ⁻¹' cubT k y = ∅ := by
  ext v; simp only [cubT, Set.mem_preimage, Set.mem_ofPred_eq, Set.mem_empty_iff_false, iff_false]
  exact fun h => ht h.1

/-- P(∏_{i<k} U_i ≤ y) for y > 0: F_k(y) below 1 and 1 from 1 on. -/
def psi (k : ℕ) (y : ℝ) : ℝ := if y < 1 then fp k y else 1

lemma psi_meas (k : ℕ) : Measurable (psi k) := by
  unfold psi fp
  exact Measurable.ite (measurableSet_lt measurable_id measurable_const) (by fun_prop) measurable_const

lemma fp_nonneg {k : ℕ} {y : ℝ} (hy : 0 < y) (h1 : y ≤ 1) : 0 ≤ fp k y := by
  have : 0 ≤ -log y := neg_nonneg.2 (log_nonpos hy.le h1)
  unfold fp; positivity

lemma cube_le_one (k : ℕ) (y : ℝ) : volume (cube k y) ≤ 1 := by
  calc volume (cube k y) ≤ volume (Set.univ.pi fun _ : Fin k => Set.Icc (0 : ℝ) 1) :=
        measure_mono fun u hu i _ => hu.1 i
    _ = 1 := by rw [volume_pi_pi]; simp [Real.volume_Icc]

lemma psi_int {k : ℕ} {y : ℝ} (hy : 0 < y) (hb : ∀ z, 0 < z → 0 ≤ psi k z ∧ psi k z ≤ 1) :
    IntegrableOn (fun t => psi k (y / t)) (Set.Ioc 0 1) := by
  refine Measure.integrableOn_of_bounded (M := 1) (by simp)
    ((psi_meas k).comp (measurable_const.div measurable_id)).aestronglyMeasurable ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioc] with t ht
  have := hb (y / t) (div_pos hy ht.1)
  rw [Real.norm_eq_abs, abs_le]; constructor <;> linarith [this.1, this.2]

/-- ∫_0^1 P(∏_{i<k} U_i ≤ y/t) dt = P(∏_{i≤k} U_i ≤ y). -/
lemma psi_step {k : ℕ} {y : ℝ} (hy : 0 < y) (hb : ∀ z, 0 < z → 0 ≤ psi k z ∧ psi k z ≤ 1) :
    ∫ t in Set.Ioc 0 1, psi k (y / t) = psi (k + 1) y := by
  rw [← intervalIntegral.integral_of_le zero_le_one]
  have hII : IntervalIntegrable (fun t => psi k (y / t)) volume 0 1 :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le zero_le_one).2 (psi_int hy hb)
  rcases lt_or_ge y 1 with h1 | h1
  · have hA : IntervalIntegrable (fun t => psi k (y / t)) volume 0 y := hII.mono_set (by
      rw [Set.uIcc_of_le hy.le, Set.uIcc_of_le zero_le_one]; exact Set.Icc_subset_Icc le_rfl h1.le)
    have hB : IntervalIntegrable (fun t => psi k (y / t)) volume y 1 := hII.mono_set (by
      rw [Set.uIcc_of_le h1.le, Set.uIcc_of_le zero_le_one]; exact Set.Icc_subset_Icc hy.le le_rfl)
    rw [← intervalIntegral.integral_add_adjacent_intervals hA hB]
    have e1 : ∫ t in (0 : ℝ)..y, psi k (y / t) = ∫ t in (0 : ℝ)..y, (1 : ℝ) := by
      refine intervalIntegral.integral_congr_ae (Filter.Eventually.of_forall fun t ht => ?_)
      rw [Set.uIoc_of_le hy.le] at ht
      simp only [psi]; rw [ite_eq_right (not_lt.2 ((one_le_div ht.1).2 ht.2))]
    have e2 : ∫ t in y..1, psi k (y / t) = ∫ t in y..1, fp k (y / t) := by
      refine intervalIntegral.integral_congr_ae (Filter.Eventually.of_forall fun t ht => ?_)
      rw [Set.uIoc_of_le h1.le] at ht
      simp only [psi]; rw [ite_eq_left ((div_lt_one (hy.trans ht.1)).2 ht.1)]
    rw [e1, e2, intervalIntegral.integral_const, smul_eq_mul, mul_one, sub_zero, psi,
      ite_eq_left h1, fp_rec hy h1.le]
  · have e : ∫ t in (0 : ℝ)..1, psi k (y / t) = ∫ t in (0 : ℝ)..1, (1 : ℝ) := by
      refine intervalIntegral.integral_congr_ae (Filter.Eventually.of_forall fun t ht => ?_)
      rw [Set.uIoc_of_le zero_le_one] at ht
      simp only [psi]; rw [ite_eq_right (not_lt.2 ((one_le_div ht.1).2 (ht.2.trans h1)))]
    rw [e, intervalIntegral.integral_const, smul_eq_mul, mul_one, sub_zero, psi, ite_eq_right (not_lt.2 h1)]

/-- evfac(): the law of a product of k independent uniforms on (0, 1): with u uniform
on the cube [0, 1]^k (Lebesgue measure), P(∏ u_i ≤ y) = F_k(y) for 0 < y < 1 and 1
for y ≥ 1, F_k(y) = y ∑_{s<k} (−log y)^s / s!. -/
theorem vol_cube (k : ℕ) : ∀ y : ℝ, 0 < y → volume (cube k y) = ENNReal.ofReal (psi k y) := by
  induction k with
  | zero =>
    intro y hy
    rcases lt_or_ge y 1 with h | h
    · have e : cube 0 y = ∅ := by ext u; simp [cube]; linarith
      rw [e, psi, ite_eq_left h]; simp [fp]
    · have e : cube 0 y = Set.univ.pi fun _ : Fin 0 => Set.Icc (0 : ℝ) 1 := by
        ext u; simp [cube, h]
      rw [e, volume_pi_pi, psi, ite_eq_right (not_lt.2 h)]; simp
  | succ k ih =>
    intro y hy
    have hb : ∀ z, 0 < z → 0 ≤ psi k z ∧ psi k z ≤ 1 := by
      intro z hz
      have h1 := cube_le_one k z
      rw [ih z hz] at h1
      refine ⟨?_, ENNReal.ofReal_le_one.1 h1⟩
      unfold psi; split_ifs with h
      · exact fp_nonneg hz h.le
      · norm_num
    rw [cube_split, Measure.prod_apply (cubT_meas k y)]
    have hae : (fun t => volume (Prod.mk t ⁻¹' cubT k y)) =ᵐ[volume]
        (Set.Ioc (0 : ℝ) 1).indicator (fun t => ENNReal.ofReal (psi k (y / t))) := by
      filter_upwards [Measure.ae_ne volume (0 : ℝ)] with t ht0
      by_cases ht : t ∈ Set.Ioc (0 : ℝ) 1
      · rw [Set.indicator_of_mem ht, slice_in ht, ih _ (div_pos hy ht.1)]
      · have : t ∉ Set.Icc (0 : ℝ) 1 := fun h => ht ⟨lt_of_le_of_ne h.1 (Ne.symm ht0), h.2⟩
        rw [Set.indicator_of_notMem ht, slice_out this, measure_empty]
    rw [lintegral_congr_ae hae, lintegral_indicator measurableSet_Ioc,
      ← ofReal_integral_eq_lintegral_ofReal (psi_int hy hb), psi_step hy hb]
    filter_upwards [ae_restrict_mem measurableSet_Ioc] with t ht
    exact (hb _ (div_pos hy ht.1)).1

end Crimlab.Tpm
