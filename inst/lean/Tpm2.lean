/-
  crimlab: inst/lean/Tpm2.lean

  evfac() (R/evfac.R, .eftpm()): the null law of the truncated product
  W = ∏_{p_i ≤ τ} p_i of K independent p-values uniform on (0, 1), proved
  from the model itself (u uniform on the cube [0, 1]^K, Lebesgue measure),
  without assuming the conditioning step of Tpm.lean.

    * tr τ u: the factor a p-value contributes, u if u ≤ τ and 1 otherwise;
      tset K τ y: the event W ≤ y in the cube.
    * gk K τ y = ∑_{j=0}^K C(K, j) τ^j (1 − τ)^(K−j) P(τ^j ∏_{i<j} U_i ≤ y),
      the binomial mixture over the number j of p-values at or below τ.
    * vol_tset: volume (tset K τ y) = gk K τ y for 0 < τ ≤ 1 and y > 0, by
      induction on K: Fubini over the first coordinate t (tset_split), the
      slices t ∈ (0, τ] (W = t W', tslice_lo) and t ∈ (τ, 1] (W = W',
      tslice_hi); the change of variables t = τ s and Tpm.psi_step give
      ∫_0^τ P(τ^j ∏_{i<j} U_i ≤ y/t) dt = τ P(τ^(j+1) ∏_{i≤j} U_i ≤ y)
      (int_term), and Pascal's rule recombines the terms (pascal).
    * tpm_law: for 0 < τ ≤ 1 and 0 < w < 1, P(W ≤ w) = tot K τ w, the sum the
      code accumulates (Tpm.tot); tot_mem: that sum lies in [0, 1], so the
      code's min(1, ·) never changes it.
-/
import Tpm

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset Real MeasureTheory Crimlab.Tpm

namespace Crimlab.Tpm2

/-- The factor a p-value u contributes to the truncated product: u if u ≤ τ, else 1. -/
def tr (τ u : ℝ) : ℝ := if u ≤ τ then u else 1

/-- The event W ≤ y, W = ∏_{u_i ≤ τ} u_i, for u in the unit cube [0, 1]^K. -/
def tset (K : ℕ) (τ y : ℝ) : Set (Fin K → ℝ) :=
  {u | (∀ i, u i ∈ Set.Icc (0 : ℝ) 1) ∧ ∏ i, tr τ (u i) ≤ y}

/-- The same event for (t, v) ∈ ℝ × ℝ^K with u = (t, v). -/
def tsT (K : ℕ) (τ y : ℝ) : Set (ℝ × (Fin K → ℝ)) :=
  {p | p.1 ∈ Set.Icc (0 : ℝ) 1 ∧ (∀ i, p.2 i ∈ Set.Icc (0 : ℝ) 1) ∧ tr τ p.1 * ∏ i, tr τ (p.2 i) ≤ y}

/-- The truncation factor is a measurable function of the p-value. -/
lemma tr_meas (τ : ℝ) : Measurable (tr τ) :=
  Measurable.ite (p := {u : ℝ | u ≤ τ}) (measurableSet_le measurable_id measurable_const)
    measurable_id measurable_const

/-- The event of tsT is measurable. -/
lemma tsT_meas (K : ℕ) (τ y : ℝ) : MeasurableSet (tsT K τ y) := by
  have h1 : MeasurableSet {p : ℝ × (Fin K → ℝ) | p.1 ∈ Set.Icc (0 : ℝ) 1} :=
    measurableSet_Icc.preimage measurable_fst
  have h2 : MeasurableSet {p : ℝ × (Fin K → ℝ) | ∀ i, p.2 i ∈ Set.Icc (0 : ℝ) 1} := by
    rw [Set.ofPred_forall]
    exact MeasurableSet.iInter fun i => measurableSet_Icc.preimage ((measurable_pi_apply i).comp measurable_snd)
  have hf : Measurable fun p : ℝ × (Fin K → ℝ) => tr τ p.1 * ∏ i, tr τ (p.2 i) :=
    ((tr_meas τ).comp measurable_fst).mul
      (Finset.measurable_prod _ fun i _ => (tr_meas τ).comp ((measurable_pi_apply i).comp measurable_snd))
  exact h1.inter (h2.inter (measurableSet_le hf measurable_const))

/-- Fubini's split of the cube [0, 1]^(K+1) into the first coordinate and the rest. -/
lemma tset_split (K : ℕ) (τ y : ℝ) :
    volume (tset (K + 1) τ y) = (volume.prod volume) (tsT K τ y) := by
  have hm := MeasureTheory.measurePreserving_piFinSuccAbove (fun _ : Fin (K + 1) => (volume : Measure ℝ)) 0
  have he : tset (K + 1) τ y = (MeasurableEquiv.piFinSuccAbove (fun _ => ℝ) 0) ⁻¹' tsT K τ y := by
    ext u
    simp [tset, tsT, MeasurableEquiv.piFinSuccAbove_apply, Fin.prod_univ_succ, Fin.forall_fin_succ, Fin.tail, and_assoc]
  rw [he]
  exact hm.measure_preimage (tsT_meas K τ y).nullMeasurableSet

/-- A first p-value t ∈ (0, τ] enters the product: the slice is the event W' ≤ y/t. -/
lemma tslice_lo {K : ℕ} {τ y t : ℝ} (hτ1 : τ ≤ 1) (ht : t ∈ Set.Ioc (0 : ℝ) τ) :
    Prod.mk t ⁻¹' tsT K τ y = tset K τ (y / t) := by
  have h : tr τ t = t := ite_eq_left ht.2
  ext v
  simp only [tsT, tset, Set.mem_preimage, Set.mem_ofPred_eq]
  rw [h, le_div_iff₀ ht.1, mul_comm (∏ i, tr τ (v i)) t]
  exact ⟨fun h => ⟨h.2.1, h.2.2⟩, fun h => ⟨⟨ht.1.le, ht.2.trans hτ1⟩, h.1, h.2⟩⟩

/-- A first p-value t ∈ (τ, 1] is left out of the product: the slice is W' ≤ y. -/
lemma tslice_hi {K : ℕ} {τ y t : ℝ} (hτ : 0 < τ) (ht : t ∈ Set.Ioc τ 1) :
    Prod.mk t ⁻¹' tsT K τ y = tset K τ y := by
  have h : tr τ t = 1 := ite_eq_right (not_le.2 ht.1)
  ext v
  simp only [tsT, tset, Set.mem_preimage, Set.mem_ofPred_eq]
  rw [h, one_mul]
  exact ⟨fun h => ⟨h.2.1, h.2.2⟩, fun h => ⟨⟨hτ.le.trans ht.1.le, ht.2⟩, h.1, h.2⟩⟩

/-- Outside [0, 1] the slice is empty. -/
lemma tslice_out {K : ℕ} {τ y t : ℝ} (ht : t ∉ Set.Icc (0 : ℝ) 1) :
    Prod.mk t ⁻¹' tsT K τ y = ∅ := by
  ext v; simp only [tsT, Set.mem_preimage, Set.mem_ofPred_eq, Set.mem_empty_iff_false, iff_false]
  exact fun h => ht h.1

/-- The event lies in the unit cube, so it has volume at most 1. -/
lemma tset_le_one (K : ℕ) (τ y : ℝ) : volume (tset K τ y) ≤ 1 := by
  calc volume (tset K τ y) ≤ volume (Set.univ.pi fun _ : Fin K => Set.Icc (0 : ℝ) 1) :=
        measure_mono fun u hu i _ => hu.1 i
    _ = 1 := by rw [volume_pi_pi]; simp [Real.volume_Icc]

/-- 0 ≤ P(∏_{i<k} U_i ≤ z) ≤ 1 for z > 0 (from Tpm.vol_cube). -/
lemma psi_bd (k : ℕ) {z : ℝ} (hz : 0 < z) : 0 ≤ psi k z ∧ psi k z ≤ 1 := by
  have h1 := cube_le_one k z
  rw [vol_cube k z hz] at h1
  refine ⟨?_, ENNReal.ofReal_le_one.1 h1⟩
  unfold psi; split_ifs with h
  · exact fp_nonneg hz h.le
  · norm_num

/-- The binomial mixture: gk K τ y = ∑_{j=0}^K C(K, j) τ^j (1 − τ)^(K−j) P(∏_{i<j} U_i ≤ y/τ^j),
the probability that the truncated product of K uniforms is at most y. -/
def gk (K : ℕ) (τ y : ℝ) : ℝ :=
  ∑ j ∈ range (K + 1), (K.choose j : ℝ) * τ ^ j * (1 - τ) ^ (K - j) * psi j (y / τ ^ j)

lemma gk_nonneg {K : ℕ} {τ y : ℝ} (hτ : 0 < τ) (hτ1 : τ ≤ 1) (hy : 0 < y) : 0 ≤ gk K τ y :=
  sum_nonneg fun j _ => mul_nonneg (mul_nonneg (mul_nonneg (by positivity) (pow_pos hτ j).le)
    (pow_nonneg (by linarith) _)) (psi_bd j (div_pos hy (pow_pos hτ j))).1

/-- t ↦ P(τ^j ∏_{i<j} U_i ≤ y/t) is integrable on (0, τ] (bounded and measurable). -/
lemma term_int_on (j : ℕ) {τ y : ℝ} (hτ : 0 < τ) (hy : 0 < y) :
    IntegrableOn (fun t => psi j (y / t / τ ^ j)) (Set.Ioc 0 τ) := by
  refine Measure.integrableOn_of_bounded (M := 1) (by simp [Real.volume_Ioc])
    ((psi_meas j).comp ((measurable_const.div measurable_id).div_const _)).aestronglyMeasurable ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioc] with t ht
  have := psi_bd j (div_pos (div_pos hy ht.1) (pow_pos hτ j))
  rw [Real.norm_eq_abs, abs_le]; constructor <;> linarith [this.1, this.2]

/-- The change of variables t = τ s: ∫_0^τ P(τ^j ∏_{i<j} U_i ≤ y/t) dt = τ P(τ^(j+1) ∏_{i≤j} U_i ≤ y). -/
lemma int_term (j : ℕ) {τ y : ℝ} (hτ : 0 < τ) (hy : 0 < y) :
    ∫ t in Set.Ioc 0 τ, psi j (y / t / τ ^ j) = τ * psi (j + 1) (y / τ ^ (j + 1)) := by
  rw [← intervalIntegral.integral_of_le hτ.le]
  have hc := intervalIntegral.integral_comp_mul_left (fun t => psi j (y / t / τ ^ j)) hτ.ne' (a := 0) (b := 1)
  simp only [mul_zero, mul_one, smul_eq_mul] at hc
  have e : ∫ t in (0 : ℝ)..τ, psi j (y / t / τ ^ j) = τ * ∫ s in (0 : ℝ)..1, psi j (y / (τ * s) / τ ^ j) := by
    rw [hc, ← mul_assoc, mul_inv_cancel₀ hτ.ne', one_mul]
  rw [e]
  congr 1
  have e2 : (fun s => psi j (y / (τ * s) / τ ^ j)) = fun s => psi j (y / τ ^ (j + 1) / s) := by
    ext s; congr 1; rw [pow_succ]; ring
  rw [e2, intervalIntegral.integral_of_le zero_le_one,
    psi_step (div_pos hy (pow_pos hτ _)) fun z hz => psi_bd j hz]

/-- t ↦ gk K τ (y/t) is measurable. -/
lemma gk_meas (K : ℕ) (τ y : ℝ) : Measurable fun t => gk K τ (y / t) := by
  unfold gk
  exact Finset.measurable_sum _ fun j _ =>
    ((psi_meas j).comp ((measurable_const.div measurable_id).div_const _)).const_mul _

/-- t ↦ gk K τ (y/t) is integrable on (0, τ]. -/
lemma gk_int (K : ℕ) {τ y : ℝ} (hτ : 0 < τ) (hy : 0 < y) :
    IntegrableOn (fun t => gk K τ (y / t)) (Set.Ioc 0 τ) := by
  unfold gk
  exact integrable_finsetSum _ fun j _ => (term_int_on j hτ hy).const_mul _

/-- ∫_0^τ gk K τ (y/t) dt term by term. -/
lemma gk_integral (K : ℕ) {τ y : ℝ} (hτ : 0 < τ) (hy : 0 < y) :
    ∫ t in Set.Ioc 0 τ, gk K τ (y / t) =
      ∑ j ∈ range (K + 1), (K.choose j : ℝ) * τ ^ j * (1 - τ) ^ (K - j) * (τ * psi (j + 1) (y / τ ^ (j + 1))) := by
  unfold gk
  rw [integral_finsetSum _ fun j _ => (term_int_on j hτ hy).const_mul _]
  exact sum_congr rfl fun j _ => by rw [integral_const_mul, int_term j hτ hy]

/-- Pascal's rule in the form the recursion needs: for any x and sequence a,
∑_{j ≤ K+1} C(K+1, j) x^(K+1−j) a_j = ∑_{j ≤ K} C(K, j) x^(K−j) a_(j+1) + x ∑_{j ≤ K} C(K, j) x^(K−j) a_j. -/
lemma pascal (x : ℝ) (a : ℕ → ℝ) (K : ℕ) :
    ∑ j ∈ range (K + 2), ((K + 1).choose j : ℝ) * x ^ (K + 1 - j) * a j =
      ∑ j ∈ range (K + 1), (K.choose j : ℝ) * x ^ (K - j) * a (j + 1) +
        x * ∑ j ∈ range (K + 1), (K.choose j : ℝ) * x ^ (K - j) * a j := by
  rw [sum_range_succ' _ (K + 1)]
  have h1 : ∀ j ∈ range (K + 1), ((K + 1).choose (j + 1) : ℝ) * x ^ (K + 1 - (j + 1)) * a (j + 1) =
      (K.choose j : ℝ) * x ^ (K - j) * a (j + 1) + (K.choose (j + 1) : ℝ) * x ^ (K - j) * a (j + 1) := by
    intro j _
    rw [Nat.choose_succ_succ', Nat.cast_add, Nat.add_sub_add_right]; ring
  rw [sum_congr rfl h1, sum_add_distrib, mul_sum, sum_range_succ' (fun j => x * ((K.choose j : ℝ) * x ^ (K - j) * a j))]
  rw [sum_range_succ (fun j => (K.choose (j + 1) : ℝ) * x ^ (K - j) * a (j + 1)), Nat.choose_succ_self]
  have h2 : ∀ j ∈ range K, (K.choose (j + 1) : ℝ) * x ^ (K - j) * a (j + 1) =
      x * ((K.choose (j + 1) : ℝ) * x ^ (K - (j + 1)) * a (j + 1)) := by
    intro j hj
    rw [mem_range] at hj
    rw [show K - j = K - (j + 1) + 1 by omega, pow_succ]; ring
  rw [sum_congr rfl h2]
  simp only [Nat.choose_zero_right, Nat.cast_one, Nat.cast_zero, zero_mul, add_zero, Nat.sub_zero, one_mul]
  rw [pow_succ]; ring

/-- One step of the recursion: gk (K+1) τ y = ∫_0^τ gk K τ (y/t) dt + (1 − τ) gk K τ y. -/
lemma gk_succ (K : ℕ) {τ y : ℝ} (hτ : 0 < τ) (hy : 0 < y) :
    gk (K + 1) τ y = (∫ t in Set.Ioc 0 τ, gk K τ (y / t)) + (1 - τ) * gk K τ y := by
  rw [gk_integral K hτ hy]
  set a : ℕ → ℝ := fun j => τ ^ j * psi j (y / τ ^ j)
  have l : gk (K + 1) τ y = ∑ j ∈ range (K + 2), ((K + 1).choose j : ℝ) * (1 - τ) ^ (K + 1 - j) * a j := by
    unfold gk; exact sum_congr rfl fun j _ => by simp only [a]; ring
  have r1 : ∑ j ∈ range (K + 1), (K.choose j : ℝ) * τ ^ j * (1 - τ) ^ (K - j) * (τ * psi (j + 1) (y / τ ^ (j + 1))) =
      ∑ j ∈ range (K + 1), (K.choose j : ℝ) * (1 - τ) ^ (K - j) * a (j + 1) :=
    sum_congr rfl fun j _ => by simp only [a]; rw [pow_succ]; ring
  have r2 : gk K τ y = ∑ j ∈ range (K + 1), (K.choose j : ℝ) * (1 - τ) ^ (K - j) * a j := by
    unfold gk; exact sum_congr rfl fun j _ => by simp only [a]; ring
  rw [l, r1, r2, pascal]

/-- evfac(): the law of the truncated product of K independent uniforms. For u uniform on
[0, 1]^K (Lebesgue measure), 0 < τ ≤ 1 and y > 0, P(∏_{u_i ≤ τ} u_i ≤ y) = gk K τ y. -/
theorem vol_tset {τ : ℝ} (hτ : 0 < τ) (hτ1 : τ ≤ 1) (K : ℕ) :
    ∀ y : ℝ, 0 < y → volume (tset K τ y) = ENNReal.ofReal (gk K τ y) := by
  induction K with
  | zero =>
    intro y hy
    have hg : gk 0 τ y = psi 0 y := by simp [gk]
    rw [hg]
    rcases lt_or_ge y 1 with h | h
    · have e : tset 0 τ y = ∅ := by ext u; simp [tset]; linarith
      rw [e, psi, ite_eq_left h]; simp [fp]
    · have e : tset 0 τ y = Set.univ.pi fun _ : Fin 0 => Set.Icc (0 : ℝ) 1 := by
        ext u; simp [tset, h]
      rw [e, volume_pi_pi, psi, ite_eq_right (not_lt.2 h)]; simp
  | succ K ih =>
    intro y hy
    have hb : ∀ z, 0 < z → 0 ≤ gk K τ z ∧ gk K τ z ≤ 1 := by
      intro z hz
      have h1 := tset_le_one K τ z
      rw [ih z hz] at h1
      exact ⟨gk_nonneg hτ hτ1 hz, ENNReal.ofReal_le_one.1 h1⟩
    rw [tset_split, Measure.prod_apply (tsT_meas K τ y)]
    have hae : (fun t => volume (Prod.mk t ⁻¹' tsT K τ y)) =ᵐ[volume]
        fun t => (Set.Ioc (0 : ℝ) τ).indicator (fun t => ENNReal.ofReal (gk K τ (y / t))) t +
          (Set.Ioc τ 1).indicator (fun _ => ENNReal.ofReal (gk K τ y)) t := by
      filter_upwards [Measure.ae_ne volume (0 : ℝ)] with t ht0
      by_cases h1 : t ∈ Set.Ioc (0 : ℝ) τ
      · have h2 : t ∉ Set.Ioc τ 1 := fun h => absurd h1.2 (not_le.2 h.1)
        rw [Set.indicator_of_mem h1, Set.indicator_of_notMem h2, add_zero, tslice_lo hτ1 h1,
          ih _ (div_pos hy h1.1)]
      · by_cases h2 : t ∈ Set.Ioc τ 1
        · rw [Set.indicator_of_notMem h1, Set.indicator_of_mem h2, zero_add, tslice_hi hτ h2, ih y hy]
        · have h3 : t ∉ Set.Icc (0 : ℝ) 1 := fun h => by
            rcases lt_or_ge τ t with h4 | h4
            · exact h2 ⟨h4, h.2⟩
            · exact h1 ⟨lt_of_le_of_ne h.1 (Ne.symm ht0), h4⟩
          rw [Set.indicator_of_notMem h1, Set.indicator_of_notMem h2, add_zero, tslice_out h3,
            measure_empty]
    have hI : 0 ≤ ∫ t in Set.Ioc 0 τ, gk K τ (y / t) :=
      setIntegral_nonneg measurableSet_Ioc fun t ht => (hb _ (div_pos hy ht.1)).1
    have hmeas : Measurable ((Set.Ioc (0 : ℝ) τ).indicator fun t => ENNReal.ofReal (gk K τ (y / t))) :=
      (ENNReal.measurable_ofReal.comp (gk_meas K τ y)).indicator measurableSet_Ioc
    rw [lintegral_congr_ae hae, lintegral_add_left hmeas,
      lintegral_indicator measurableSet_Ioc, lintegral_indicator measurableSet_Ioc, setLIntegral_const,
      Real.volume_Ioc, ← ofReal_integral_eq_lintegral_ofReal (gk_int K hτ hy)
        (by filter_upwards [ae_restrict_mem measurableSet_Ioc] with t ht; exact (hb _ (div_pos hy ht.1)).1),
      ← ENNReal.ofReal_mul (hb y hy).1, ← ENNReal.ofReal_add hI (mul_nonneg (hb y hy).1 (by linarith)),
      gk_succ K hτ hy, mul_comm (gk K τ y)]

/-- P(∏_{i<j} U_i ≤ z) written with ≤ 1 (Tpm.phi) or < 1 (Tpm.psi) agree for j ≥ 1: at z = 1
both are 1. -/
lemma phi_eq_psi {j : ℕ} (hj : 1 ≤ j) (z : ℝ) : phi j z = psi j z := by
  unfold phi psi
  rcases lt_trichotomy z 1 with h | rfl | h
  · rw [ite_eq_left h.le, ite_eq_left h]
  · obtain ⟨m, rfl⟩ : ∃ m, j = m + 1 := ⟨j - 1, by omega⟩
    rw [ite_eq_left le_rfl, ite_eq_right (lt_irrefl 1), fp, sum_range_succ']
    simp
  · rw [ite_eq_right (not_le.2 h), ite_eq_right (not_lt.2 h.le)]

/-- The binomial mixture equals the code's sum for 0 < w < 1: the j = 0 term (no p-value at
or below τ, W = 1 > w) is 0, and the other terms agree (Tpm.tot_law). -/
lemma gk_eq_tot {τ w : ℝ} (hτ : 0 < τ) (hw : 0 < w) (hw1 : w < 1) (K : ℕ) :
    gk K τ w = tot K τ w := by
  rw [tot_law hτ hw K]
  unfold gk
  have hs := sum_subset (s₁ := Icc 1 K) (s₂ := range (K + 1))
    (f := fun j => (K.choose j : ℝ) * τ ^ j * (1 - τ) ^ (K - j) * psi j (w / τ ^ j))
    (fun j hj => by rw [mem_Icc] at hj; rw [mem_range]; omega)
    (fun j hj hn => by
      have : j = 0 := by rw [mem_range] at hj; rw [mem_Icc] at hn; omega
      subst this
      simp [psi, hw1, fp])
  rw [← hs]
  exact sum_congr rfl fun j hj => by
    rw [mem_Icc] at hj
    rw [phi_eq_psi hj.1]

/-- evfac(), the null law of the truncated product P-value proved from the model: for K
independent p-values uniform on (0, 1) (u uniform on [0, 1]^K), truncation 0 < τ ≤ 1 and
0 < w < 1, P(∏_{u_i ≤ τ} u_i ≤ w) is exactly the sum .eftpm() accumulates (Tpm.tot). -/
theorem tpm_law {τ w : ℝ} (hτ : 0 < τ) (hτ1 : τ ≤ 1) (hw : 0 < w) (hw1 : w < 1) (K : ℕ) :
    volume (tset K τ w) = ENNReal.ofReal (tot K τ w) := by
  rw [vol_tset hτ hτ1 K w hw, gk_eq_tot hτ hw hw1 K]

/-- The code's sum is a probability: 0 ≤ tot K τ w ≤ 1, so .eftpm()'s min(1, ·) leaves it
unchanged. -/
theorem tot_mem {τ w : ℝ} (hτ : 0 < τ) (hτ1 : τ ≤ 1) (hw : 0 < w) (hw1 : w < 1) (K : ℕ) :
    0 ≤ tot K τ w ∧ tot K τ w ≤ 1 := by
  have h1 := tset_le_one K τ w
  rw [tpm_law hτ hτ1 hw hw1 K] at h1
  rw [← gk_eq_tot hτ hw hw1 K] at h1 ⊢
  exact ⟨gk_nonneg hτ hτ1 hw, ENNReal.ofReal_le_one.1 h1⟩

end Crimlab.Tpm2
