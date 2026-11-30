/-
  crimlab: inst/lean/Voi.lean

  Voice and image functions of the book packages: mfccx(), cepnm(),
  thrbin(), cclab(), as coded.

    * mfccx(): the mel scale 2595 log10(1 + f/700) rises strictly in f ≥ 0
      (mel_mono) and imel inverts it (mel_inv); the delta slope
      ∑ i (c_{t+i} − c_{t−i}) / ∑ 2i² of a linear track α t + β is α away
      from the ends (delta_lin); with J = 2 the first orthonormal DCT-II
      coefficient is (E_1 − E_2)/√2 (dct2).
    * cepnm(win = 0): CMS columns sum to 0 (Base.centred_sum); CMVN output
      has mean 0 and mean square 1 (cmvn_unit); warping ranks are unchanged
      by a strictly increasing transform (warp_inv) and are i for distinct
      values (warp_rank).
    * thrbin(): with w1 + w2 = 1 and μ = w1 μ1 + w2 μ2, the between-class
      variance w1(μ1 − μ)² + w2(μ2 − μ)² is Otsu's w1 w2 (μ1 − μ2)² (otsu);
      total = within + between is Base.parallel_axis per class.
    * cclab(): solidity area/hull lies in (0, 1] when 0 < area ≤ hull (solid).

  Not proved here: Parseval for spgrm() and the phase-only surface of
  phcorr() (DFT facts), orthogonality of the general J × J DCT, the PLDA
  likelihood ratio, cldfr() and ivtrn() matrix identities.
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Voi

/-- mfccx() mel(): 2595 log10(1 + f/700) rises strictly on f ≥ 0. -/
theorem mel_mono : StrictMonoOn (fun f : ℝ => 2595 * Real.logb 10 (1 + f / 700)) (Set.Ici 0) := by
  intro x hx y _ hxy
  simp only [Set.mem_Ici] at hx
  have : 1 + x / 700 < 1 + y / 700 := by linarith
  have := Real.logb_lt_logb (by norm_num : (1 : ℝ) < 10) (by positivity) this
  simp only; linarith

/-- mfccx() imel(): 700 (10^(m/2595) − 1) inverts mel on f > −700. -/
theorem mel_inv (f : ℝ) (hf : -700 < f) :
    700 * ((10 : ℝ) ^ ((2595 * Real.logb 10 (1 + f / 700)) / 2595) - 1) = f := by
  have h : 0 < 1 + f / 700 := by linarith
  rw [mul_div_cancel_left₀ _ (by norm_num), Real.rpow_logb (by norm_num) (by norm_num) h]; ring

/-- mfccx() delta: for c_t = α t + β and t ± i inside the frames, the
regression slope ∑_{i=1..k} i (c_{t+i} − c_{t−i}) / ∑ 2i² is α (k ≥ 1); not
the clamped ends. -/
theorem delta_lin (α β t : ℝ) (k : ℕ) (hk : 1 ≤ k) :
    (∑ i ∈ range k, ((i : ℝ) + 1) * ((α * (t + (i + 1)) + β) - (α * (t - (i + 1)) + β))) /
      ∑ i ∈ range k, 2 * ((i : ℝ) + 1) ^ 2 = α := by
  have hpos : 0 < ∑ i ∈ range k, 2 * ((i : ℝ) + 1) ^ 2 :=
    sum_pos (fun i _ => by positivity) (nonempty_range_iff.mpr (by omega))
  rw [div_eq_iff hpos.ne', mul_sum]
  apply sum_congr rfl; intro i _; ring

/-- mfccx(), J = 2: the r = 1 row √(2/J) cos(π r (j − 1/2)/J) gives
(E_1 − E_2)/√2; not the general orthogonality. -/
theorem dct2 (E1 E2 : ℝ) :
    Real.sqrt (2 / 2) * (Real.cos (Real.pi * 1 * (1 - 1 / 2) / 2) * E1 +
      Real.cos (Real.pi * 1 * (2 - 1 / 2) / 2) * E2) = (E1 - E2) / Real.sqrt 2 := by
  have h1 : Real.pi * 1 * (1 - 1 / 2) / 2 = Real.pi / 4 := by ring
  have h2 : Real.pi * 1 * (2 - 1 / 2) / 2 = Real.pi - Real.pi / 4 := by ring
  rw [h1, h2, Real.cos_pi_sub, Real.cos_pi_div_four, div_self (by norm_num : (2 : ℝ) ≠ 0),
    Real.sqrt_one, one_mul]
  have hs : Real.sqrt 2 ≠ 0 := by positivity
  field_simp
  rw [Real.sq_sqrt (by norm_num)]; ring

/-- cepnm(mthd = "cmvn", win = 0): with m the column mean and v = ∑ (x − m)²/n > 0,
z = (x − m)/√v has sum 0 and mean square 1 (divisor n); not the sliding
window. -/
theorem cmvn_unit {n : ℕ} (hn : 0 < n) (x : Fin n → ℝ)
    (hv : 0 < (∑ i, (x i - (∑ j, x j) / n) ^ 2) / n) :
    ∑ i, (x i - (∑ j, x j) / n) / Real.sqrt ((∑ i, (x i - (∑ j, x j) / n) ^ 2) / n) = 0 ∧
      (∑ i, ((x i - (∑ j, x j) / n) / Real.sqrt ((∑ i, (x i - (∑ j, x j) / n) ^ 2) / n)) ^ 2) / n = 1 := by
  set v := (∑ i, (x i - (∑ j, x j) / n) ^ 2) / n
  constructor
  · rw [← sum_div, Base.centred_sum hn, zero_div]
  · simp only [div_pow, Real.sq_sqrt hv.le, ← sum_div]
    have hn' : (n : ℝ) ≠ 0 := by positivity
    have : ∑ i, (x i - (∑ j, x j) / n) ^ 2 = v * n := by simp only [v]; rw [div_mul_cancel₀ _ hn']
    rw [this]; field_simp

/-- cepnm(mthd = "warp"): the counts below = #{s : a_s < a_t} and
eq = #{s : a_s = a_t} behind the rank are unchanged by a strictly increasing
transform g of the input; not the window. -/
theorem warp_inv {n : ℕ} (a : Fin n → ℝ) (g : ℝ → ℝ) (hg : StrictMono g) (t : Fin n) :
    (univ.filter fun s => g (a s) < g (a t)).card = (univ.filter fun s => a s < a t).card ∧
      (univ.filter fun s => g (a s) = g (a t)).card = (univ.filter fun s => a s = a t).card := by
  constructor <;> congr 1 <;> ext s <;> simp only [mem_filter, mem_univ, true_and]
  · exact hg.lt_iff_lt
  · exact hg.injective.eq_iff

/-- cepnm(mthd = "warp"): for distinct values eq = 1, so r = below + (eq + 1)/2
= below + 1, the rank i, and the output is qnorm((i − 1/2)/n). -/
theorem warp_rank {n : ℕ} (a : Fin n → ℝ) (ha : Function.Injective a) (t : Fin n) :
    (univ.filter fun s => a s = a t).card = 1 := by
  rw [card_eq_one]; refine ⟨t, ?_⟩
  ext s; simp only [mem_filter, mem_univ, true_and, mem_singleton]
  exact ⟨fun h => ha h, fun h => h ▸ rfl⟩

/-- thrbin() Otsu: for class shares w1 + w2 = 1 and μ = w1 μ1 + w2 μ2, the
between-class variance is w1 w2 (μ1 − μ2)²; not the threshold search. -/
theorem otsu (w1 m1 m2 : ℝ) :
    w1 * (m1 - (w1 * m1 + (1 - w1) * m2)) ^ 2 + (1 - w1) * (m2 - (w1 * m1 + (1 - w1) * m2)) ^ 2 =
      w1 * (1 - w1) * (m1 - m2) ^ 2 := by ring

/-- cclab(): solidity area/hull is in (0, 1] when 0 < area ≤ hull (1 when they
are equal, e.g. a filled axis-aligned rectangle); not the hull algorithm. -/
theorem solid (area hull : ℝ) (h0 : 0 < area) (h1 : area ≤ hull) :
    0 < area / hull ∧ area / hull ≤ 1 :=
  ⟨div_pos h0 (h0.trans_le h1), (div_le_one (h0.trans_le h1)).2 h1⟩

end Crimlab.Voi
