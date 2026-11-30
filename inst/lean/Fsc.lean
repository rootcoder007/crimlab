/-
  crimlab: inst/lean/Fsc.lean

  Forensic statistics: cjpost(), detcrv(), frstat(), rndtst(alt = "abs"),
  snpkin(), as coded.

    * cjpost(): the posterior mean is wt m0 + (1 − wt) x / n with the
      reported wt, for the beta-binomial (cj_binom) and gamma-Poisson
      (cj_pois) families, and wt lies in [0, 1] (cj_wt).
    * detcrv(): the miss count #{same ≤ t} rises and the false-alarm count
      #{diff > t} falls with t (cnt_le_mono, cnt_gt_anti); the equal-error
      rate is the linear crossing of pmiss − pfa (eer_cross, eer_mem).
    * frstat(): pex rising and pid falling and positive make the ratio
      pex / pid rising (ratio_mono).
    * rndtst(alt = "abs"): under a sign-flip symmetry of the assignment
      set, the abs count equals min(m, 2 min(greater, less)) (abs_two).
    * snpkin(): King's estimate is symmetric, unchanged by 0 ↔ 2, and 1/2
      for two identical rows with a heterozygous SNP (king_symm,
      king_flip, king_self); the weighted estimate is unchanged by 0 ↔ 2
      (wg_flip).

    * pwr2s(two-sided z): power is even in δ (pw_symm) and α at δ = 0
      (pw_alpha).

  Not proved here: the ROCCH hull and the bound EER ≤ 1/2, the power
  monotonicity of pwr2s() in n1, n2, the normal forms of frstat().
-/
import Mathlib
import Base

set_option linter.style.longLine false
set_option linter.style.header false

noncomputable section

open Finset

namespace Crimlab.Fsc

/-- cjpost(fam = "binom"): (a + x) / (a + b + n) = wt a / (a + b) + (1 − wt) x / n
with wt = (a + b) / (a + b + n), for n > 0; not the interval ends. -/
theorem cj_binom (a b x n : ℝ) (ha : 0 < a + b) (hn : 0 < n) :
    (a + x) / (a + b + n) = (a + b) / (a + b + n) * (a / (a + b))
      + (1 - (a + b) / (a + b + n)) * (x / n) := by
  field_simp; ring

/-- cjpost(fam = "pois"): (a + x) / (b + n) = wt a / b + (1 − wt) x / n with
wt = b / (b + n), for b, n > 0; not the interval ends. -/
theorem cj_pois (a b x n : ℝ) (hb : 0 < b) (hn : 0 < n) :
    (a + x) / (b + n) = b / (b + n) * (a / b) + (1 - b / (b + n)) * (x / n) := by
  field_simp; ring

/-- cjpost(): the shrinkage weight c / (c + n), c > 0, n ≥ 0, is in (0, 1],
so the posterior mean lies between the prior mean and x / n
(Base.convex_between); not the posterior variance. -/
theorem cj_wt (c n : ℝ) (hc : 0 < c) (hn : 0 ≤ n) :
    0 < c / (c + n) ∧ c / (c + n) ≤ 1 := by
  refine ⟨by positivity, ?_⟩
  rw [div_le_one (by linarith)]; linarith

/-- detcrv(): the count #{same ≤ t} behind pmiss does not decrease in the
threshold t; not the hull. -/
theorem cnt_le_mono {n : ℕ} (s : Fin n → ℝ) :
    Monotone fun t => (univ.filter fun i => s i ≤ t).card := by
  intro t u h; apply card_le_card; intro i; simp only [mem_filter, mem_univ, true_and]
  intro hi; linarith

/-- detcrv(): the count #{diff > t} behind pfa = 1 − #{diff ≤ t} / nd does not
increase in t; not the hull. -/
theorem cnt_gt_anti {n : ℕ} (s : Fin n → ℝ) :
    Antitone fun t => (univ.filter fun i => t < s i).card := by
  intro t u h; apply card_le_card; intro i; simp only [mem_filter, mem_univ, true_and]
  intro hi; linarith

/-- detcrv() .deteer: with d = pmiss − pfa positive at hull point k − 1 and
negative at k, l = d0 / (d0 − d1) is in (0, 1) and the interpolated pmiss
equals the interpolated pfa, the reported EER; not EER ≤ 1/2. -/
theorem eer_cross (x0 x1 d0 d1 : ℝ) (h0 : 0 < d0) (h1 : d1 < 0) :
    0 < d0 / (d0 - d1) ∧ d0 / (d0 - d1) < 1 ∧
      (x0 + d0) + d0 / (d0 - d1) * ((x1 + d1) - (x0 + d0)) = x0 + d0 / (d0 - d1) * (x1 - x0) := by
  have hp : 0 < d0 - d1 := by linarith
  refine ⟨div_pos h0 hp, (div_lt_one hp).2 (by linarith), ?_⟩
  field_simp; ring

/-- detcrv(): the reported EER x0 + l (x1 − x0), l in [0, 1], lies between the
two hull false-alarm rates; not the hull itself. -/
theorem eer_mem (x0 x1 l : ℝ) (h0 : 0 ≤ l) (h1 : l ≤ 1) :
    min x0 x1 ≤ x0 + l * (x1 - x0) ∧ x0 + l * (x1 - x0) ≤ max x0 x1 := by
  have := Base.convex_between l x1 x0 h0 h1
  constructor <;> linarith [this.1, this.2]

/-- frstat(): a rising, non-negative pex over a falling, positive pid gives a
rising likelihood ratio (empirical or normal); not pid = 0 (ratio Inf). -/
theorem ratio_mono (f g : ℝ → ℝ) (hf : Monotone f) (hf0 : ∀ x, 0 ≤ f x)
    (hg : Antitone g) (hg0 : ∀ x, 0 < g x) : Monotone fun x => f x / g x := by
  intro x y h
  exact div_le_div₀ (hf0 y) (hf h) (hg0 y) (hg h)

/-- pwr2s(alt = "two.sided", test = "z"): power(δ) = F(δ/se − z) + F(−δ/se − z) is
the same at δ and −δ; not monotonicity in n1, n2 (general fact, not formalised). -/
theorem pw_symm (F : ℝ → ℝ) (d se z : ℝ) :
    F (-d / se - z) + F (-(-d) / se - z) = F (d / se - z) + F (-d / se - z) := by
  rw [neg_neg, add_comm]

/-- pwr2s(two-sided z): with a symmetric distribution function, F(−x) = 1 − F(x),
and the critical value F(z) = 1 − α/2, the power at δ = 0 is α; F = pnorm is
assumed, not built. -/
theorem pw_alpha (F : ℝ → ℝ) (hF : ∀ x, F (-x) = 1 - F x) (z α se : ℝ)
    (hz : F z = 1 - α / 2) : F (0 / se - z) + F (-0 / se - z) = α := by
  simp only [zero_div, neg_zero, zero_sub, hF, hz]; ring

section rnd
variable {N : ℕ} (a : Fin N → ℝ) (e : Equiv.Perm (Fin N)) (he : ∀ i, a (e i) = -a i)
include he

/-- rndtst(): under a sign flip e of the assignments, #{T ≤ −c} = #{T ≥ c}. -/
lemma flip_card (c : ℝ) :
    (univ.filter fun i => a i ≤ -c).card = (univ.filter fun i => c ≤ a i).card := by
  refine card_bij (fun i _ => e.symm i) (fun i hi => ?_) (fun i _ j _ h => e.symm.injective h)
    (fun j hj => ⟨e j, ?_, by simp⟩)
  · simp only [mem_filter, mem_univ, true_and] at hi ⊢
    have := he (e.symm i); rw [Equiv.apply_symm_apply] at this; linarith
  · simp only [mem_filter, mem_univ, true_and] at hj ⊢; rw [he]; linarith

lemma abs_card (c : ℝ) (hc : 0 < c) :
    (univ.filter fun i => c ≤ |a i|).card = 2 * (univ.filter fun i => c ≤ a i).card := by
  have hs : (univ.filter fun i => c ≤ |a i|) =
      (univ.filter fun i => c ≤ a i) ∪ (univ.filter fun i => a i ≤ -c) := by
    ext i; simp only [mem_filter, mem_univ, true_and, mem_union, le_abs']; tauto
  rw [hs, card_union_of_disjoint, flip_card a e he]; · ring
  rw [disjoint_filter]; intro i _ h1 h2; linarith

/-- rndtst(alt = "abs", complete enumeration, cc = 0): if the assignment law
of T is symmetric about 0 (a sign-flip bijection e), T0 ≠ 0 and the
tolerance tol < |T0|, the abs count #{|T| ≥ |T0| − tol} equals
min(m, 2 min(#{T ≥ T0 − tol}, #{T ≤ T0 + tol})), the two-sided count; not
the drawn (cc = 1) case. -/
theorem abs_two (t0 tol : ℝ) (ht : t0 ≠ 0) (h1 : tol < |t0|) :
    (univ.filter fun i => |t0| - tol ≤ |a i|).card =
      min N (2 * min (univ.filter fun i => t0 - tol ≤ a i).card
        (univ.filter fun i => a i ≤ t0 + tol).card) := by
  have hN : (univ.filter fun i => |t0| - tol ≤ |a i|).card ≤ N := by
    simpa using card_filter_le univ (fun i => |t0| - tol ≤ |a i|)
  rw [abs_card a e he _ (by linarith)] at hN ⊢
  rcases ht.lt_or_gt with hn | hp
  · rw [abs_of_neg hn] at hN ⊢
    have hL : (univ.filter fun i => a i ≤ t0 + tol).card =
        (univ.filter fun i => -t0 - tol ≤ a i).card := by
      rw [← flip_card a e he]; congr 1; ext i
      simp only [mem_filter, mem_univ, true_and]; constructor <;> intro h <;> linarith
    have hG : (univ.filter fun i => -t0 - tol ≤ a i).card ≤ (univ.filter fun i => t0 - tol ≤ a i).card := by
      apply card_le_card; intro i; simp only [mem_filter, mem_univ, true_and]; intro h; linarith
    rw [hL, min_eq_right hG, min_eq_right hN]
  · rw [abs_of_pos hp] at hN ⊢
    have hL : (univ.filter fun i => t0 - tol ≤ a i).card ≤ (univ.filter fun i => a i ≤ t0 + tol).card := by
      rw [← flip_card a e he]; apply card_le_card; intro i; simp only [mem_filter, mem_univ, true_and]
      intro h; linarith
    rw [min_eq_left hL, min_eq_right hN]

end rnd

section kin
variable {m : ℕ}

/-- Indicator dose helpers of snpkin() "king": z = g − 1 in {−1, 0, 1}, a = 1 if observed. -/
def hz (z a : Fin m → ℝ) (s : Fin m) : ℝ := if z s = 0 then a s else 0
def pz (z a : Fin m → ℝ) (s : Fin m) : ℝ := if z s = 1 then a s else 0
def qz (z a : Fin m → ℝ) (s : Fin m) : ℝ := if z s = -1 then a s else 0

/-- snpkin(method = "king") for rows i, j, as .snpkg codes it. -/
def king (zi ai zj aj : Fin m → ℝ) : ℝ :=
  let nhh := ∑ s, hz zi ai s * hz zj aj s
  let nop := ∑ s, (pz zi ai s * qz zj aj s + qz zi ai s * pz zj aj s)
  let ni := ∑ s, hz zi ai s * aj s
  let nj := ∑ s, ai s * hz zj aj s
  (nhh - 2 * nop) / (2 * min ni nj) + 1 / 2 - (ni + nj) / (4 * min ni nj)

/-- snpkin("king"): the estimate for (i, j) equals that for (j, i); not the
missing-data counts nsnp. -/
theorem king_symm (zi ai zj aj : Fin m → ℝ) : king zi ai zj aj = king zj aj zi ai := by
  have hA : ∑ s, hz zj aj s * hz zi ai s = ∑ s, hz zi ai s * hz zj aj s :=
    sum_congr rfl fun s _ => mul_comm _ _
  have hB : ∑ s, (pz zj aj s * qz zi ai s + qz zj aj s * pz zi ai s) =
      ∑ s, (pz zi ai s * qz zj aj s + qz zi ai s * pz zj aj s) :=
    sum_congr rfl fun s _ => by ring
  have hC : ∑ s, hz zj aj s * ai s = ∑ s, ai s * hz zj aj s := sum_congr rfl fun s _ => mul_comm _ _
  have hD : ∑ s, aj s * hz zi ai s = ∑ s, hz zi ai s * aj s := sum_congr rfl fun s _ => mul_comm _ _
  unfold king; simp only
  rw [hA, hB, hC, hD, min_comm]; ring

/-- snpkin("king"): relabelling the alleles (dose g ↦ 2 − g, z ↦ −z) leaves
the estimate unchanged; not the weighted method (see wg_flip). -/
theorem king_flip (zi ai zj aj : Fin m → ℝ) :
    king (-zi) ai (-zj) aj = king zi ai zj aj := by
  have h1 : ∀ z a : Fin m → ℝ, hz (-z) a = hz z a := by
    intro z a; funext s; simp [hz, neg_eq_zero]
  have h2 : ∀ z a : Fin m → ℝ, pz (-z) a = qz z a := by
    intro z a; funext s; simp only [pz, qz, Pi.neg_apply, neg_eq_iff_eq_neg]
  have h3 : ∀ z a : Fin m → ℝ, qz (-z) a = pz z a := by
    intro z a; funext s; simp only [pz, qz, Pi.neg_apply, neg_inj]
  have hB : ∑ s, (qz zi ai s * pz zj aj s + pz zi ai s * qz zj aj s) =
      ∑ s, (pz zi ai s * qz zj aj s + qz zi ai s * pz zj aj s) :=
    sum_congr rfl fun s _ => by ring
  unfold king; simp only [h1, h2, h3]; rw [hB]

/-- snpkin("king"): two identical rows (same doses, same observed SNPs, a in
{0, 1}) with at least one observed heterozygous SNP get 1/2; not related
pairs. -/
theorem king_self (z a : Fin m → ℝ) (ha : ∀ s, a s = 0 ∨ a s = 1)
    (hh : ∑ s, hz z a s ≠ 0) : king z a z a = 1 / 2 := by
  have e1 : ∀ s, hz z a s * hz z a s = hz z a s := by
    intro s; unfold hz; split_ifs <;> rcases ha s with h | h <;> simp [h]
  have e2 : ∀ s, hz z a s * a s = hz z a s := by
    intro s; unfold hz; split_ifs <;> rcases ha s with h | h <;> simp [h]
  have e3 : ∀ s, pz z a s * qz z a s + qz z a s * pz z a s = 0 := by
    intro s; by_cases h1 : z s = 1
    · norm_num [pz, qz, h1]
    · simp only [pz, h1, ite_false]; ring
  unfold king; simp only [e1, e2, e3, sum_const_zero, mul_comm (a _) (hz z a _), min_self]
  field_simp; ring

end kin

section wg
variable {n m : ℕ}

/-- snpkin("wg") .snpwg: the matching probability of SNP s from the column
counts M = ∑ a, S = ∑ z, S2 = ∑ z². -/
def mbar (z a : Fin n → Fin m → ℝ) (s : Fin m) : ℝ :=
  let M := ∑ k, a k s
  (1 + ((∑ k, z k s) ^ 2 - ∑ k, z k s ^ 2) / (M * (M - 1))) / 2

/-- snpkin("wg"): the estimate for (i, j) over the kept SNPs K. -/
def wg (z a : Fin n → Fin m → ℝ) (K : Finset (Fin m)) (i j : Fin n) : ℝ :=
  (∑ s ∈ K, ((a i s * a j s + z i s * z j s) / 2 - a i s * mbar z a s * a j s)) /
    ∑ s ∈ K, a i s * (1 - mbar z a s) * a j s

/-- snpkin("wg"): relabelling the alleles (z ↦ −z) leaves every matching
probability, hence the kept-SNP filter (mb < 1, M ≥ 2), and every estimate
unchanged; the estimate is symmetric in (i, j); not its sampling law. -/
theorem wg_flip (z a : Fin n → Fin m → ℝ) (K : Finset (Fin m)) (i j : Fin n) :
    mbar (-z) a = mbar z a ∧ wg (-z) a K i j = wg z a K i j ∧ wg z a K i j = wg z a K j i := by
  have hm : mbar (-z) a = mbar z a := by
    funext s; simp only [mbar, Pi.neg_apply, sum_neg_distrib, neg_sq]
  refine ⟨hm, ?_, ?_⟩
  · simp only [wg, hm, Pi.neg_apply, neg_mul_neg]
  · unfold wg; congr 1 <;> apply sum_congr rfl <;> intro s _ <;> ring

end wg
end Crimlab.Fsc
