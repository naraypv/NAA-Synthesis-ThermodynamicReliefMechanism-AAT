-- Author: Narayanan Puthillathu
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Algebra.Order.BigOperators.Group.Finset

open Set
open scoped BigOperators

namespace Frontiers.Acetyl

private theorem exp_scale_deriv (k t : ℝ) :
    HasDerivAt (fun u : ℝ ↦ Real.exp (u / k)) (Real.exp (t / k) / k) t := by
  simpa [div_eq_mul_inv] using ((hasDerivAt_id t).mul_const k⁻¹).exp

/-- Bound on the remaining unlabeled fraction for a serial two-compartment
step-input tracer, with both compartments measured in proportion to amount. -/
theorem step_unlabeled_le_exponential (a b T : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hT : 0 ≤ T) (x y : ℝ → ℝ) (x0 : x 0 = 1) (y0 : y 0 = 1)
    (x_nonneg : ∀ t ∈ Icc 0 T, 0 ≤ x t)
    (hx : ∀ t ∈ Icc 0 T, HasDerivAt x (-(x t) / a) t)
    (hy : ∀ t ∈ Icc 0 T, HasDerivAt y ((x t - y t) / b) t)
    (t : ℝ) (ht : t ∈ Icc 0 T) :
    (a * x t + b * y t) / (a + b) ≤ Real.exp (-t / (a + b)) := by
  let gap := fun u : ℝ ↦ Real.exp (u / b) * (y u - x u)
  have gapDeriv (u : ℝ) (hu : u ∈ Icc 0 T) :
      HasDerivAt gap (Real.exp (u / b) * (x u / a)) u := by
    convert (exp_scale_deriv b u).mul ((hy u hu).sub (hx u hu)) using 1
    simp only [Pi.sub_apply]
    ring
  have gapMono : MonotoneOn gap (Icc 0 T) :=
    monotoneOn_of_deriv_nonneg (convex_Icc _ _)
      (fun u hu ↦ (gapDeriv u hu).continuousAt.continuousWithinAt)
      (fun u hu ↦ (gapDeriv u (interior_subset hu)).differentiableAt.differentiableWithinAt)
      (fun u hu ↦ by
        rw [(gapDeriv u (interior_subset hu)).deriv]
        exact mul_nonneg (Real.exp_pos _).le (div_nonneg (x_nonneg u (interior_subset hu)) ha.le))
  have gapOrder (u : ℝ) (hu : u ∈ Icc 0 T) : x u ≤ y u := by
    have h := gapMono (show (0 : ℝ) ∈ Icc 0 T from ⟨le_rfl,hT⟩) hu hu.1
    have h0 : gap 0 = 0 := by simp [gap, x0, y0]
    rw [h0] at h
    exact sub_nonneg.mp (nonneg_of_mul_nonneg_right h (Real.exp_pos _))
  let remaining := fun u : ℝ ↦ (a * x u + b * y u) / (a + b)
  let scaled := fun u : ℝ ↦ Real.exp (u / (a + b)) * remaining u
  have remainingDeriv (u : ℝ) (hu : u ∈ Icc 0 T) :
      HasDerivAt remaining (-(y u) / (a + b)) u := by
    convert (((hx u hu).const_mul a).add ((hy u hu).const_mul b)).div_const (a+b) using 1
    field_simp [ha.ne', hb.ne', (add_pos ha hb).ne']
    ring
  have scaledDeriv (u : ℝ) (hu : u ∈ Icc 0 T) :
      HasDerivAt scaled (Real.exp (u / (a + b)) * (remaining u - y u) / (a + b)) u := by
    convert (exp_scale_deriv (a+b) u).mul (remainingDeriv u hu) using 1
    ring
  have scaleAnti : AntitoneOn scaled (Icc 0 T) :=
    antitoneOn_of_deriv_nonpos (convex_Icc _ _)
      (fun u hu ↦ (scaledDeriv u hu).continuousAt.continuousWithinAt)
      (fun u hu ↦ (scaledDeriv u (interior_subset hu)).differentiableAt.differentiableWithinAt)
      (fun u hu ↦ by
        rw [(scaledDeriv u (interior_subset hu)).deriv]
        apply div_nonpos_of_nonpos_of_nonneg _ (add_pos ha hb).le
        apply mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le
        apply sub_nonpos.mpr
        apply (div_le_iff₀ (add_pos ha hb)).2
        have h := mul_le_mul_of_nonneg_left (gapOrder u (interior_subset hu)) ha.le
        linarith)
  have h := scaleAnti (show (0 : ℝ) ∈ Icc 0 T from ⟨le_rfl,hT⟩) ht ht.1
  have h0 : scaled 0 = 1 := by simp [scaled, remaining, x0, y0, (add_pos ha hb).ne']
  rw [h0] at h
  rw [neg_div, Real.exp_neg]
  rw [← one_div]
  exact (le_div_iff₀ (Real.exp_pos _)).2 (by simpa [scaled, remaining, mul_comm] using h)

#print axioms step_unlabeled_le_exponential
/-- A time constant above the residence time gives a strictly larger squared
residual at every positive sample of a curve satisfying the pointwise bound. -/
theorem squared_residual_lt_of_residence_lt (T τ t d : ℝ)
    (hT : 0 < T) (hτ : T < τ) (ht : 0 < t)
    (hd : d ≤ Real.exp (-t / T)) :
    (Real.exp (-t / T) - d) ^ 2 < (Real.exp (-t / τ) - d) ^ 2 := by
  have expOrder : Real.exp (-t / T) < Real.exp (-t / τ) := by
    apply Real.exp_lt_exp.mpr
    apply (div_lt_div_iff₀ hT (hT.trans hτ)).2
    exact mul_lt_mul_of_neg_left hτ (neg_neg_of_pos ht)
  exact (sq_lt_sq₀ (sub_nonneg.mpr hd) (sub_nonneg.mpr (hd.trans expOrder.le))).2
    (sub_lt_sub_right expOrder d)

#print axioms squared_residual_lt_of_residence_lt

/-- A larger fitted time constant strictly increases the weighted objective
when weights are nonnegative and at least one positive time has positive weight. -/
theorem weighted_residual_lt_of_residence_lt {ι : Type*} (samples : Finset ι)
    (T τ : ℝ) (hT : 0 < T) (hτ : T < τ) (time weight deficit : ι → ℝ)
    (ht : ∀ i ∈ samples, 0 ≤ time i) (hw : ∀ i ∈ samples, 0 ≤ weight i)
    (hd : ∀ i ∈ samples, deficit i ≤ Real.exp (-(time i) / T))
    (positive : ∃ i ∈ samples, 0 < time i ∧ 0 < weight i) :
    (∑ i ∈ samples, weight i * (Real.exp (-(time i) / T) - deficit i) ^ 2) <
    (∑ i ∈ samples, weight i * (Real.exp (-(time i) / τ) - deficit i) ^ 2) := by
  apply Finset.sum_lt_sum
  · intro i hi
    rcases (ht i hi).eq_or_lt with hzero | hpos
    · simp [← hzero]
    · exact mul_le_mul_of_nonneg_left
        (squared_residual_lt_of_residence_lt T τ _ _ hT hτ hpos (hd i hi)).le (hw i hi)
  · obtain ⟨i, hi, hpos, hweight⟩ := positive
    exact ⟨i, hi, mul_lt_mul_of_pos_left
      (squared_residual_lt_of_residence_lt T τ _ _ hT hτ hpos (hd i hi)) hweight⟩

/-- The central acetyl pool/rate residence time is below the reported band. -/
theorem central_residence_below_reported_band : (8 : ℝ) / (7 / 10) < 12 := by
  norm_num

#print axioms weighted_residual_lt_of_residence_lt
#print axioms central_residence_below_reported_band

private theorem matrix_deficit_nonnegative (a T : ℝ) (hT : 0 ≤ T)
    (x : ℝ → ℝ) (x0 : x 0 = 1)
    (hx : ∀ t ∈ Icc 0 T, HasDerivAt x (-(x t) / a) t) (t : ℝ) (ht : t ∈ Icc 0 T) :
    0 ≤ x t := by
  let f := fun u : ℝ ↦ Real.exp (u / a) * x u
  have df (u : ℝ) (hu : u ∈ Icc 0 T) : HasDerivAt f 0 u := by
    convert (exp_scale_deriv a u).mul (hx u hu) using 1
    ring
  have mf : MonotoneOn f (Icc 0 T) :=
    monotoneOn_of_deriv_nonneg (convex_Icc _ _)
      (fun u hu ↦ (df u hu).continuousAt.continuousWithinAt)
      (fun u hu ↦ (df u (interior_subset hu)).differentiableAt.differentiableWithinAt)
      (fun u hu ↦ by rw [(df u (interior_subset hu)).deriv])
  have h := mf (show (0 : ℝ) ∈ Icc 0 T from ⟨le_rfl,hT⟩) ht ht.1
  have f0 : f 0 = 1 := by simp [f,x0]
  rw [f0] at h
  exact nonneg_of_mul_nonneg_right (zero_le_one.trans h) (Real.exp_pos _)

/-- The native two-pool tracer written in amount coordinates, with a constant
unit-enrichment precursor and steady unlabelled production `P`. -/
theorem native_amount_step_deficit_bound (a b P T : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hP : 0 < P) (hT : 0 ≤ T)
    (M E : ℝ → ℝ) (m0 : M 0 = 0) (e0 : E 0 = 0)
    (hm : ∀ t ∈ Icc 0 T, HasDerivAt M (P - M t / a) t)
    (he : ∀ t ∈ Icc 0 T, HasDerivAt E (M t / a - E t / b) t)
    (t : ℝ) (ht : t ∈ Icc 0 T) :
    1 - (M t + E t) / (P * (a + b)) ≤ Real.exp (-t / (a + b)) := by
  let x := fun u ↦ 1 - M u / (P * a)
  let y := fun u ↦ 1 - E u / (P * b)
  have x0 : x 0 = 1 := by simp [x,m0]
  have y0 : y 0 = 1 := by simp [y,e0]
  have hx (u : ℝ) (hu : u ∈ Icc 0 T) : HasDerivAt x (-(x u) / a) u := by
    convert ((hm u hu).div_const (P*a)).const_sub 1 using 1
    dsimp [x]
    field_simp [ha.ne', hP.ne']
  have hy (u : ℝ) (hu : u ∈ Icc 0 T) : HasDerivAt y ((x u - y u) / b) u := by
    convert ((he u hu).div_const (P*b)).const_sub 1 using 1
    dsimp [x,y]
    field_simp [ha.ne', hb.ne', hP.ne']
    ring
  have h := step_unlabeled_le_exponential a b T ha hb hT x y x0 y0
    (matrix_deficit_nonnegative a T hT x x0 hx) hx hy t ht
  convert h using 1
  dsimp [x,y]
  field_simp [ha.ne', hb.ne', hP.ne', (add_pos ha hb).ne']
  ring

#print axioms native_amount_step_deficit_bound

end Frontiers.Acetyl
