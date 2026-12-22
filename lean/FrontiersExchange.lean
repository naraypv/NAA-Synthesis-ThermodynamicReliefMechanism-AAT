-- Author: Narayanan Puthillathu
import Lean

namespace Frontiers

structure BilateralExchange where
  gluM : Rat
  gluC : Rat
  aspC : Rat
  kmAspM : Rat
  kmAspC : Rat
  kmGluM : Rat
  kmGluC : Rat
  keff : Rat
  vf : Rat
  calcium : Rat

structure BilateralExchange.Admissible (p : BilateralExchange) : Prop where
  gluM_nonneg : 0 ≤ p.gluM
  gluC_nonneg : 0 ≤ p.gluC
  aspC_nonneg : 0 ≤ p.aspC
  kmAspM_pos : 0 < p.kmAspM
  kmAspC_pos : 0 < p.kmAspC
  kmGluM_pos : 0 < p.kmGluM
  kmGluC_pos : 0 < p.kmGluC
  keff_pos : 0 < p.keff
  vf_pos : 0 < p.vf

def BilateralExchange.reverseCapacity (p : BilateralExchange) : Rat :=
  p.vf * p.kmAspC * p.kmGluM / (p.keff * p.kmAspM * p.kmGluC)

def BilateralExchange.denominator (p : BilateralExchange) (aspM : Rat) : Rat :=
  (1 + aspM / p.kmAspM + p.gluM / p.kmGluM) *
  (1 + p.gluC / p.kmGluC + p.aspC / p.kmAspC)

def BilateralExchange.rate (p : BilateralExchange) (aspM : Rat) : Rat :=
  p.calcium * (p.vf * aspM * p.gluC / (p.kmAspM * p.kmGluC)
    - p.reverseCapacity * p.aspC * p.gluM / (p.kmAspC * p.kmGluM)) /
      p.denominator aspM

private theorem positive_divisor {a b : Rat} (ha : 0 ≤ a) (hb : 0 < b) :
    0 ≤ a / b := by
  rw [Rat.div_def]
  have hinv := Rat.inv_pos.mpr hb
  exact Rat.mul_nonneg ha (by grind)

theorem bilateral_denominator_positive {p : BilateralExchange} (h : p.Admissible)
    {aspM : Rat} (ha : 0 ≤ aspM) : 0 < p.denominator aspM := by
  have hm := positive_divisor ha h.kmAspM_pos
  have hgm := positive_divisor h.gluM_nonneg h.kmGluM_pos
  have hgc := positive_divisor h.gluC_nonneg h.kmGluC_pos
  have hc := positive_divisor h.aspC_nonneg h.kmAspC_pos
  unfold BilateralExchange.denominator
  exact Rat.mul_pos (by grind) (by grind)

theorem bilateral_rate_factorization {p : BilateralExchange} (h : p.Admissible) (aspM : Rat) :
    p.rate aspM =
      ((p.calcium * p.vf / (p.keff * p.kmAspM * p.kmGluC)) / p.denominator aspM) *
        (p.keff * aspM * p.gluC - p.aspC * p.gluM) := by
  have hf := Rat.mul_pos h.kmAspM_pos h.kmGluC_pos
  have hr := Rat.mul_pos h.kmAspC_pos h.kmGluM_pos
  have he := Rat.mul_pos (Rat.mul_pos h.keff_pos h.kmAspM_pos) h.kmGluC_pos
  unfold BilateralExchange.rate BilateralExchange.reverseCapacity
  grind

private theorem bilateral_positive_scale {p : BilateralExchange} (h : p.Admissible)
    {aspM : Rat} (ha : 0 ≤ aspM) (hc : 0 < p.calcium) :
    0 < (p.calcium * p.vf / (p.keff * p.kmAspM * p.kmGluC)) / p.denominator aspM := by
  rw [Rat.div_def _ (p.denominator aspM), Rat.div_def (p.calcium * p.vf)]
  exact Rat.mul_pos (Rat.mul_pos (Rat.mul_pos hc h.vf_pos)
    (Rat.inv_pos.mpr (Rat.mul_pos (Rat.mul_pos h.keff_pos h.kmAspM_pos) h.kmGluC_pos)))
    (Rat.inv_pos.mpr (bilateral_denominator_positive h ha))

theorem bilateral_forward_iff {p : BilateralExchange} (h : p.Admissible)
    {aspM : Rat} (ha : 0 ≤ aspM) (hc : 0 < p.calcium) :
    0 < p.rate aspM ↔ p.aspC * p.gluM < p.keff * aspM * p.gluC := by
  rw [bilateral_rate_factorization h, Rat.mul_pos_iff_of_pos_left (bilateral_positive_scale h ha hc)]
  grind

theorem bilateral_reverse_iff {p : BilateralExchange} (h : p.Admissible)
    {aspM : Rat} (ha : 0 ≤ aspM) (hc : 0 < p.calcium) :
    p.rate aspM < 0 ↔ p.keff * aspM * p.gluC < p.aspC * p.gluM := by
  rw [bilateral_rate_factorization h, Rat.mul_neg_iff_of_pos_left (bilateral_positive_scale h ha hc)]
  grind

theorem bilateral_zero_at_equilibrium {p : BilateralExchange} (h : p.Admissible)
    {aspM : Rat} (equilibrium : p.keff * aspM * p.gluC = p.aspC * p.gluM) :
    p.rate aspM = 0 := by
  rw [bilateral_rate_factorization h, equilibrium]
  grind

theorem bilateral_equilibrium_iff_zero {p : BilateralExchange} (h : p.Admissible)
    {aspM : Rat} (ha : 0 ≤ aspM) (hc : 0 < p.calcium) :
    p.rate aspM = 0 ↔ p.keff * aspM * p.gluC = p.aspC * p.gluM := by
  have f := bilateral_forward_iff h ha hc
  have r := bilateral_reverse_iff h ha hc
  grind

theorem bilateral_disabled_when_calcium_zero {p : BilateralExchange} (aspM : Rat)
    (h : p.calcium = 0) : p.rate aspM = 0 := by
  unfold BilateralExchange.rate
  rw [h]
  simp [Rat.div_def]

theorem bilateral_asp_zero_face {p : BilateralExchange} (h : p.Admissible) (hc : 0 < p.calcium)
    {aat : Rat} (haat : 0 ≤ aat) : 0 ≤ aat - p.rate 0 := by
  have hRate := bilateral_forward_iff h (show (0 : Rat) ≤ 0 by decide) hc
  have hprod := Rat.mul_nonneg h.aspC_nonneg h.gluM_nonneg
  grind

-- A forward turnover removes matrix Asp⁻ and adds matrix Glu⁻ and H⁺.
-- The external stoichiometry is the paired opposite change.
theorem bilateral_charge_transfer {R : Type} [Lean.Grind.CommRing R] (j : R) :
    (-1) * (-j) + (-1) * j + j = j ∧
    (-1) * j + (-1) * (-j) - j = -j ∧
    ((-1) * (-j) + (-1) * j + j) + ((-1) * j + (-1) * (-j) - j) = 0 := by
  constructor
  · grind
  · constructor <;> grind

theorem bilateral_solute_amount_conservation {R : Type} [Lean.Grind.CommRing R] (j : R) :
    (-j) + j = 0 ∧ j + (-j) = 0 ∧ j + (-j) = 0 := by
  constructor
  · grind
  · constructor <;> grind

-- voltageFactor stands for exp(-F Δψ / RT). This identity substitutes the
-- inverse voltage factor and proton activities into the reaction quotient.
theorem bilateral_electrochemical_ratio
    {aspM aspC gluM gluC protonM protonC voltageFactor : Rat}
    (hm : 0 < protonM) (hc : 0 < protonC) (hv : 0 < voltageFactor)
    (ha : 0 < aspM) (hg : 0 < gluC) :
    (((aspC * gluM * protonM) / (aspM * gluC * protonC)) / voltageFactor =
      (aspC * gluM) / (aspM * gluC * (voltageFactor * protonC / protonM))) ∧
    0 < aspM * gluC * (voltageFactor * protonC / protonM) := by
  constructor
  · simp only [Rat.div_def, Rat.inv_mul_rev]
    grind
  · rw [Rat.div_def]
    exact Rat.mul_pos (Rat.mul_pos ha hg)
      (Rat.mul_pos (Rat.mul_pos hv hc) (Rat.inv_pos.mpr hm))

#print axioms bilateral_denominator_positive
#print axioms bilateral_rate_factorization
#print axioms bilateral_forward_iff
#print axioms bilateral_reverse_iff
#print axioms bilateral_zero_at_equilibrium
#print axioms bilateral_equilibrium_iff_zero
#print axioms bilateral_disabled_when_calcium_zero
#print axioms bilateral_asp_zero_face
#print axioms bilateral_charge_transfer
#print axioms bilateral_solute_amount_conservation
#print axioms bilateral_electrochemical_ratio

end Frontiers
