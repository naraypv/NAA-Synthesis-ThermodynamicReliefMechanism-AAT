-- Author: Narayanan Puthillathu
import Lean

namespace Frontiers

-- The balance identities are algebraic consequences of the displayed amount equations.
-- Relief lemmas use exact rationals and require a positive matched OFF flux.

def relief (off on : Rat) : Rat := 100 * (on - off) / off

theorem relief_positive_iff {off on : Rat} (off_pos : 0 < off) :
    0 < relief off on ↔ off < on := by
  unfold relief
  rw [Rat.lt_div_iff off_pos, Rat.zero_mul,
      Rat.mul_pos_iff_of_pos_left (by decide : (0 : Rat) < 100)]
  grind

theorem relief_strictly_increases {off on₁ on₂ : Rat}
    (off_pos : 0 < off) (on_lt : on₁ < on₂) :
    relief off on₁ < relief off on₂ := by
  have hinv : 0 < off⁻¹ := Rat.inv_pos.mpr off_pos
  have hsub : on₁ - off < on₂ - off := by grind
  have hscale : 100 * (on₁ - off) < 100 * (on₂ - off) :=
    Rat.mul_lt_mul_of_pos_left hsub (by decide)
  exact Rat.mul_lt_mul_of_pos_right hscale hinv

theorem relief_negative_iff {off on : Rat} (off_pos : 0 < off) :
    relief off on < 0 ↔ on < off := by
  unfold relief
  rw [Rat.div_lt_iff off_pos, Rat.zero_mul,
      Rat.mul_neg_iff_of_pos_left (by decide : (0 : Rat) < 100)]
  grind

theorem relief_zero_of_equal (off : Rat) : relief off off = 0 := by
  unfold relief
  grind

theorem relief_nonnegative_on_lower_bound {off on : Rat}
    (off_pos : 0 < off) (on_nonneg : 0 ≤ on) : -100 ≤ relief off on := by
  apply Rat.not_lt.mp
  intro h
  have h' := (Rat.div_lt_iff off_pos).mp h
  grind

section AmountBalances
variable {R : Type} [Lean.Grind.CommRing R]

theorem asp_paired_flux_allocation {aatOff aatOn naaOn exportOff exportOn : R}
    (off : 0 = aatOff - exportOff) (on : 0 = aatOn - naaOn - exportOn) :
    aatOn - aatOff = naaOn + (exportOn - exportOff) := by
  grind

theorem fixed_input_redistribution {input aatOff aatOn naaOn exportOff exportOn : R}
    (oaaOff : 0 = input - aatOff) (oaaOn : 0 = input - aatOn)
    (aspOff : 0 = aatOff - exportOff) (aspOn : 0 = aatOn - naaOn - exportOn) :
    aatOff = aatOn ∧ exportOff - exportOn = naaOn := by
  constructor <;> grind

theorem fixed_input_aat_change {supply aatOff aatOn mdhOff mdhOn csOff csOn : R}
    (off : 0 = supply + mdhOff - aatOff - csOff)
    (on : 0 = supply + mdhOn - aatOn - csOn) :
    aatOn - aatOff = (mdhOn - mdhOff) + (csOff - csOn) := by
  grind

theorem paired_c4_withdrawal {aatOff aatOn naaOn exportOff exportOn : R}
    (off : 0 = aatOff - exportOff) (on : 0 = aatOn - naaOn - exportOn) :
    4 * (aatOn - aatOff) = 4 * naaOn - 4 * (exportOff - exportOn) := by
  grind

theorem finite_oaa_carbon_ledger
    {aspRate akgRate naaRate oaaRate aat naa exportAsp akgRemoval naaRemoval supply mdh cs : R}
    (hAsp : aspRate = aat - naa - exportAsp)
    (hAkg : akgRate = aat - akgRemoval)
    (hNaa : naaRate = naa - naaRemoval)
    (hOaa : oaaRate = supply + mdh - aat - cs) :
    4 * aspRate + 5 * akgRate + 6 * naaRate + 4 * oaaRate =
      (5 * aat + 2 * naa + 4 * supply + 4 * mdh + 2 * cs) -
        (4 * exportAsp + 5 * akgRemoval + 6 * naaRemoval + 6 * cs) := by
  grind

theorem compartment_naa_transfer_cancels {matrixRate externalRate matrixNaa externalNaa transfer removal : R}
    (hMatrix : matrixRate = matrixNaa - transfer)
    (hExternal : externalRate = externalNaa + transfer - removal) :
    matrixRate + externalRate = matrixNaa + externalNaa - removal := by
  grind

theorem compartment_carbon_ledger
    {mAsp mAkg mNaa cAsp cAkg cNaa aat got1 naaMatrix naaExternal
      exportMatrix exportExternal removeAkg returnAkg transferNaa clearNaa : R}
    (hMAsp : mAsp = aat - naaMatrix - exportMatrix)
    (hMAkg : mAkg = aat - removeAkg + returnAkg)
    (hMNaa : mNaa = naaMatrix - transferNaa)
    (hCAsp : cAsp = exportMatrix + got1 - naaExternal - exportExternal)
    (hCAkg : cAkg = got1 - returnAkg)
    (hCNaa : cNaa = naaExternal + transferNaa - clearNaa) :
    4 * mAsp + 5 * mAkg + 6 * mNaa + 4 * cAsp + 5 * cAkg + 6 * cNaa =
      (9 * (aat + got1) + 2 * (naaMatrix + naaExternal)) -
        (4 * exportExternal + 5 * removeAkg + 6 * clearNaa) := by
  grind


end AmountBalances

-- Forward and reverse affinity products stand for Km_Glu·Km_OAA and Km_aKG·Km_Asp.
-- Substrate and product products stand for Glu·OAA and Asp·aKG.
theorem effective_aat_zero_at_equilibrium
    {R : Type} [Lean.Grind.Field R]
    {forward reverse forwardAffinity reverseAffinity keq substrate product : R}
    (hf : forwardAffinity ≠ 0) (hr : reverseAffinity ≠ 0) (hk : keq ≠ 0)
    (hReverse : reverse = forward * reverseAffinity / (keq * forwardAffinity))
    (hEquilibrium : product = keq * substrate) :
    forward * substrate / forwardAffinity - reverse * product / reverseAffinity = 0 := by
  rw [hReverse, hEquilibrium]
  grind

#print axioms relief_positive_iff
#print axioms relief_strictly_increases
#print axioms relief_negative_iff
#print axioms relief_zero_of_equal
#print axioms relief_nonnegative_on_lower_bound
#print axioms asp_paired_flux_allocation
#print axioms fixed_input_redistribution
#print axioms fixed_input_aat_change
#print axioms paired_c4_withdrawal
#print axioms finite_oaa_carbon_ledger
#print axioms compartment_naa_transfer_cancels
#print axioms compartment_carbon_ledger
#print axioms effective_aat_zero_at_equilibrium

end Frontiers
