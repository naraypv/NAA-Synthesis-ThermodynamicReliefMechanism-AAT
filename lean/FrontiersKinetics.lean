-- Author: Narayanan Puthillathu
import Lean

namespace Frontiers

-- The effective native three-pool model, with fixed boundary concentrations.
structure CoreKinetics where
  glu : Rat
  oaa : Rat
  acetylCoA : Rat
  coASH : Rat
  vf : Rat
  keq : Rat
  kmGlu : Rat
  kmOaa : Rat
  kmAspAat : Rat
  kmAkg : Rat
  vAspnat : Rat
  kmAspAspnat : Rat
  kmAcetylCoA : Rat
  ic50Naa : Rat
  ic50CoASH : Rat
  kExport : Rat
  kAkg : Rat
  kNaa : Rat

structure CoreKinetics.Admissible (p : CoreKinetics) : Prop where
  glu_nonneg : 0 ≤ p.glu
  oaa_nonneg : 0 ≤ p.oaa
  acetylCoA_nonneg : 0 ≤ p.acetylCoA
  coASH_nonneg : 0 ≤ p.coASH
  vf_pos : 0 < p.vf
  keq_pos : 0 < p.keq
  kmGlu_pos : 0 < p.kmGlu
  kmOaa_pos : 0 < p.kmOaa
  kmAspAat_pos : 0 < p.kmAspAat
  kmAkg_pos : 0 < p.kmAkg
  vAspnat_nonneg : 0 ≤ p.vAspnat
  kmAspAspnat_pos : 0 < p.kmAspAspnat
  kmAcetylCoA_pos : 0 < p.kmAcetylCoA
  ic50Naa_pos : 0 < p.ic50Naa
  ic50CoASH_pos : 0 < p.ic50CoASH

def CoreKinetics.reverseCapacity (p : CoreKinetics) : Rat :=
  p.vf * p.kmAkg * p.kmAspAat / (p.keq * p.kmGlu * p.kmOaa)

def CoreKinetics.aatDenominator (p : CoreKinetics) (asp akg : Rat) : Rat :=
  (1 + p.glu / p.kmGlu + asp / p.kmAspAat) *
    (1 + p.oaa / p.kmOaa + akg / p.kmAkg)

def CoreKinetics.aat (p : CoreKinetics) (asp akg : Rat) : Rat :=
  (p.vf * p.glu * p.oaa / (p.kmGlu * p.kmOaa) -
    p.reverseCapacity * asp * akg / (p.kmAkg * p.kmAspAat)) /
    p.aatDenominator asp akg

def CoreKinetics.aspnat (p : CoreKinetics) (asp naa : Rat) : Rat :=
  p.vAspnat * (asp / (p.kmAspAspnat + asp)) *
    (p.acetylCoA / (p.kmAcetylCoA + p.acetylCoA)) *
    (1 / (1 + naa / p.ic50Naa)) * (1 / (1 + p.coASH / p.ic50CoASH))

private theorem div_nonnegative {a b : Rat} (ha : 0 ≤ a) (hb : 0 < b) :
    0 ≤ a / b := by
  rw [Rat.div_def]
  have hinv : 0 ≤ b⁻¹ := by
    have := Rat.inv_pos.mpr hb
    grind
  exact Rat.mul_nonneg ha hinv

theorem core_aat_denominator_positive {p : CoreKinetics} (h : p.Admissible)
    {asp akg : Rat} (ha : 0 ≤ asp) (hk : 0 ≤ akg) :
    0 < p.aatDenominator asp akg := by
  unfold CoreKinetics.aatDenominator
  have hG := div_nonnegative h.glu_nonneg h.kmGlu_pos
  have hO := div_nonnegative h.oaa_nonneg h.kmOaa_pos
  have hA := div_nonnegative ha h.kmAspAat_pos
  have hK := div_nonnegative hk h.kmAkg_pos
  exact Rat.mul_pos (by grind) (by grind)

theorem core_aspnat_denominators_positive {p : CoreKinetics} (h : p.Admissible)
    {asp naa : Rat} (ha : 0 ≤ asp) (hn : 0 ≤ naa) :
    0 < p.kmAspAspnat + asp ∧ 0 < p.kmAcetylCoA + p.acetylCoA ∧
      0 < 1 + naa / p.ic50Naa ∧ 0 < 1 + p.coASH / p.ic50CoASH := by
  have hN := div_nonnegative hn h.ic50Naa_pos
  have hCoA := div_nonnegative h.coASH_nonneg h.ic50CoASH_pos
  have hAsp := h.kmAspAspnat_pos
  have hAc := h.kmAcetylCoA_pos
  have hBoundary := h.acetylCoA_nonneg
  grind

theorem core_aspnat_nonnegative {p : CoreKinetics} (h : p.Admissible)
    {asp naa : Rat} (ha : 0 ≤ asp) (hn : 0 ≤ naa) : 0 ≤ p.aspnat asp naa := by
  rcases core_aspnat_denominators_positive h ha hn with ⟨ha', hc', hn', hs'⟩
  unfold CoreKinetics.aspnat
  exact Rat.mul_nonneg
    (Rat.mul_nonneg
      (Rat.mul_nonneg (Rat.mul_nonneg h.vAspnat_nonneg (div_nonnegative ha ha'))
        (div_nonnegative h.acetylCoA_nonneg hc'))
      (div_nonnegative (by decide) hn'))
    (div_nonnegative (by decide) hs')

theorem core_aat_factorization {p : CoreKinetics} (h : p.Admissible) (asp akg : Rat) :
    p.aat asp akg =
      ((p.vf / (p.keq * p.kmGlu * p.kmOaa)) / p.aatDenominator asp akg) *
        (p.keq * p.glu * p.oaa - asp * akg) := by
  have hg := h.kmGlu_pos
  have ho := h.kmOaa_pos
  have ha := h.kmAspAat_pos
  have hk := h.kmAkg_pos
  have he := h.keq_pos
  have hfAff := Rat.mul_pos hg ho
  have hrAff := Rat.mul_pos hk ha
  have heqAff := Rat.mul_pos (Rat.mul_pos he hg) ho
  unfold CoreKinetics.aat CoreKinetics.reverseCapacity
  grind

private theorem core_aat_scale_positive {p : CoreKinetics} (h : p.Admissible)
    {asp akg : Rat} (ha : 0 ≤ asp) (hk : 0 ≤ akg) :
    0 < (p.vf / (p.keq * p.kmGlu * p.kmOaa)) / p.aatDenominator asp akg := by
  rw [Rat.div_def _ (p.aatDenominator asp akg), Rat.div_def p.vf]
  exact Rat.mul_pos (Rat.mul_pos h.vf_pos
    (Rat.inv_pos.mpr (Rat.mul_pos (Rat.mul_pos h.keq_pos h.kmGlu_pos) h.kmOaa_pos)))
    (Rat.inv_pos.mpr (core_aat_denominator_positive h ha hk))

theorem core_aat_forward_iff {p : CoreKinetics} (h : p.Admissible)
    {asp akg : Rat} (ha : 0 ≤ asp) (hk : 0 ≤ akg) :
    0 < p.aat asp akg ↔ asp * akg < p.keq * p.glu * p.oaa := by
  rw [core_aat_factorization h, Rat.mul_pos_iff_of_pos_left (core_aat_scale_positive h ha hk)]
  grind

theorem core_aat_reverse_iff {p : CoreKinetics} (h : p.Admissible)
    {asp akg : Rat} (ha : 0 ≤ asp) (hk : 0 ≤ akg) :
    p.aat asp akg < 0 ↔ p.keq * p.glu * p.oaa < asp * akg := by
  rw [core_aat_factorization h, Rat.mul_neg_iff_of_pos_left (core_aat_scale_positive h ha hk)]
  grind

-- Amount derivatives at the three faces. Multiplication by a positive inverse
-- volume preserves these signs for concentration derivatives.
theorem core_asp_face {p : CoreKinetics} (h : p.Admissible)
    {akg naa : Rat} (hk : 0 ≤ akg) :
    0 ≤ p.aat 0 akg - p.aspnat 0 naa - p.kExport * 0 := by
  have haat := (core_aat_reverse_iff h (show 0 ≤ (0 : Rat) by decide) hk)
  have hv := Rat.mul_nonneg (Rat.mul_nonneg (show 0 ≤ p.keq by have := h.keq_pos; grind)
    h.glu_nonneg) h.oaa_nonneg
  have hz : p.aspnat 0 naa = 0 := by
    simp [CoreKinetics.aspnat,Rat.div_def]
  grind

theorem core_akg_face {p : CoreKinetics} (h : p.Admissible)
    {asp : Rat} (ha : 0 ≤ asp) :
    0 ≤ p.aat asp 0 - p.kAkg * 0 := by
  have haat := (core_aat_reverse_iff h ha (show 0 ≤ (0 : Rat) by decide))
  have hv := Rat.mul_nonneg (Rat.mul_nonneg (show 0 ≤ p.keq by have := h.keq_pos; grind)
    h.glu_nonneg) h.oaa_nonneg
  grind

theorem core_naa_face {p : CoreKinetics} (h : p.Admissible)
    {asp : Rat} (ha : 0 ≤ asp) :
    0 ≤ p.aspnat asp 0 - p.kNaa * 0 := by
  have := core_aspnat_nonnegative h ha (show 0 ≤ (0 : Rat) by decide)
  grind


theorem core_aat_zero_iff {p : CoreKinetics} (h : p.Admissible)
    {asp akg : Rat} (ha : 0 ≤ asp) (hk : 0 ≤ akg) :
    p.aat asp akg = 0 ↔ asp * akg = p.keq * p.glu * p.oaa := by
  have hscale := core_aat_scale_positive h ha hk
  rw [core_aat_factorization h, Rat.mul_eq_zero]
  have hne : (p.vf / (p.keq * p.kmGlu * p.kmOaa)) / p.aatDenominator asp akg ≠ 0 := by
    intro hz
    rw [hz] at hscale
    exact (by decide : ¬ (0 : Rat) < 0) hscale
  rw [or_iff_right hne]
  grind

theorem nonnegative_concentration_rate {amountRate volume : Rat}
    (hrate : 0 ≤ amountRate) (hvol : 0 < volume) : 0 ≤ amountRate / volume :=
  div_nonnegative hrate hvol

def nativeReference : CoreKinetics where
  glu := 10
  oaa := 0.000160
  acetylCoA := 0.014
  coASH := 0.026
  vf := 1615
  keq := 6.6
  kmGlu := 8.9
  kmOaa := 0.050
  kmAspAat := 2.0
  kmAkg := 0.64
  vAspnat := 29.0
  kmAspAspnat := 0.580
  kmAcetylCoA := 0.058
  ic50Naa := 0.850
  ic50CoASH := 0.420
  kExport := 1.0
  kAkg := 2.0
  kNaa := 0.01

theorem native_reference_admissible : nativeReference.Admissible := by
  constructor <;> decide +kernel

#print axioms core_aat_denominator_positive
#print axioms core_aspnat_denominators_positive
#print axioms core_aspnat_nonnegative
#print axioms core_aat_factorization
#print axioms core_aat_forward_iff
#print axioms core_aat_reverse_iff
#print axioms core_aat_zero_iff
#print axioms core_asp_face
#print axioms core_akg_face
#print axioms core_naa_face
#print axioms nonnegative_concentration_rate
#print axioms native_reference_admissible

private theorem div_le_of_positive {numerator denominator bound : Rat}
    (hd : 0 < denominator) (hb : numerator ≤ bound * denominator) :
    numerator / denominator ≤ bound := by
  apply Rat.not_lt.mp
  intro ht
  have := (Rat.lt_div_iff hd).mp ht
  grind

private theorem le_one_of_ratio {a b : Rat} (hb : 0 < b) (hab : a ≤ b) :
    a / b ≤ 1 := by
  apply div_le_of_positive hb
  simpa using hab

private theorem product_le_one {a b : Rat} (ha : a ≤ 1) (hb : b ≤ 1)
    (ha0 : 0 ≤ a) (hb0 : 0 ≤ b) : a * b ≤ 1 := by
  have h1 := Rat.mul_le_mul_of_nonneg_right ha hb0
  have h2 := Rat.mul_nonneg ha0 hb0
  grind

theorem core_aspnat_bounded {p : CoreKinetics} (h : p.Admissible)
    {asp naa : Rat} (ha : 0 ≤ asp) (hn : 0 ≤ naa) :
    p.aspnat asp naa ≤ p.vAspnat := by
  rcases core_aspnat_denominators_positive h ha hn with ⟨ha', hc', hn', hs'⟩
  have hA := h.kmAspAspnat_pos
  have hC := h.kmAcetylCoA_pos
  have hN := div_nonnegative hn h.ic50Naa_pos
  have hS := div_nonnegative h.coASH_nonneg h.ic50CoASH_pos
  have a0 := div_nonnegative ha ha'
  have c0 := div_nonnegative h.acetylCoA_nonneg hc'
  have n0 := div_nonnegative (show (0 : Rat) ≤ 1 by decide) hn'
  have s0 := div_nonnegative (show (0 : Rat) ≤ 1 by decide) hs'
  have ac := product_le_one (le_one_of_ratio ha' (by grind)) (le_one_of_ratio hc' (by grind)) a0 c0
  have acn := product_le_one ac (le_one_of_ratio hn' (by grind)) (Rat.mul_nonneg a0 c0) n0
  have acns := product_le_one acn (le_one_of_ratio hs' (by grind))
    (Rat.mul_nonneg (Rat.mul_nonneg a0 c0) n0) s0
  have hCap := Rat.mul_le_mul_of_nonneg_left acns h.vAspnat_nonneg
  unfold CoreKinetics.aspnat
  grind

theorem core_aat_bounded_above {p : CoreKinetics} (h : p.Admissible)
    {asp akg : Rat} (ha : 0 ≤ asp) (hk : 0 ≤ akg) : p.aat asp akg ≤ p.vf := by
  have hf := h.vf_pos
  have hV : 0 ≤ p.vf := by grind
  have hKA := h.kmAspAat_pos
  have hKK := h.kmAkg_pos
  have hKG := h.kmGlu_pos
  have hKO := h.kmOaa_pos
  have hKeq := h.keq_pos
  have hG := div_nonnegative h.glu_nonneg hKG
  have hO := div_nonnegative h.oaa_nonneg hKO
  have hA := div_nonnegative ha hKA
  have hK := div_nonnegative hk hKK
  have hGbound : p.glu / p.kmGlu ≤ 1 + p.glu / p.kmGlu + asp / p.kmAspAat := by grind
  have hObound : p.oaa / p.kmOaa ≤ 1 + p.oaa / p.kmOaa + akg / p.kmAkg := by grind
  have h1 := Rat.mul_le_mul_of_nonneg_right hGbound hO
  have h2 := Rat.mul_le_mul_of_nonneg_left hObound
    (show 0 ≤ 1 + p.glu / p.kmGlu + asp / p.kmAspAat by grind)
  have hFactor : (p.glu / p.kmGlu) * (p.oaa / p.kmOaa) ≤ p.aatDenominator asp akg := by
    unfold CoreKinetics.aatDenominator
    grind
  have hScaled := Rat.mul_le_mul_of_nonneg_left hFactor hV
  have hForward :
      p.vf * p.glu * p.oaa / (p.kmGlu * p.kmOaa) =
        p.vf * ((p.glu / p.kmGlu) * (p.oaa / p.kmOaa)) := by
    simp only [Rat.div_def, Rat.inv_mul_rev]
    grind
  have hReverse : 0 ≤ p.reverseCapacity := by
    unfold CoreKinetics.reverseCapacity
    exact div_nonnegative (Rat.mul_nonneg (Rat.mul_nonneg hV (by grind)) (by grind))
      (Rat.mul_pos (Rat.mul_pos hKeq hKG) hKO)
  have hBackward := div_nonnegative (Rat.mul_nonneg (Rat.mul_nonneg hReverse ha) hk)
    (Rat.mul_pos hKK hKA)
  unfold CoreKinetics.aat
  apply div_le_of_positive (core_aat_denominator_positive h ha hk)
  rw [hForward]
  grind

private theorem at_or_above_capacity_bound {maximum removal state : Rat}
    (hr : 0 < removal) (hs : maximum / removal ≤ state) : maximum ≤ removal * state := by
  apply Rat.not_lt.mp
  intro ht
  have h' := (Rat.lt_div_iff' hr).mpr ht
  grind

theorem core_asp_upper_face {p : CoreKinetics} (h : p.Admissible)
    {asp akg naa : Rat} (ha : 0 ≤ asp) (hk : 0 ≤ akg) (hn : 0 ≤ naa)
    (hr : 0 < p.kExport) (hs : p.vf / p.kExport ≤ asp) :
    p.aat asp akg - p.aspnat asp naa - p.kExport * asp ≤ 0 := by
  have h1 := core_aat_bounded_above h ha hk
  have h2 := core_aspnat_nonnegative h ha hn
  have h3 := at_or_above_capacity_bound hr hs
  grind

theorem core_akg_upper_face {p : CoreKinetics} (h : p.Admissible)
    {asp akg : Rat} (ha : 0 ≤ asp) (hk : 0 ≤ akg)
    (hr : 0 < p.kAkg) (hs : p.vf / p.kAkg ≤ akg) :
    p.aat asp akg - p.kAkg * akg ≤ 0 := by
  have h1 := core_aat_bounded_above h ha hk
  have h2 := at_or_above_capacity_bound hr hs
  grind

theorem core_naa_upper_face {p : CoreKinetics} (h : p.Admissible)
    {asp naa : Rat} (ha : 0 ≤ asp) (hn : 0 ≤ naa)
    (hr : 0 < p.kNaa) (hs : p.vAspnat / p.kNaa ≤ naa) :
    p.aspnat asp naa - p.kNaa * naa ≤ 0 := by
  have h1 := core_aspnat_bounded h ha hn
  have h2 := at_or_above_capacity_bound hr hs
  grind

-- The reference initial concentrations lie below these capacity-based bounds.
-- A larger upper face is allowed when a different initial state requires it.
theorem native_reference_initial_below_bounds :
    (0.050 : Rat) ≤ nativeReference.vf / nativeReference.kExport ∧
    (0.050 : Rat) ≤ nativeReference.vf / nativeReference.kAkg ∧
    (0.010 : Rat) ≤ nativeReference.vAspnat / nativeReference.kNaa := by
  constructor
  · decide +kernel
  · constructor <;> decide +kernel

#print axioms core_aspnat_bounded
#print axioms core_aat_bounded_above
#print axioms core_asp_upper_face
#print axioms core_akg_upper_face
#print axioms core_naa_upper_face
#print axioms native_reference_initial_below_bounds

private theorem frac_le_of_cross {a b c d : Rat} (hb : 0 < b) (hd : 0 < d)
    (hcross : a * d ≤ c * b) : a / b ≤ c / d := by
  apply div_le_of_positive hb
  have hi := Rat.inv_pos.mpr hd
  have hd0 : d ≠ 0 := by grind
  calc
    a = a * d * d⁻¹ := by rw [Rat.mul_assoc, Rat.mul_inv_cancel d hd0, Rat.mul_one]
    _ ≤ c * b * d⁻¹ := Rat.mul_le_mul_of_nonneg_right hcross (by grind)
    _ = c / d * b := by simp only [Rat.div_def]; grind

theorem core_aspnat_monotone_asp_and_antitone_naa {p : CoreKinetics} (h : p.Admissible)
    {a₁ a₂ n₁ n₂ : Rat} (ha : 0 ≤ a₁) (haa : a₁ ≤ a₂)
    (hn : 0 ≤ n₂) (hnn : n₂ ≤ n₁) :
    p.aspnat a₁ n₁ ≤ p.aspnat a₂ n₂ := by
  have ha₂ : 0 ≤ a₂ := by grind
  have hn₁ : 0 ≤ n₁ := by grind
  rcases core_aspnat_denominators_positive h ha hn₁ with ⟨hdA₁, hdC, hdN₁, hdS⟩
  rcases core_aspnat_denominators_positive h ha₂ hn with ⟨hdA₂, _, hdN₂, _⟩
  have kA : 0 ≤ p.kmAspAspnat := by have := h.kmAspAspnat_pos; grind
  have hAspCross := Rat.mul_le_mul_of_nonneg_right haa kA
  have ha' : a₁ / (p.kmAspAspnat + a₁) ≤ a₂ / (p.kmAspAspnat + a₂) :=
    frac_le_of_cross hdA₁ hdA₂ (by grind)
  have hInv := Rat.inv_pos.mpr h.ic50Naa_pos
  have hNaaRatio : n₂ / p.ic50Naa ≤ n₁ / p.ic50Naa := by
    simp only [Rat.div_def]
    exact Rat.mul_le_mul_of_nonneg_right hnn (by grind)
  have hn' : 1 / (1 + n₁ / p.ic50Naa) ≤ 1 / (1 + n₂ / p.ic50Naa) :=
    frac_le_of_cross hdN₁ hdN₂ (by grind)
  have a₂₀ := div_nonnegative ha₂ hdA₂
  have c0 := div_nonnegative h.acetylCoA_nonneg hdC
  have n₁₀ := div_nonnegative (show (0 : Rat) ≤ 1 by decide) hdN₁
  have s0 := div_nonnegative (show (0 : Rat) ≤ 1 by decide) hdS
  have q₁ := Rat.mul_le_mul_of_nonneg_left ha' h.vAspnat_nonneg
  have q₂ := Rat.mul_le_mul_of_nonneg_right q₁ c0
  have q₃ := Rat.mul_le_mul_of_nonneg_right q₂ n₁₀
  have q₄ := Rat.mul_le_mul_of_nonneg_left hn'
    (Rat.mul_nonneg (Rat.mul_nonneg h.vAspnat_nonneg a₂₀) c0)
  unfold CoreKinetics.aspnat
  exact Rat.mul_le_mul_of_nonneg_right (Rat.le_trans q₃ q₄) s0

theorem core_aat_antitone_in_forward_regime {p : CoreKinetics} (h : p.Admissible)
    {a₁ a₂ k₁ k₂ : Rat} (ha : 0 ≤ a₁) (hak : 0 ≤ k₁) (haa : a₁ ≤ a₂)
    (hkk : k₁ ≤ k₂) (forward₂ : 0 ≤ p.aat a₂ k₂) :
    p.aat a₂ k₂ ≤ p.aat a₁ k₁ := by
  have ha₂ : 0 ≤ a₂ := by grind
  have hk₂ : 0 ≤ k₂ := by grind
  have hd₁ := core_aat_denominator_positive h ha hak
  have hd₂ := core_aat_denominator_positive h ha₂ hk₂
  have hAspInv := Rat.inv_pos.mpr h.kmAspAat_pos
  have hAkgInv := Rat.inv_pos.mpr h.kmAkg_pos
  have hA : a₁ / p.kmAspAat ≤ a₂ / p.kmAspAat := by
    simp only [Rat.div_def]
    exact Rat.mul_le_mul_of_nonneg_right haa (by grind)
  have hK : k₁ / p.kmAkg ≤ k₂ / p.kmAkg := by
    simp only [Rat.div_def]
    exact Rat.mul_le_mul_of_nonneg_right hkk (by grind)
  have g0 := div_nonnegative h.glu_nonneg h.kmGlu_pos
  have o0 := div_nonnegative h.oaa_nonneg h.kmOaa_pos
  have a₁₀ := div_nonnegative ha h.kmAspAat_pos
  have a₂₀ := div_nonnegative ha₂ h.kmAspAat_pos
  have k₁₀ := div_nonnegative hak h.kmAkg_pos
  have hFirst : 1 + p.glu / p.kmGlu + a₁ / p.kmAspAat ≤ 1 + p.glu / p.kmGlu + a₂ / p.kmAspAat := by grind
  have hSecond : 1 + p.oaa / p.kmOaa + k₁ / p.kmAkg ≤ 1 + p.oaa / p.kmOaa + k₂ / p.kmAkg := by grind
  have d₁₂ : p.aatDenominator a₁ k₁ ≤ p.aatDenominator a₂ k₂ := by
    unfold CoreKinetics.aatDenominator
    exact Rat.le_trans (Rat.mul_le_mul_of_nonneg_right hFirst (by grind))
      (Rat.mul_le_mul_of_nonneg_left hSecond (by grind))
  have prodAlt : a₁ * k₁ ≤ a₂ * k₂ :=
    Rat.le_trans (Rat.mul_le_mul_of_nonneg_right haa hak) (Rat.mul_le_mul_of_nonneg_left hkk ha₂)
  have hDrive₂ : 0 ≤ p.keq * p.glu * p.oaa - a₂ * k₂ := by
    have hSign := core_aat_reverse_iff h ha₂ hk₂
    grind
  have hDrive : (p.keq * p.glu * p.oaa - a₂ * k₂) ≤ (p.keq * p.glu * p.oaa - a₁ * k₁) := by
    grind
  let f := p.vf / (p.keq * p.kmGlu * p.kmOaa)
  have hf : 0 ≤ f :=
    div_nonnegative (by have := h.vf_pos; grind) (Rat.mul_pos (Rat.mul_pos h.keq_pos h.kmGlu_pos) h.kmOaa_pos)
  have hcross : (f * (p.keq * p.glu * p.oaa - a₂ * k₂)) * p.aatDenominator a₁ k₁ ≤
      (f * (p.keq * p.glu * p.oaa - a₁ * k₁)) * p.aatDenominator a₂ k₂ :=
    Rat.le_trans (Rat.mul_le_mul_of_nonneg_left d₁₂ (Rat.mul_nonneg hf hDrive₂))
      (Rat.mul_le_mul_of_nonneg_right (Rat.mul_le_mul_of_nonneg_left hDrive hf) (by grind))
  have rearrange (a k : Rat) : p.aat a k =
      (f * (p.keq * p.glu * p.oaa - a * k)) / p.aatDenominator a k := by
    rw [core_aat_factorization h]
    unfold f
    simp only [Rat.div_def]
    grind
  rw [rearrange a₁ k₁, rearrange a₂ k₂]
  exact frac_le_of_cross hd₂ hd₁ hcross

structure CoreSteady (p : CoreKinetics) (asp akg naa : Rat) : Prop where
  asp_nonneg : 0 ≤ asp
  akg_nonneg : 0 ≤ akg
  naa_nonneg : 0 ≤ naa
  asp_balance : p.aat asp akg = p.aspnat asp naa + p.kExport * asp
  akg_balance : p.aat asp akg = p.kAkg * akg
  naa_balance : p.aspnat asp naa = p.kNaa * naa

private theorem steady_naa_monotone {p : CoreKinetics} (h : p.Admissible) (hn : 0 < p.kNaa)
    {a₁ a₂ k₁ k₂ n₁ n₂ : Rat}
    (s₁ : CoreSteady p a₁ k₁ n₁) (s₂ : CoreSteady p a₂ k₂ n₂) (ha : a₁ ≤ a₂) :
    n₁ ≤ n₂ := by
  apply Rat.not_lt.mp
  intro bad
  have hnle : n₂ ≤ n₁ := by grind
  have hs := core_aspnat_monotone_asp_and_antitone_naa h s₁.asp_nonneg ha s₂.naa_nonneg hnle
  have strict := Rat.mul_lt_mul_of_pos_left bad hn
  rw [s₁.naa_balance, s₂.naa_balance] at hs
  grind

private theorem no_strict_asp_order_at_steady_states {p : CoreKinetics} (h : p.Admissible)
    (hE : 0 < p.kExport) (hK : 0 < p.kAkg) (hN : 0 < p.kNaa)
    {a₁ a₂ k₁ k₂ n₁ n₂ : Rat}
    (s₁ : CoreSteady p a₁ k₁ n₁) (s₂ : CoreSteady p a₂ k₂ n₂) :
    ¬ a₁ < a₂ := by
  intro ha
  have hale : a₁ ≤ a₂ := by grind
  have hn := steady_naa_monotone h hN s₁ s₂ hale
  have hN0 : 0 ≤ p.kNaa := by grind
  have hNpart := Rat.mul_le_mul_of_nonneg_left hn hN0
  have hEpart := Rat.mul_lt_mul_of_pos_left ha hE
  have hAsp₁ := s₁.asp_balance
  have hAsp₂ := s₂.asp_balance
  have hNaa₁ := s₁.naa_balance
  have hNaa₂ := s₂.naa_balance
  have hJ : p.aat a₁ k₁ < p.aat a₂ k₂ := by grind
  have hK₁ := s₁.akg_balance
  have hK₂ := s₂.akg_balance
  have hk : k₁ < k₂ := by
    rw [hK₁, hK₂] at hJ
    exact (Rat.mul_lt_mul_left hK).mp hJ
  have hK0 : 0 ≤ p.kAkg := by grind
  have hForward : 0 ≤ p.aat a₂ k₂ := by
    rw [hK₂]
    exact Rat.mul_nonneg hK0 s₂.akg_nonneg
  have hOpposite := core_aat_antitone_in_forward_regime h s₁.asp_nonneg s₁.akg_nonneg
    hale (show k₁ ≤ k₂ by grind) hForward
  grind

theorem core_at_most_one_nonnegative_steady_state {p : CoreKinetics} (h : p.Admissible)
    (hE : 0 < p.kExport) (hK : 0 < p.kAkg) (hN : 0 < p.kNaa)
    {a₁ a₂ k₁ k₂ n₁ n₂ : Rat}
    (s₁ : CoreSteady p a₁ k₁ n₁) (s₂ : CoreSteady p a₂ k₂ n₂) :
    a₁ = a₂ ∧ k₁ = k₂ ∧ n₁ = n₂ := by
  have h12 := no_strict_asp_order_at_steady_states h hE hK hN s₁ s₂
  have h21 := no_strict_asp_order_at_steady_states h hE hK hN s₂ s₁
  have ha : a₁ = a₂ := by grind
  have hn12 := steady_naa_monotone h hN s₁ s₂ (show a₁ ≤ a₂ by grind)
  have hn21 := steady_naa_monotone h hN s₂ s₁ (show a₂ ≤ a₁ by grind)
  have hn : n₁ = n₂ := by grind
  have hAsp₁ := s₁.asp_balance
  have hAsp₂ := s₂.asp_balance
  have hNaa₁ := s₁.naa_balance
  have hNaa₂ := s₂.naa_balance
  have hK₁ := s₁.akg_balance
  have hK₂ := s₂.akg_balance
  have hkpart : p.kAkg * k₁ = p.kAkg * k₂ := by grind
  have hk : k₁ = k₂ := by
    apply Rat.le_antisymm
    · apply Rat.not_lt.mp
      intro ht
      have hh := Rat.mul_lt_mul_of_pos_left ht hK
      grind
    · apply Rat.not_lt.mp
      intro ht
      have hh := Rat.mul_lt_mul_of_pos_left ht hK
      grind
  exact ⟨ha, hk, hn⟩

#print axioms core_aspnat_monotone_asp_and_antitone_naa
#print axioms core_aat_antitone_in_forward_regime
#print axioms core_at_most_one_nonnegative_steady_state

end Frontiers
