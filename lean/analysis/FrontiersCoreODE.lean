-- Author: Narayanan Puthillathu
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.ODE.PicardLindelof
import Mathlib.Analysis.ODE.Gronwall
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Positivity

open Set Filter
open scoped Topology NNReal

namespace Frontiers.RealCore

abbrev State := ℝ × ℝ × ℝ

structure Parameters where
  glu : ℝ
  oaa : ℝ
  acetylCoA : ℝ
  coASH : ℝ
  vf : ℝ
  keq : ℝ
  kmGlu : ℝ
  kmOaa : ℝ
  kmAspAat : ℝ
  kmAkg : ℝ
  vAspnat : ℝ
  kmAspAspnat : ℝ
  kmAcetylCoA : ℝ
  ic50Naa : ℝ
  ic50CoASH : ℝ
  kExport : ℝ
  kAkg : ℝ
  kNaa : ℝ

structure Parameters.SmoothDomain (p : Parameters) : Prop where
  glu_nonneg : 0 ≤ p.glu
  oaa_nonneg : 0 ≤ p.oaa
  acetylCoA_nonneg : 0 ≤ p.acetylCoA
  coASH_nonneg : 0 ≤ p.coASH
  keq_pos : 0 < p.keq
  kmGlu_pos : 0 < p.kmGlu
  kmOaa_pos : 0 < p.kmOaa
  kmAspAat_pos : 0 < p.kmAspAat
  kmAkg_pos : 0 < p.kmAkg
  kmAspAspnat_pos : 0 < p.kmAspAspnat
  kmAcetylCoA_pos : 0 < p.kmAcetylCoA
  ic50Naa_pos : 0 < p.ic50Naa
  ic50CoASH_pos : 0 < p.ic50CoASH

noncomputable def reverseCapacity (p : Parameters) : ℝ :=
  p.vf * p.kmAkg * p.kmAspAat / (p.keq * p.kmGlu * p.kmOaa)

noncomputable def aat (p : Parameters) (x : State) : ℝ :=
  (p.vf * p.glu * p.oaa / (p.kmGlu * p.kmOaa) -
    reverseCapacity p * x.1 * x.2.1 / (p.kmAkg * p.kmAspAat)) /
  ((1 + p.glu / p.kmGlu + x.1 / p.kmAspAat) *
   (1 + p.oaa / p.kmOaa + x.2.1 / p.kmAkg))

noncomputable def aspnat (p : Parameters) (x : State) : ℝ :=
  p.vAspnat * (x.1 / (p.kmAspAspnat + x.1)) *
    (p.acetylCoA / (p.kmAcetylCoA + p.acetylCoA)) *
    (1 / (1 + x.2.2 / p.ic50Naa)) * (1 / (1 + p.coASH / p.ic50CoASH))

-- The executable core uses one microlitre per mg reference protein.
noncomputable def rhs (p : Parameters) (x : State) : State :=
  (aat p x - aspnat p x - p.kExport * x.1,
   aat p x - p.kAkg * x.2.1,
   aspnat p x - p.kNaa * x.2.2)

theorem core_rhs_contDiffAt (p : Parameters) (hp : p.SmoothDomain) (x : State)
    (hAsp : 0 ≤ x.1) (hAkg : 0 ≤ x.2.1) (hNaa : 0 ≤ x.2.2) :
    ContDiffAt ℝ 1 (rhs p) x := by
  obtain ⟨hg,ho,hac,hco,hk,hkg,hko,hkaa,hkk,hka,hkac,hn,hc⟩ := hp
  unfold rhs aat aspnat
  fun_prop (disch := positivity)

theorem core_local_solution_exists (p : Parameters) (hp : p.SmoothDomain) (x : State)
    (hAsp : 0 ≤ x.1) (hAkg : 0 ≤ x.2.1) (hNaa : 0 ≤ x.2.2) (t₀ : ℝ) :
    ∃ solution : ℝ → State, solution t₀ = x ∧ ∃ ε > (0 : ℝ),
      ∀ t ∈ Ioo (t₀ - ε) (t₀ + ε), HasDerivAt solution (rhs p (solution t)) t :=
  (core_rhs_contDiffAt p hp x hAsp hAkg hNaa).exists_forall_mem_closedBall_exists_eq_forall_mem_Ioo_hasDerivAt₀ t₀

theorem core_local_solution_unique (p : Parameters) (hp : p.SmoothDomain)
    (x : State) (hAsp : 0 ≤ x.1) (hAkg : 0 ≤ x.2.1) (hNaa : 0 ≤ x.2.2)
    {t₀ : ℝ} {f g : ℝ → State} (hf₀ : f t₀ = x) (hg₀ : g t₀ = x)
    (hf : ∀ᶠ t in 𝓝 t₀, HasDerivAt f (rhs p (f t)) t)
    (hg : ∀ᶠ t in 𝓝 t₀, HasDerivAt g (rhs p (g t)) t) :
    f =ᶠ[𝓝 t₀] g := by
  obtain ⟨K, s, hs, hL⟩ := (core_rhs_contDiffAt p hp x hAsp hAkg hNaa).exists_lipschitzOnWith
  have hf_cont : ContinuousAt f t₀ := (Filter.Eventually.self_of_nhds hf).continuousAt
  have hg_cont : ContinuousAt g t₀ := (Filter.Eventually.self_of_nhds hg).continuousAt
  have hf_mem : ∀ᶠ t in 𝓝 t₀, f t ∈ s := hf_cont (by rwa [hf₀] : s ∈ 𝓝 (f t₀))
  have hg_mem : ∀ᶠ t in 𝓝 t₀, g t ∈ s := hg_cont (by rwa [hg₀] : s ∈ 𝓝 (g t₀))
  exact ODE_solution_unique_of_eventually (v := fun _ ↦ rhs p) (s := fun _ ↦ s)
    (Filter.Eventually.of_forall fun _ ↦ hL) (hf.and hf_mem) (hg.and hg_mem) (hf₀.trans hg₀.symm)

#print axioms core_rhs_contDiffAt
#print axioms core_local_solution_exists
#print axioms core_local_solution_unique

private theorem eventually_forward_nonnegative_of_derivative
    {f derivative : ℝ → ℝ} {t₀ : ℝ} (h₀ : 0 ≤ f t₀)
    (h : ∀ᶠ t in 𝓝[≥] t₀, HasDerivAt f (derivative t) t ∧ 0 ≤ derivative t) :
    ∀ᶠ t in 𝓝[≥] t₀, 0 ≤ f t := by
  rw [eventually_nhdsWithin_iff] at h ⊢
  obtain ⟨ε, hε, he⟩ := Metric.eventually_nhds_iff_ball.mp h
  refine Metric.eventually_nhds_iff_ball.mpr ⟨ε, hε, fun t ht ht₀ ↦ ?_⟩
  have inBall (u : ℝ) (hu : u ∈ Icc t₀ t) : u ∈ Metric.ball t₀ ε := by
    rw [Real.ball_eq_Ioo] at ht ⊢
    exact ⟨by linarith [hu.1], lt_of_le_of_lt hu.2 ht.2⟩
  have hI (u : ℝ) (hu : u ∈ Icc t₀ t) :
      HasDerivAt f (derivative u) u ∧ 0 ≤ derivative u := he u (inBall u hu) hu.1
  have hm : MonotoneOn f (Icc t₀ t) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _)
      (fun u hu ↦ (hI u hu).1.continuousAt.continuousWithinAt)
      (fun u hu ↦ (hI u (interior_subset hu)).1.hasDerivWithinAt)
      (fun u hu ↦ (hI u (interior_subset hu)).2)
  exact h₀.trans (hm ⟨le_rfl, ht₀⟩ ⟨ht₀, le_rfl⟩ ht₀)

private theorem eventually_forward_nonnegative_of_positive_face
    {f derivative : ℝ → ℝ} {t₀ : ℝ} (h₀ : 0 ≤ f t₀)
    (hf : ∀ᶠ t in 𝓝 t₀, HasDerivAt f (derivative t) t)
    (hc : ContinuousAt derivative t₀)
    (hFace : f t₀ = 0 → 0 < derivative t₀) :
    ∀ᶠ t in 𝓝[≥] t₀, 0 ≤ f t := by
  rcases lt_or_eq_of_le h₀ with hp | he
  · have hcont : ContinuousAt f t₀ := (Filter.Eventually.self_of_nhds hf).continuousAt
    have hpos : ∀ᶠ t in 𝓝 t₀, 0 < f t := hcont (Ioi_mem_nhds hp)
    exact (hpos.mono fun _ ht ↦ ht.le).filter_mono nhdsWithin_le_nhds
  · have hpos : ∀ᶠ t in 𝓝 t₀, 0 < derivative t := hc (Ioi_mem_nhds (hFace he.symm))
    exact eventually_forward_nonnegative_of_derivative h₀
      ((hf.and (hpos.mono fun _ ht ↦ ht.le)).filter_mono nhdsWithin_le_nhds)

private theorem core_solution_mito_asp_akg_locally_nonnegative
    (p : Parameters) (hp : p.SmoothDomain) (hVf : 0 < p.vf)
    (hGlu : 0 < p.glu) (hOaa : 0 < p.oaa)
    {solution : ℝ → State} {t₀ : ℝ}
    (hA : 0 ≤ (solution t₀).1) (hK : 0 ≤ (solution t₀).2.1) (hN : 0 ≤ (solution t₀).2.2)
    (hd : ∀ᶠ t in 𝓝 t₀, HasDerivAt solution (rhs p (solution t)) t) :
    ∀ᶠ t in 𝓝[≥] t₀, 0 ≤ (solution t).1 ∧ 0 ≤ (solution t).2.1 := by
  have hs : ContinuousAt solution t₀ := (Filter.Eventually.self_of_nhds hd).continuousAt
  have crhs : ContinuousAt (fun t ↦ rhs p (solution t)) t₀ :=
    (core_rhs_contDiffAt p hp (solution t₀) hA hK hN).continuousAt.comp hs
  have aFace (hz : (solution t₀).1 = 0) : 0 < (rhs p (solution t₀)).1 := by
    obtain ⟨hg,ho,hac,hco,hk,hkg,hko,hkaa,hkk,hka,hkac,hn,hc⟩ := hp
    simp [rhs,aat,aspnat,hz]
    positivity
  have kFace (hz : (solution t₀).2.1 = 0) : 0 < (rhs p (solution t₀)).2.1 := by
    obtain ⟨hg,ho,hac,hco,hk,hkg,hko,hkaa,hkk,hka,hkac,hn,hc⟩ := hp
    simp [rhs,aat,hz]
    positivity
  exact (eventually_forward_nonnegative_of_positive_face hA
    (hd.mono fun _ h ↦ h.fst) crhs.fst aFace).and
    (eventually_forward_nonnegative_of_positive_face hK
    (hd.mono fun _ h ↦ h.snd.fst) crhs.snd.fst kFace)

theorem core_solution_locally_forward_nonnegative
    (p : Parameters) (hp : p.SmoothDomain) (hVf : 0 < p.vf)
    (hGlu : 0 < p.glu) (hOaa : 0 < p.oaa) (hCapacity : 0 ≤ p.vAspnat)
    {solution : ℝ → State} {t₀ : ℝ}
    (hA : 0 ≤ (solution t₀).1) (hK : 0 ≤ (solution t₀).2.1) (hN : 0 ≤ (solution t₀).2.2)
    (hd : ∀ᶠ t in 𝓝 t₀, HasDerivAt solution (rhs p (solution t)) t) :
    ∀ᶠ t in 𝓝[≥] t₀, 0 ≤ (solution t).1 ∧ 0 ≤ (solution t).2.1 ∧ 0 ≤ (solution t).2.2 := by
  have hAK := core_solution_mito_asp_akg_locally_nonnegative p hp hVf hGlu hOaa hA hK hN hd
  have hs : ContinuousAt solution t₀ := (Filter.Eventually.self_of_nhds hd).continuousAt
  have hdcont : ContinuousAt (fun t ↦ 1 + (solution t).2.2 / p.ic50Naa) t₀ := by fun_prop
  have hic := hp.ic50Naa_pos
  have hdpos : ∀ᶠ t in 𝓝 t₀, 0 < 1 + (solution t).2.2 / p.ic50Naa :=
    hdcont (Ioi_mem_nhds (by positivity))
  have hSource : ∀ᶠ t in 𝓝[≥] t₀, 0 ≤ aspnat p (solution t) := by
    have hac := hp.acetylCoA_nonneg
    have hco := hp.coASH_nonneg
    have hka := hp.kmAspAspnat_pos
    have hkac := hp.kmAcetylCoA_pos
    have hc := hp.ic50CoASH_pos
    filter_upwards [hAK, hdpos.filter_mono nhdsWithin_le_nhds] with t hAKt hdt
    have ha := hAKt.1
    unfold aspnat
    positivity
  let weighted := fun t ↦ Real.exp (p.kNaa * t) * (solution t).2.2
  have hweighted₀ : 0 ≤ weighted t₀ := mul_nonneg (Real.exp_pos _).le hN
  have hweighted :
      ∀ᶠ t in 𝓝[≥] t₀,
        HasDerivAt weighted (Real.exp (p.kNaa * t) * aspnat p (solution t)) t ∧
          0 ≤ Real.exp (p.kNaa * t) * aspnat p (solution t) := by
    filter_upwards [hd.filter_mono nhdsWithin_le_nhds,hSource] with t hdt hst
    refine ⟨?_, mul_nonneg (Real.exp_pos _).le hst⟩
    have he : HasDerivAt (fun z : ℝ ↦ Real.exp (p.kNaa * z)) (Real.exp (p.kNaa * t) * p.kNaa) t := by
      simpa using ((hasDerivAt_id t).const_mul p.kNaa).exp
    convert he.mul hdt.snd.snd using 1
    simp [rhs]
    ring
  have hNaa := eventually_forward_nonnegative_of_derivative hweighted₀ hweighted
  filter_upwards [hAK,hNaa] with t ht hwt
  have hn : 0 ≤ (solution t).2.2 := nonneg_of_mul_nonneg_right hwt (Real.exp_pos (p.kNaa * t))
  exact ⟨ht.1,ht.2,hn⟩

#print axioms core_solution_locally_forward_nonnegative

end Frontiers.RealCore

namespace Frontiers.RealCore

/-- A solution defined on a neighborhood of a closed forward time interval
preserves nonnegative concentrations throughout that interval. -/
theorem core_solution_nonnegative_on_Icc
    (p : Parameters) (hp : p.SmoothDomain) (hVf : 0 < p.vf)
    (hGlu : 0 < p.glu) (hOaa : 0 < p.oaa) (hCapacity : 0 ≤ p.vAspnat)
    {solution : ℝ → State} {a b : ℝ}
    (hA : 0 ≤ (solution a).1) (hK : 0 ≤ (solution a).2.1) (hN : 0 ≤ (solution a).2.2)
    (hd : ∀ t ∈ Icc a b, ∀ᶠ u in 𝓝 t, HasDerivAt solution (rhs p (solution u)) u) :
    ∀ t ∈ Icc a b, 0 ≤ (solution t).1 ∧ 0 ≤ (solution t).2.1 ∧ 0 ≤ (solution t).2.2 := by
  let S : Set ℝ := {t | 0 ≤ (solution t).1 ∧ 0 ≤ (solution t).2.1 ∧ 0 ≤ (solution t).2.2}
  have hc : ContinuousOn solution (Icc a b) := fun t ht ↦
    (Filter.Eventually.self_of_nhds (hd t ht)).continuousAt.continuousWithinAt
  have hclosed : IsClosed (S ∩ Icc a b) := by
    have h1 := isClosed_Icc.isClosed_le (continuousOn_const (c := (0 : ℝ))) hc.fst
    have h2 := isClosed_Icc.isClosed_le (continuousOn_const (c := (0 : ℝ))) hc.snd.fst
    have h3 := isClosed_Icc.isClosed_le (continuousOn_const (c := (0 : ℝ))) hc.snd.snd
    convert (h1.inter h2).inter h3 using 1
    ext t
    change (_ ∧ _ ∧ _) ∧ t ∈ Icc a b ↔ _
    simp only [mem_inter_iff, mem_setOf_eq]
    tauto
  exact hclosed.Icc_subset_of_forall_mem_nhdsWithin ⟨hA,hK,hN⟩ fun t ht ↦
    (core_solution_locally_forward_nonnegative p hp hVf hGlu hOaa hCapacity
      ht.1.1 ht.1.2.1 ht.1.2.2 (hd t ⟨ht.2.1,ht.2.2.le⟩)).filter_mono
        (nhdsWithin_mono _ Ioi_subset_Ici_self)

#print axioms core_solution_nonnegative_on_Icc

end Frontiers.RealCore

namespace Frontiers.RealCore

theorem core_aat_le_forward_capacity (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vf) (x : State) (ha : 0 ≤ x.1) (hk : 0 ≤ x.2.1) :
    aat p x ≤ p.vf := by
  have hg := hp.glu_nonneg
  have ho := hp.oaa_nonneg
  have hgk := hp.kmGlu_pos
  have hok := hp.kmOaa_pos
  have hak := hp.kmAspAat_pos
  have hkk := hp.kmAkg_pos
  have he := hp.keq_pos
  have hg_le : p.glu / p.kmGlu ≤ 1 + p.glu / p.kmGlu + x.1 / p.kmAspAat := by
    linarith [div_nonneg ha hak.le]
  have ho_le : p.oaa / p.kmOaa ≤ 1 + p.oaa / p.kmOaa + x.2.1 / p.kmAkg := by
    linarith [div_nonneg hk hkk.le]
  have hprod := mul_le_mul hg_le ho_le (div_nonneg ho hok.le)
    ((div_nonneg hg hgk.le).trans hg_le)
  have hforward : p.vf * p.glu * p.oaa / (p.kmGlu * p.kmOaa) =
      p.vf * ((p.glu / p.kmGlu) * (p.oaa / p.kmOaa)) := by
    field_simp
  have hr : 0 ≤ reverseCapacity p * x.1 * x.2.1 / (p.kmAkg * p.kmAspAat) := by
    unfold reverseCapacity
    positivity
  unfold aat
  rw [div_le_iff₀ (by positivity), hforward]
  exact (sub_le_self _ hr).trans (mul_le_mul_of_nonneg_left hprod hv)

theorem core_aspnat_capacity_bounds (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vAspnat) (x : State) (ha : 0 ≤ x.1) (hn : 0 ≤ x.2.2) :
    0 ≤ aspnat p x ∧ aspnat p x ≤ p.vAspnat := by
  have hac := hp.acetylCoA_nonneg
  have hco := hp.coASH_nonneg
  have hak := hp.kmAspAspnat_pos
  have hack := hp.kmAcetylCoA_pos
  have hnk := hp.ic50Naa_pos
  have hck := hp.ic50CoASH_pos
  have ha_le : x.1 / (p.kmAspAspnat + x.1) ≤ 1 := (div_le_one (by positivity)).2 (by linarith)
  have hac_le : p.acetylCoA / (p.kmAcetylCoA + p.acetylCoA) ≤ 1 :=
    (div_le_one (by positivity)).2 (by linarith)
  have hn_le : 1 / (1 + x.2.2 / p.ic50Naa) ≤ 1 :=
    (div_le_one (by positivity)).2 (by linarith [div_nonneg hn hnk.le])
  have hco_le : 1 / (1 + p.coASH / p.ic50CoASH) ≤ 1 :=
    (div_le_one (by positivity)).2 (by linarith [div_nonneg hco hck.le])
  have mul_le_self_of_factor {a b : ℝ} (h₀ : 0 ≤ a) (h₁ : b ≤ 1) : a * b ≤ a := by
    simpa using mul_le_mul_of_nonneg_left h₁ h₀
  unfold aspnat
  exact ⟨by positivity, (mul_le_self_of_factor (by positivity) hco_le).trans
    ((mul_le_self_of_factor (by positivity) hn_le).trans
      ((mul_le_self_of_factor (by positivity) hac_le).trans (mul_le_self_of_factor hv ha_le)))⟩

theorem core_upper_faces (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vf) (hc : 0 ≤ p.vAspnat) (x : State)
    (ha : 0 ≤ x.1) (hk : 0 ≤ x.2.1) (hn : 0 ≤ x.2.2)
    (he : 0 < p.kExport) (hd : 0 < p.kAkg) (hr : 0 < p.kNaa) :
    (p.vf / p.kExport ≤ x.1 → (rhs p x).1 ≤ 0) ∧
    (p.vf / p.kAkg ≤ x.2.1 → (rhs p x).2.1 ≤ 0) ∧
    (p.vAspnat / p.kNaa ≤ x.2.2 → (rhs p x).2.2 ≤ 0) := by
  have hA := core_aat_le_forward_capacity p hp hv x ha hk
  obtain ⟨hN₀, hN₁⟩ := core_aspnat_capacity_bounds p hp hc x ha hn
  refine ⟨fun h ↦ ?_, fun h ↦ ?_, fun h ↦ ?_⟩
  · change aat p x - aspnat p x - p.kExport * x.1 ≤ 0
    linarith [(div_le_iff₀' he).1 h]
  · change aat p x - p.kAkg * x.2.1 ≤ 0
    linarith [(div_le_iff₀' hd).1 h]
  · change aspnat p x - p.kNaa * x.2.2 ≤ 0
    linarith [(div_le_iff₀' hr).1 h]

#print axioms core_aat_le_forward_capacity
#print axioms core_aspnat_capacity_bounds
#print axioms core_upper_faces

end Frontiers.RealCore

namespace Frontiers.RealCore

private theorem upper_bound_of_linear_removal {f derivative : ℝ → ℝ} {a b k bound : ℝ}
    (hstart : f a ≤ bound)
    (hd : ∀ t ∈ Icc a b, HasDerivAt f (derivative t) t)
    (hle : ∀ t ∈ Icc a b, derivative t ≤ k * bound - k * f t) :
    ∀ t ∈ Icc a b, f t ≤ bound := by
  let g := fun t ↦ Real.exp (k * t) * (bound - f t)
  have hg (t : ℝ) (ht : t ∈ Icc a b) :
      HasDerivAt g (Real.exp (k * t) * (k * bound - k * f t - derivative t)) t := by
    have he : HasDerivAt (fun z : ℝ ↦ Real.exp (k * z)) (Real.exp (k * t) * k) t := by
      simpa using ((hasDerivAt_id t).const_mul k).exp
    convert he.mul ((hasDerivAt_const t bound).sub (hd t ht)) using 1
    simp only [Pi.sub_apply]
    ring
  have hm : MonotoneOn g (Icc a b) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _)
      (fun t ht ↦ (hg t ht).continuousAt.continuousWithinAt)
      (fun t ht ↦ (hg t (interior_subset ht)).hasDerivWithinAt)
      (fun t ht ↦ mul_nonneg (Real.exp_pos _).le (sub_nonneg.mpr (hle t (interior_subset ht))))
  intro t ht
  have h₀ : 0 ≤ g a := mul_nonneg (Real.exp_pos _).le (sub_nonneg.mpr hstart)
  have h₁ := h₀.trans (hm ⟨le_rfl, ht.1.trans ht.2⟩ ht ht.1)
  exact sub_nonneg.mp (nonneg_of_mul_nonneg_right h₁ (Real.exp_pos (k * t)))

/-- An existing forward solution stays in a box whose upper coordinates
are at least the initial concentrations and capacity divided by removal. -/
theorem core_solution_bounded_on_Icc
    (p : Parameters) (hp : p.SmoothDomain) (hVf : 0 < p.vf)
    (hGlu : 0 < p.glu) (hOaa : 0 < p.oaa) (hCapacity : 0 ≤ p.vAspnat)
    (hExport : 0 < p.kExport) (hAkg : 0 < p.kAkg) (hNaa : 0 < p.kNaa)
    {solution : ℝ → State} {a b : ℝ} (upper : State)
    (hA : 0 ≤ (solution a).1) (hK : 0 ≤ (solution a).2.1) (hN : 0 ≤ (solution a).2.2)
    (hStartA : (solution a).1 ≤ upper.1) (hStartK : (solution a).2.1 ≤ upper.2.1)
    (hStartN : (solution a).2.2 ≤ upper.2.2)
    (hBoundA : p.vf / p.kExport ≤ upper.1) (hBoundK : p.vf / p.kAkg ≤ upper.2.1)
    (hBoundN : p.vAspnat / p.kNaa ≤ upper.2.2)
    (hd : ∀ t ∈ Icc a b, ∀ᶠ u in 𝓝 t, HasDerivAt solution (rhs p (solution u)) u) :
    ∀ t ∈ Icc a b,
      (solution t).1 ∈ Icc 0 upper.1 ∧ (solution t).2.1 ∈ Icc 0 upper.2.1 ∧
        (solution t).2.2 ∈ Icc 0 upper.2.2 := by
  have hn := core_solution_nonnegative_on_Icc p hp hVf hGlu hOaa hCapacity hA hK hN hd
  have hdAt t ht := Filter.Eventually.self_of_nhds (hd t ht)
  have hUpperA := upper_bound_of_linear_removal (k := p.kExport) hStartA
    (fun t ht ↦ (hdAt t ht).fst) (fun t ht ↦ by
      obtain ⟨ha, hk, hna⟩ := hn t ht
      have h1 := core_aat_le_forward_capacity p hp hVf.le _ ha hk
      have h2 := (core_aspnat_capacity_bounds p hp hCapacity _ ha hna).1
      change aat p (solution t) - aspnat p (solution t) - p.kExport * (solution t).1 ≤ _
      linarith [(div_le_iff₀' hExport).1 hBoundA])
  have hUpperK := upper_bound_of_linear_removal (k := p.kAkg) hStartK
    (fun t ht ↦ (hdAt t ht).snd.fst) (fun t ht ↦ by
      obtain ⟨ha, hk, _⟩ := hn t ht
      have h1 := core_aat_le_forward_capacity p hp hVf.le _ ha hk
      change aat p (solution t) - p.kAkg * (solution t).2.1 ≤ _
      linarith [(div_le_iff₀' hAkg).1 hBoundK])
  have hUpperN := upper_bound_of_linear_removal (k := p.kNaa) hStartN
    (fun t ht ↦ (hdAt t ht).snd.snd) (fun t ht ↦ by
      obtain ⟨ha, _, hna⟩ := hn t ht
      have h1 := (core_aspnat_capacity_bounds p hp hCapacity _ ha hna).2
      change aspnat p (solution t) - p.kNaa * (solution t).2.2 ≤ _
      linarith [(div_le_iff₀' hNaa).1 hBoundN])
  intro t ht
  obtain ⟨ha, hk, hna⟩ := hn t ht
  exact ⟨⟨ha,hUpperA t ht⟩,⟨hk,hUpperK t ht⟩,⟨hna,hUpperN t ht⟩⟩

#print axioms core_solution_bounded_on_Icc

end Frontiers.RealCore

namespace Frontiers.RealCore

def concentrationBox (upper : State) : Set State :=
  Icc 0 upper.1 ×ˢ (Icc 0 upper.2.1 ×ˢ Icc 0 upper.2.2)

theorem core_rhs_bounded_on_box (p : Parameters) (hp : p.SmoothDomain) (upper : State) :
    ∃ C : ℝ≥0, ∀ x ∈ concentrationBox upper, ‖rhs p x‖₊ ≤ C := by
  have compact : IsCompact (concentrationBox upper) :=
    isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc)
  have continuous : ContinuousOn (rhs p) (concentrationBox upper) := by
    intro x hx
    exact (core_rhs_contDiffAt p hp x hx.1.1 hx.2.1.1 hx.2.2.1).continuousAt.continuousWithinAt
  obtain ⟨B,hB⟩ := compact.exists_bound_of_continuousOn continuous
  refine ⟨⟨max 0 B, le_max_left _ _⟩, fun x hx ↦ ?_⟩
  exact (hB x hx).trans (le_max_right _ _)

theorem core_solution_lipschitz_on_forward_Ico
    (p : Parameters) (hp : p.SmoothDomain) (hVf : 0 < p.vf)
    (hGlu : 0 < p.glu) (hOaa : 0 < p.oaa) (hCapacity : 0 ≤ p.vAspnat)
    (hExport : 0 < p.kExport) (hAkg : 0 < p.kAkg) (hNaa : 0 < p.kNaa)
    {solution : ℝ → State} {a b : ℝ} (upper : State)
    (hA : 0 ≤ (solution a).1) (hK : 0 ≤ (solution a).2.1) (hN : 0 ≤ (solution a).2.2)
    (hStartA : (solution a).1 ≤ upper.1) (hStartK : (solution a).2.1 ≤ upper.2.1)
    (hStartN : (solution a).2.2 ≤ upper.2.2)
    (hBoundA : p.vf / p.kExport ≤ upper.1) (hBoundK : p.vf / p.kAkg ≤ upper.2.1)
    (hBoundN : p.vAspnat / p.kNaa ≤ upper.2.2)
    (hd : ∀ t ∈ Ico a b, ∀ᶠ u in 𝓝 t, HasDerivAt solution (rhs p (solution u)) u) :
    ∃ C : ℝ≥0, (∀ x ∈ concentrationBox upper, ‖rhs p x‖₊ ≤ C) ∧
      LipschitzOnWith C solution (Ico a b) := by
  obtain ⟨C, hC⟩ := core_rhs_bounded_on_box p hp upper
  have hAt t (ht : t ∈ Ico a b) := (hd t ht).self_of_nhds
  refine ⟨C, hC, (convex_Ico a b).lipschitzOnWith_of_nnnorm_deriv_le
    (fun t ht ↦ (hAt t ht).differentiableAt) (fun t ht ↦ ?_)⟩
  rw [(hAt t ht).deriv]
  apply hC
  exact core_solution_bounded_on_Icc p hp hVf hGlu hOaa hCapacity
    hExport hAkg hNaa upper hA hK hN hStartA hStartK hStartN hBoundA hBoundK hBoundN
    (fun u hu ↦ hd u ⟨hu.1, hu.2.trans_lt ht.2⟩) t ⟨ht.1, le_rfl⟩

#print axioms core_rhs_bounded_on_box
#print axioms core_solution_lipschitz_on_forward_Ico

end Frontiers.RealCore

namespace Frontiers.RealCore

/-- A core trajectory contained in the concentration box has a finite
left limit at any finite endpoint of its half-open solution interval. -/
theorem core_finite_right_endpoint_limit (p : Parameters) (hp : p.SmoothDomain)
    {solution : ℝ → State} {a b : ℝ} (hab : a < b) (upper : State)
    (hbox : ∀ t ∈ Ico a b, solution t ∈ concentrationBox upper)
    (hd : ∀ t ∈ Ico a b, HasDerivAt solution (rhs p (solution t)) t) :
    ∃ limit ∈ concentrationBox upper, Tendsto solution (𝓝[Ico a b] b) (𝓝 limit) := by
  obtain ⟨C,hC⟩ := core_rhs_bounded_on_box p hp upper
  have hLip : LipschitzOnWith C solution (Ico a b) :=
    (convex_Ico a b).lipschitzOnWith_of_nnnorm_deriv_le
      (fun t ht ↦ (hd t ht).differentiableAt) (fun t ht ↦ by
        rw [(hd t ht).deriv]
        exact hC _ (hbox t ht))
  haveI : NeBot (𝓝[Ico a b] b) := right_nhdsWithin_Ico_neBot hab
  have hc : Cauchy (Filter.map solution (𝓝[Ico a b] b)) := by
    apply Metric.cauchy_iff.mpr
    refine ⟨inferInstance, fun ε hε ↦ ?_⟩
    let δ := ε / (2 * ((C : ℝ) + 1))
    have hden : 0 < 2 * ((C : ℝ) + 1) := by positivity
    have hδ : 0 < δ := div_pos hε hden
    let s := Metric.ball b δ ∩ Ico a b
    have hs : s ∈ 𝓝[Ico a b] b :=
      inter_mem (mem_nhdsWithin_of_mem_nhds (Metric.ball_mem_nhds b hδ)) self_mem_nhdsWithin
    refine ⟨solution '' s, show solution ⁻¹' (solution '' s) ∈ 𝓝[Ico a b] b from Filter.mem_of_superset hs (fun x hx ↦ mem_image_of_mem solution hx), ?_⟩
    rintro _ ⟨x, hx, rfl⟩ _ ⟨y, hy, rfl⟩
    have hxy : dist x y < 2 * δ := by
      have hx₁ : dist x b < δ := hx.1
      have hy₁ : dist y b < δ := hy.1
      linarith [dist_triangle_right x y b]
    have hδeq : δ * (2 * ((C : ℝ) + 1)) = ε := (eq_div_iff hden.ne').mp rfl
    have hbound := hLip.dist_le_mul x hx.2 y hy.2
    nlinarith [mul_nonneg C.coe_nonneg (sub_nonneg.mpr hxy.le)]
  obtain ⟨limit,hlim⟩ := CompleteSpace.complete hc
  have hclosed : IsClosed (concentrationBox upper) :=
    isClosed_Icc.prod (isClosed_Icc.prod isClosed_Icc)
  exact ⟨limit, hclosed.mem_of_tendsto hlim (Filter.mem_of_superset (self_mem_nhdsWithin : Ico a b ∈ 𝓝[Ico a b] b) hbox), hlim⟩

#print axioms core_finite_right_endpoint_limit

end Frontiers.RealCore

namespace Frontiers.RealCore

/-- Continuity and convergence of the derivative from the left give
the same derivative at the finite endpoint, taken from the left. -/
theorem core_left_derivative_of_limit {f df : ℝ → State} {a b : ℝ} {v : State}
    (hab : a < b) (hcont : ContinuousWithinAt f (Icc a b) b)
    (hd : ∀ t ∈ Ico a b, HasDerivAt f (df t) t)
    (hlim : Tendsto df (𝓝[Ico a b] b) (𝓝 v)) :
    HasDerivWithinAt f v (Ico a b) b := by
  rw [hasDerivWithinAt_iff_tendsto_slope' (by simp)]
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  have small : ∀ᶠ t in 𝓝[Ico a b] b, ‖df t - v‖ < ε / 2 := by
    simpa only [dist_eq_norm] using (Metric.tendsto_nhds.mp hlim (ε / 2) (by positivity))
  rw [eventually_nhdsWithin_iff] at small
  obtain ⟨δ,hδ,hsmall⟩ := Metric.eventually_nhds_iff_ball.mp small
  rw [eventually_nhdsWithin_iff]
  refine Metric.eventually_nhds_iff_ball.mpr ⟨δ,hδ,fun t ht htab ↦ ?_⟩
  let g := fun u : ℝ ↦ f u - u • v
  have hgt : ContinuousOn g (Icc t b) := by
    intro u hu
    have hua : a ≤ u := htab.1.trans hu.1
    rcases hu.2.eq_or_lt with rfl | hlt
    · exact (hcont.mono (Icc_subset_Icc_left htab.1)).sub
        (continuous_id.continuousWithinAt.smul continuousWithinAt_const)
    · exact (hd u ⟨hua,hlt⟩).continuousAt.continuousWithinAt.sub
        (continuous_id.continuousWithinAt.smul continuousWithinAt_const)
  have hgd (u : ℝ) (hu : u ∈ Ico t b) :
      HasDerivWithinAt g (df u - v) (Ici u) u := by
    have hlin : HasDerivAt (fun x : ℝ ↦ x • v) v u := by
      simpa using (hasDerivAt_id u).smul_const v
    exact ((hd u ⟨htab.1.trans hu.1,hu.2⟩).sub hlin).hasDerivWithinAt
  have hgb (u : ℝ) (hu : u ∈ Ico t b) : ‖df u - v‖ ≤ ε / 2 := by
    have hub : u ∈ Metric.ball b δ := by
      rw [Real.ball_eq_Ioo] at ht ⊢
      exact ⟨ht.1.trans_le hu.1, hu.2.trans (by linarith)⟩
    exact (hsmall u hub ⟨htab.1.trans hu.1,hu.2⟩).le
  have hn := norm_image_sub_le_of_norm_deriv_right_le_segment hgt hgd hgb b
    ⟨htab.2.le,le_rfl⟩
  have hpos : 0 < b-t := sub_pos.mpr htab.2
  have hrewrite : slope f b t - v = (b - t)⁻¹ • (g b - g t) := by
    change (t-b)⁻¹ • (f t - f b) - v = _
    have he : (t-b)⁻¹ = -(b-t)⁻¹ := by rw [← inv_neg]; congr 1; ring
    calc
      (t-b)⁻¹ • (f t - f b) - v =
          (b-t)⁻¹ • (f b - f t) - (b-t)⁻¹ • ((b-t) • v) := by
        rw [he, neg_smul, ← smul_neg, neg_sub, smul_smul, inv_mul_cancel₀ hpos.ne', one_smul]
      _ = _ := by
        rw [← smul_sub]
        congr 1
        simp only [g, sub_smul]
        abel
  rw [dist_eq_norm, hrewrite, norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hpos)]
  calc
    (b-t)⁻¹ * ‖g b - g t‖ ≤ (b-t)⁻¹ * (ε / 2 * (b-t)) :=
      mul_le_mul_of_nonneg_left hn (inv_nonneg.mpr hpos.le)
    _ = ε / 2 := by field_simp
    _ < ε := by linarith

#print axioms core_left_derivative_of_limit

end Frontiers.RealCore

namespace Frontiers.RealCore

theorem core_left_endpoint_matches_rhs (p : Parameters) (hp : p.SmoothDomain)
    {solution : ℝ → State} {a b : ℝ} (hab : a < b) (upper : State)
    (hbox : ∀ t ∈ Ico a b, solution t ∈ concentrationBox upper)
    (hd : ∀ t ∈ Ico a b, HasDerivAt solution (rhs p (solution t)) t) :
    ∃ limit ∈ concentrationBox upper, Tendsto solution (𝓝[Ico a b] b) (𝓝 limit) ∧
      HasDerivWithinAt (Function.update solution b limit) (rhs p limit) (Ico a b) b := by
  obtain ⟨limit, hlimBox, hlim⟩ := core_finite_right_endpoint_limit p hp hab upper hbox hd
  let f := Function.update solution b limit
  have heq : EqOn f solution (Ico a b) :=
    fun t ht ↦ Function.update_of_ne ht.2.ne ..
  have hagree : f =ᶠ[𝓝[Ico a b] b] solution := heq.eventuallyEq_of_mem self_mem_nhdsWithin
  have hfb : f b = limit := Function.update_self ..
  have hi : Icc a b \ {b} = Ico a b := by
    ext x
    simp only [mem_diff, mem_Icc, mem_singleton_iff, mem_Ico]
    constructor
    · exact fun ⟨⟨hxa,hxb⟩, hne⟩ ↦ ⟨hxa,hxb.lt_of_ne hne⟩
    · exact fun ⟨hxa,hxb⟩ ↦ ⟨⟨hxa,hxb.le⟩,hxb.ne⟩
  have hcont : ContinuousWithinAt f (Icc a b) b := by
    rw [← continuousWithinAt_diff_self, hi]
    change Tendsto f _ (𝓝 (f b))
    rw [hfb]
    exact hlim.congr' hagree.symm
  have hdf : ∀ t ∈ Ico a b, HasDerivAt f (rhs p (solution t)) t := by
    intro t ht
    apply (hd t ht).congr_of_eventuallyEq
    filter_upwards [eventually_ne_nhds ht.2.ne] with u hu
    exact Function.update_of_ne hu ..
  have hR := (core_rhs_contDiffAt p hp limit hlimBox.1.1 hlimBox.2.1.1 hlimBox.2.2.1).continuousAt
  exact ⟨limit,hlimBox,hlim,core_left_derivative_of_limit hab hcont hdf (hR.tendsto.comp hlim)⟩

#print axioms core_left_endpoint_matches_rhs

end Frontiers.RealCore

namespace Frontiers.RealCore

theorem core_extend_past_finite_endpoint (p : Parameters) (hp : p.SmoothDomain)
    {solution : ℝ → State} {a b : ℝ} (hab : a < b) (upper : State)
    (hbox : ∀ t ∈ Ico a b, solution t ∈ concentrationBox upper)
    (hd : ∀ t ∈ Ico a b, HasDerivAt solution (rhs p (solution t)) t) :
    ∃ extension : ℝ → State, EqOn extension solution (Iio b) ∧ ∃ ε > (0 : ℝ),
      ∀ t ∈ Ioo a (b + ε), HasDerivAt extension (rhs p (extension t)) t := by
  classical
  obtain ⟨limit, hlimBox, _, hleft⟩ := core_left_endpoint_matches_rhs p hp hab upper hbox hd
  obtain ⟨next, hnext, ε, hε, hright⟩ := core_local_solution_exists p hp limit
    hlimBox.1.1 hlimBox.2.1.1 hlimBox.2.2.1 b
  let extension := (Iio b).piecewise solution next
  have heq : EqOn extension solution (Iio b) :=
    fun t ht ↦ piecewise_eq_of_mem (Iio b) solution next ht
  have heqb : extension b = limit := by simpa [extension, piecewise, mem_Iio] using hnext
  refine ⟨extension,heq,ε,hε,fun t ht ↦ ?_⟩
  rcases lt_trichotomy t b with hlt | he | hgt
  · have hEv : extension =ᶠ[𝓝 t] solution := by
      filter_upwards [Iio_mem_nhds hlt] with u hu
      exact piecewise_eq_of_mem (Iio b) solution next hu
    simpa only [hEv.self_of_nhds] using (hd t ⟨ht.1.le,hlt⟩).congr_of_eventuallyEq hEv
  · subst t
    rw [heqb, hasDerivAt_iff_tendsto_slope_left_right]
    constructor
    · have hEq : EqOn extension (Function.update solution b limit) (Ico a b) := by
        intro u hu
        rw [heq hu.2, Function.update_of_ne hu.2.ne]
      have hLeft : HasDerivWithinAt extension (rhs p limit) (Ico a b) b :=
        hleft.congr hEq (by simpa using heqb)
      rw [hasDerivWithinAt_iff_tendsto_slope' (by simp), nhdsWithin_Ico_eq_nhdsLT hab] at hLeft
      exact hLeft
    · have hr := hright b ⟨by linarith,by linarith⟩
      rw [hnext] at hr
      have hr' : HasDerivWithinAt extension (rhs p limit) (Ioi b) b :=
        hr.hasDerivWithinAt.congr (fun u hu ↦ piecewise_eq_of_notMem (Iio b) solution next
          (show u ∉ Iio b from not_lt_of_ge (show b < u from hu).le)) (heqb.trans hnext.symm)
      exact (hasDerivWithinAt_iff_tendsto_slope' (by simp)).mp hr'
  · have hEv : extension =ᶠ[𝓝 t] next := by
      filter_upwards [Ioi_mem_nhds hgt] with u hu
      exact piecewise_eq_of_notMem (Iio b) solution next (show u ∉ Iio b from not_lt_of_ge (show b < u from hu).le)
    simpa only [hEv.self_of_nhds] using
      (hright t ⟨by linarith,ht.2⟩).congr_of_eventuallyEq hEv

#print axioms core_extend_past_finite_endpoint

end Frontiers.RealCore

namespace Frontiers.RealCore

/-- Local uniqueness propagates across the shared forward interval
as long as the trajectory stays in the smooth concentration domain. -/
theorem core_solutions_eq_on_forward_Ico (p : Parameters) (hp : p.SmoothDomain)
    {a b : ℝ} {f g : ℝ → State} (hstart : f a = g a)
    (hn : ∀ t ∈ Ico a b, 0 ≤ (f t).1 ∧ 0 ≤ (f t).2.1 ∧ 0 ≤ (f t).2.2)
    (hf : ∀ t ∈ Ico a b, ∀ᶠ u in 𝓝 t, HasDerivAt f (rhs p (f u)) u)
    (hg : ∀ t ∈ Ico a b, ∀ᶠ u in 𝓝 t, HasDerivAt g (rhs p (g u)) u) :
    EqOn f g (Ico a b) := by
  intro t ht
  let S : Set ℝ := {u | f u = g u}
  have hsub : Icc a t ⊆ Ico a b := fun _ hu ↦ ⟨hu.1, hu.2.trans_lt ht.2⟩
  have hfc : ContinuousOn f (Icc a t) := fun u hu ↦
    (Filter.Eventually.self_of_nhds (hf u (hsub hu))).continuousAt.continuousWithinAt
  have hgc : ContinuousOn g (Icc a t) := fun u hu ↦
    (Filter.Eventually.self_of_nhds (hg u (hsub hu))).continuousAt.continuousWithinAt
  have hclosed : IsClosed (S ∩ Icc a t) := by
    simpa only [S, inter_comm] using isClosed_Icc.isClosed_eq hfc hgc
  have hS : Icc a t ⊆ S :=
    hclosed.Icc_subset_of_forall_mem_nhdsWithin hstart fun u hu ↦ by
      have huab : u ∈ Ico a b := hsub ⟨hu.2.1,hu.2.2.le⟩
      obtain ⟨ha,hk,hna⟩ := hn u huab
      have heq := core_local_solution_unique p hp (f u) ha hk hna rfl hu.1.symm
        (hf u huab) (hg u huab)
      exact heq.filter_mono nhdsWithin_le_nhds
  exact hS ⟨ht.1, le_rfl⟩

#print axioms core_solutions_eq_on_forward_Ico

end Frontiers.RealCore

namespace Frontiers.RealCore

/-- The fixed-boundary core admits a bounded solution for all forward times
when the three removal coefficients are positive. -/
theorem core_global_forward_solution_exists
    (p : Parameters) (hp : p.SmoothDomain) (hVf : 0 < p.vf)
    (hGlu : 0 < p.glu) (hOaa : 0 < p.oaa) (hCapacity : 0 ≤ p.vAspnat)
    (hExport : 0 < p.kExport) (hAkg : 0 < p.kAkg) (hNaa : 0 < p.kNaa)
    (a : ℝ) (x upper : State)
    (hx : x ∈ concentrationBox upper)
    (hBoundA : p.vf / p.kExport ≤ upper.1) (hBoundK : p.vf / p.kAkg ≤ upper.2.1)
    (hBoundN : p.vAspnat / p.kNaa ≤ upper.2.2) :
    ∃ f : ℝ → State, f a = x ∧ ∀ t ≥ a,
      f t ∈ concentrationBox upper ∧ HasDerivAt f (rhs p (f t)) t := by
  classical
  let Reach : Set ℝ := {b | a < b ∧ ∃ f : ℝ → State, f a = x ∧
    ∀ t ∈ Ico a b, ∀ᶠ u in 𝓝 t, HasDerivAt f (rhs p (f u)) u}
  obtain ⟨f₀, h₀, ε, hε, hsol₀⟩ :=
    core_local_solution_exists p hp x hx.1.1 hx.2.1.1 hx.2.2.1 a
  have hb₀ : a + ε ∈ Reach := by
    refine ⟨by linarith, f₀,h₀,fun t ht ↦ ?_⟩
    exact (eventually_mem_set.mpr (Ioo_mem_nhds (by linarith [ht.1]) ht.2)).mono
      (fun u hu ↦ hsol₀ u hu)
  have bounded {b : ℝ} {f : ℝ → State} (hstart : f a = x)
      (hd : ∀ t ∈ Ico a b, ∀ᶠ u in 𝓝 t, HasDerivAt f (rhs p (f u)) u)
      {t : ℝ} (ht : t ∈ Ico a b) : f t ∈ concentrationBox upper := by
    exact core_solution_bounded_on_Icc p hp hVf hGlu hOaa hCapacity hExport hAkg hNaa upper
      (by simpa [hstart] using hx.1.1) (by simpa [hstart] using hx.2.1.1)
      (by simpa [hstart] using hx.2.2.1) (by simpa [hstart] using hx.1.2)
      (by simpa [hstart] using hx.2.1.2) (by simpa [hstart] using hx.2.2.2)
      hBoundA hBoundK hBoundN (fun u hu ↦ hd u ⟨hu.1, hu.2.trans_lt ht.2⟩) t ⟨ht.1,le_rfl⟩
  let fB (b : ℝ) (hb : b ∈ Reach) : ℝ → State := Classical.choose hb.2
  have fBstart (b : ℝ) (hb : b ∈ Reach) : fB b hb a = x := (Classical.choose_spec hb.2).1
  have fBderiv (b : ℝ) (hb : b ∈ Reach) :
      ∀ t ∈ Ico a b, ∀ᶠ u in 𝓝 t, HasDerivAt (fB b hb) (rhs p (fB b hb u)) u :=
    (Classical.choose_spec hb.2).2
  have overlap {b c : ℝ} (hb : b ∈ Reach) (hc : c ∈ Reach)
      {u : ℝ} (hu : a ≤ u) (hub : u < b) (huc : u < c) : fB b hb u = fB c hc u := by
    have h := core_solutions_eq_on_forward_Ico p hp (a := a) (b := min b c)
      ((fBstart b hb).trans (fBstart c hc).symm)
      (fun t ht ↦ by
        have hbox := bounded (fBstart b hb) (fBderiv b hb) ⟨ht.1, ht.2.trans_le (min_le_left _ _)⟩
        exact ⟨hbox.1.1,hbox.2.1.1,hbox.2.2.1⟩)
      (fun t ht ↦ fBderiv b hb t ⟨ht.1,ht.2.trans_le (min_le_left _ _)⟩)
      (fun t ht ↦ fBderiv c hc t ⟨ht.1,ht.2.trans_le (min_le_right _ _)⟩)
    exact h ⟨hu,lt_min hub huc⟩
  let f (t : ℝ) : State :=
    if h : a ≤ t ∧ ∃ b ∈ Reach, t < b then
      fB (Classical.choose h.2) (Classical.choose_spec h.2).1 t
    else f₀ t
  have f_eq {b : ℝ} (hb : b ∈ Reach) :
      EqOn f (fB b hb) (Ico a b) := by
    intro t ht
    have h : a ≤ t ∧ ∃ c ∈ Reach, t < c := ⟨ht.1, b,hb,ht.2⟩
    simp only [f,dif_pos h]
    exact overlap (Classical.choose_spec h.2).1 hb ht.1 (Classical.choose_spec h.2).2 ht.2
  have fstart : f a = x := (f_eq hb₀ ⟨le_rfl,by linarith⟩).trans (fBstart _ hb₀)
  have f_at_start : ∀ᶠ u in 𝓝 a, HasDerivAt f (rhs p (f u)) u := by
    have hf₀eq : EqOn f f₀ (Ico a (a+ε)) := by
      have same := core_solutions_eq_on_forward_Ico p hp ((fBstart _ hb₀).trans h₀.symm)
        (fun t ht ↦ by
          have hbox := bounded (fBstart _ hb₀) (fBderiv _ hb₀) ht
          exact ⟨hbox.1.1,hbox.2.1.1,hbox.2.2.1⟩)
        (fBderiv _ hb₀) (fun t ht ↦
          (eventually_mem_set.mpr (Ioo_mem_nhds (by linarith [ht.1]) ht.2)).mono
            (fun u hu ↦ hsol₀ u hu))
      exact fun t ht ↦ (f_eq hb₀ ht).trans (same ht)
    have hEq : f =ᶠ[𝓝 a] f₀ := by
      filter_upwards [Iio_mem_nhds (show a < a+ε by linarith)] with t ht
      by_cases ha : a ≤ t
      · exact hf₀eq ⟨ha,ht⟩
      · simp [f, ha]
    filter_upwards [hEq.eventuallyEq_nhds,
      eventually_mem_set.mpr (Ioo_mem_nhds (show a-ε<a by linarith) (show a<a+ε by linarith))]
      with t hloc ht
    simpa only [hloc.self_of_nhds] using (hsol₀ t ht).congr_of_eventuallyEq hloc
  have fderiv {b t : ℝ} (hb : b ∈ Reach) (ht : t ∈ Ico a b) :
      ∀ᶠ u in 𝓝 t, HasDerivAt f (rhs p (f u)) u := by
    rcases ht.1.eq_or_lt with h | h
    · simpa [← h] using f_at_start
    · have hEq : f =ᶠ[𝓝 t] fB b hb :=
        (f_eq hb).eventuallyEq_of_mem (mem_of_superset (Ioo_mem_nhds h ht.2) Ioo_subset_Ico_self)
      filter_upwards [hEq.eventuallyEq_nhds, fBderiv b hb t ht] with u heq hderiv
      simpa only [heq.self_of_nhds] using hderiv.congr_of_eventuallyEq heq
  have hUnbounded : ¬ BddAbove Reach := by
    intro hBounded
    let b := sSup Reach
    have hNonempty : Reach.Nonempty := ⟨_,hb₀⟩
    have hab : a < b := hb₀.1.trans_le (le_csSup hBounded hb₀)
    have reachBefore (t : ℝ) (ht : t ∈ Ico a b) : ∃ c ∈ Reach, t < c :=
      exists_lt_of_lt_csSup hNonempty ht.2
    have hD t (ht : t ∈ Ico a b) :
        ∀ᶠ u in 𝓝 t, HasDerivAt f (rhs p (f u)) u := by
      obtain ⟨c,hc,htc⟩ := reachBefore t ht
      exact fderiv hc ⟨ht.1,htc⟩
    obtain ⟨extension,hEq,δ,hδ,hgood⟩ := core_extend_past_finite_endpoint p hp hab upper
      (fun t ht ↦ bounded fstart hD ht) (fun t ht ↦ (hD t ht).self_of_nhds)
    have hNext : b + δ ∈ Reach := by
      refine ⟨by linarith,extension,(hEq hab).trans fstart,fun t ht ↦ ?_⟩
      rcases ht.1.eq_or_lt with h | h
      · subst t
        have hnear := hEq.eventuallyEq_of_mem (Iio_mem_nhds hab)
        filter_upwards [hnear.eventuallyEq_nhds, f_at_start] with u heq hu
        simpa only [heq.self_of_nhds] using hu.congr_of_eventuallyEq heq
      · exact (eventually_mem_set.mpr (Ioo_mem_nhds h ht.2)).mono (fun u hu ↦ hgood u hu)
    exact (not_lt_of_ge (le_csSup hBounded hNext)) (by linarith)
  refine ⟨f,fstart,fun t ht ↦ ?_⟩
  obtain ⟨b,hb,htb⟩ := not_bddAbove_iff.mp hUnbounded t
  exact ⟨bounded fstart (fun _ hu ↦ fderiv hb hu) ⟨ht,htb⟩,(fderiv hb ⟨ht,htb⟩).self_of_nhds⟩

#print axioms core_global_forward_solution_exists

end Frontiers.RealCore

namespace Frontiers.RealCore

theorem core_rhs_lipschitz_on_box (p : Parameters) (hp : p.SmoothDomain) (upper : State) :
    ∃ C, LipschitzOnWith C (rhs p) (concentrationBox upper) := by
  have hSmooth : ContDiffOn ℝ 1 (rhs p) (concentrationBox upper) :=
    fun x hx ↦ (core_rhs_contDiffAt p hp x hx.1.1 hx.2.1.1 hx.2.2.1).contDiffWithinAt
  exact hSmooth.exists_lipschitzOnWith (by decide)
    ((convex_Icc ..).prod ((convex_Icc ..).prod (convex_Icc ..)))
    (isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc))

/-- Uniqueness on the full forward domain allows a one-sided
ODE derivative at the initial time. -/
theorem core_forward_solution_unique_in_box (p : Parameters) (hp : p.SmoothDomain)
    (upper : State) {a : ℝ} {f g : ℝ → State} (hstart : f a = g a)
    (hf : ∀ t ≥ a, f t ∈ concentrationBox upper ∧
      HasDerivWithinAt f (rhs p (f t)) (Ici a) t)
    (hg : ∀ t ≥ a, g t ∈ concentrationBox upper ∧
      HasDerivWithinAt g (rhs p (g t)) (Ici a) t) :
    EqOn f g (Ici a) := by
  obtain ⟨K,hK⟩ := core_rhs_lipschitz_on_box p hp upper
  intro t ht
  have heq : EqOn f g (Icc a t) := ODE_solution_unique_of_mem_Icc_right
    (v := fun _ ↦ rhs p) (s := fun _ ↦ concentrationBox upper)
    (K := K) (fun _ _ ↦ hK)
    (fun u hu ↦ (hf u hu.1).2.continuousWithinAt.mono Icc_subset_Ici_self)
    (fun u hu ↦ (hf u hu.1).2.mono (Ici_subset_Ici.mpr hu.1))
    (fun u hu ↦ (hf u hu.1).1)
    (fun u hu ↦ (hg u hu.1).2.continuousWithinAt.mono Icc_subset_Ici_self)
    (fun u hu ↦ (hg u hu.1).2.mono (Ici_subset_Ici.mpr hu.1))
    (fun u hu ↦ (hg u hu.1).1) hstart
  exact heq ⟨ht,le_rfl⟩

noncomputable def referenceParameters : Parameters where
  glu := 10
  oaa := 0.000160
  acetylCoA := 0.014
  coASH := 0.026
  vf := 1615
  keq := 6.6
  kmGlu := 8.9
  kmOaa := 0.050
  kmAspAat := 2
  kmAkg := 0.64
  vAspnat := 29
  kmAspAspnat := 0.580
  kmAcetylCoA := 0.058
  ic50Naa := 0.850
  ic50CoASH := 0.420
  kExport := 1
  kAkg := 2
  kNaa := 0.01

private theorem referenceSmoothDomain : referenceParameters.SmoothDomain := by
  constructor <;> norm_num [referenceParameters]

noncomputable def referenceInitial : State := (0.050, 0.050, 0.010)

noncomputable def referenceUpper : State := (1615, 807.5, 2900)

theorem native_reference_global_forward_solution :
    ∃ f : ℝ → State, f 0 = referenceInitial ∧ ∀ t ≥ 0,
      f t ∈ concentrationBox referenceUpper ∧
        HasDerivAt f (rhs referenceParameters (f t)) t := by
  apply core_global_forward_solution_exists referenceParameters referenceSmoothDomain
  all_goals norm_num [referenceParameters, referenceInitial, referenceUpper,
    concentrationBox, mem_prod, mem_Icc]

#print axioms core_rhs_lipschitz_on_box
#print axioms core_forward_solution_unique_in_box
#print axioms native_reference_global_forward_solution

end Frontiers.RealCore

namespace Frontiers.RealCore

private theorem aspnat_order (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vAspnat) (x y : State) (ha : 0 ≤ x.1) (haa : x.1 ≤ y.1)
    (hn : 0 ≤ y.2.2) (hnn : y.2.2 ≤ x.2.2) : aspnat p x ≤ aspnat p y := by
  have ha₂ := ha.trans haa
  have hn₁ := hn.trans hnn
  have hAspK := hp.kmAspAspnat_pos
  have hNaaK := hp.ic50Naa_pos
  have hac := hp.acetylCoA_nonneg
  have hco := hp.coASH_nonneg
  have hAcK := hp.kmAcetylCoA_pos
  have hCoK := hp.ic50CoASH_pos
  have hAsp : x.1 / (p.kmAspAspnat + x.1) ≤ y.1 / (p.kmAspAspnat + y.1) := by
    apply (div_le_div_iff₀ (by positivity) (by positivity)).2
    nlinarith [mul_le_mul_of_nonneg_left haa hAspK.le]
  have hNaa : 1 / (1 + x.2.2 / p.ic50Naa) ≤ 1 / (1 + y.2.2 / p.ic50Naa) := by
    apply (div_le_div_iff₀ (by positivity) (by positivity)).2
    simpa using add_le_add_left (div_le_div_of_nonneg_right hnn hNaaK.le) 1
  unfold aspnat
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  apply mul_le_mul _ hNaa (by positivity) (by positivity)
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hAsp hv) (by positivity)

private theorem aat_order_in_forward_regime (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vf) (x y : State) (ha : 0 ≤ x.1) (hk : 0 ≤ x.2.1)
    (haa : x.1 ≤ y.1) (hkk : x.2.1 ≤ y.2.1) (hy : 0 ≤ aat p y) :
    aat p y ≤ aat p x := by
  have ha₂ := ha.trans haa
  have hk₂ := hk.trans hkk
  have hg := hp.glu_nonneg
  have ho := hp.oaa_nonneg
  have hG := hp.kmGlu_pos
  have hO := hp.kmOaa_pos
  have hA := hp.kmAspAat_pos
  have hK := hp.kmAkg_pos
  have hE := hp.keq_pos
  let num := fun z : State ↦ p.vf * p.glu * p.oaa / (p.kmGlu * p.kmOaa) -
    reverseCapacity p * z.1 * z.2.1 / (p.kmAkg * p.kmAspAat)
  let den := fun z : State ↦ (1 + p.glu / p.kmGlu + z.1 / p.kmAspAat) *
    (1 + p.oaa / p.kmOaa + z.2.1 / p.kmAkg)
  have hdx : 0 < den x := by dsimp [den]; positivity
  have hdy : 0 < den y := by dsimp [den]; positivity
  have hd : den x ≤ den y := by
    dsimp [den]
    apply mul_le_mul (add_le_add_right (div_le_div_of_nonneg_right haa hA.le) _)
      (add_le_add_right (div_le_div_of_nonneg_right hkk hK.le) _) <;> positivity
  have hrc : 0 ≤ reverseCapacity p := by unfold reverseCapacity; positivity
  have hnum : num y ≤ num x := by
    dsimp [num]
    apply sub_le_sub_left
    exact div_le_div_of_nonneg_right
      (mul_le_mul (mul_le_mul_of_nonneg_left haa hrc) hkk hk (mul_nonneg hrc ha₂)) (by positivity)
  have hyn : 0 ≤ num y := by
    change 0 ≤ num y / den y at hy
    simpa only [zero_mul] using (le_div_iff₀ hdy).1 hy
  change num y / den y ≤ num x / den x
  exact (div_le_div_iff₀ hdy hdx).2
    ((mul_le_mul_of_nonneg_left hd hyn).trans (mul_le_mul_of_nonneg_right hnum hdy.le))

structure NonnegativeSteady (p : Parameters) (x : State) : Prop where
  asp_nonneg : 0 ≤ x.1
  akg_nonneg : 0 ≤ x.2.1
  naa_nonneg : 0 ≤ x.2.2
  asp_balance : aat p x = aspnat p x + p.kExport * x.1
  akg_balance : aat p x = p.kAkg * x.2.1
  naa_balance : aspnat p x = p.kNaa * x.2.2

theorem core_real_steady_state_unique (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vf) (hc : 0 ≤ p.vAspnat)
    (he : 0 < p.kExport) (hk : 0 < p.kAkg) (hn : 0 < p.kNaa)
    {x y : State} (sx : NonnegativeSteady p x) (sy : NonnegativeSteady p y) : x = y := by
  have naaOrder {u v : State} (su : NonnegativeSteady p u) (sv : NonnegativeSteady p v)
      (h : u.1 ≤ v.1) : u.2.2 ≤ v.2.2 := by
    by_contra! bad
    have hs := aspnat_order p hp hc u v su.asp_nonneg h sv.naa_nonneg bad.le
    rw [su.naa_balance,sv.naa_balance] at hs
    exact (not_le_of_gt (mul_lt_mul_of_pos_left bad hn)) hs
  have noAspLt {u v : State} (su : NonnegativeSteady p u) (sv : NonnegativeSteady p v) :
      ¬ u.1 < v.1 := by
    intro ha
    have hN := mul_le_mul_of_nonneg_left (naaOrder su sv ha.le) hn.le
    have hE := mul_lt_mul_of_pos_left ha he
    have hJ : aat p u < aat p v := by
      rw [su.asp_balance,sv.asp_balance,su.naa_balance,sv.naa_balance]
      linarith
    have hK : u.2.1 < v.2.1 := by
      rw [su.akg_balance,sv.akg_balance] at hJ
      exact (mul_lt_mul_iff_right₀ hk).1 hJ
    have hforward : 0 ≤ aat p v := sv.akg_balance ▸ mul_nonneg hk.le sv.akg_nonneg
    exact (not_le_of_gt hJ) (aat_order_in_forward_regime p hp hv u v
      su.asp_nonneg su.akg_nonneg ha.le hK.le hforward)
  have ha : x.1 = y.1 := le_antisymm (le_of_not_gt (noAspLt sy sx)) (le_of_not_gt (noAspLt sx sy))
  have hN : x.2.2 = y.2.2 := le_antisymm (naaOrder sx sy ha.le) (naaOrder sy sx ha.ge)
  have hJ : aat p x = aat p y := by
    rw [sx.asp_balance,sy.asp_balance,sx.naa_balance,sy.naa_balance,ha,hN]
  have hK : x.2.1 = y.2.1 := by
    rw [sx.akg_balance,sy.akg_balance] at hJ
    exact (mul_right_inj' hk.ne').1 hJ
  exact Prod.ext ha (Prod.ext hK hN)

#print axioms core_real_steady_state_unique

end Frontiers.RealCore

namespace Frontiers.RealCore

private noncomputable def uninhibitedNaa (p : Parameters) (a : ℝ) : ℝ :=
  p.vAspnat * (a / (p.kmAspAspnat + a)) *
    (p.acetylCoA / (p.kmAcetylCoA + p.acetylCoA)) * (1 / (1 + p.coASH / p.ic50CoASH))

private noncomputable def steadyNaa (p : Parameters) (a : ℝ) : ℝ :=
  (Real.sqrt (p.ic50Naa ^ 2 + 4 * p.ic50Naa * uninhibitedNaa p a / p.kNaa) - p.ic50Naa) / 2

private noncomputable def steadyCandidate (p : Parameters) (a : ℝ) : State :=
  (a, (p.kNaa * steadyNaa p a + p.kExport * a) / p.kAkg, steadyNaa p a)

private theorem steadyNaa_properties (p : Parameters) (hp : p.SmoothDomain)
    (hc : 0 ≤ p.vAspnat) (hn : 0 < p.kNaa) (a : ℝ) (ha : 0 ≤ a) :
    0 ≤ steadyNaa p a ∧ aspnat p (steadyCandidate p a) = p.kNaa * steadyNaa p a := by
  have hi := hp.ic50Naa_pos
  have hac := hp.acetylCoA_nonneg
  have hco := hp.coASH_nonneg
  have hka := hp.kmAspAspnat_pos
  have hkc := hp.kmAcetylCoA_pos
  have hic := hp.ic50CoASH_pos
  have hs : 0 ≤ uninhibitedNaa p a := by unfold uninhibitedNaa; positivity
  let d := p.ic50Naa ^ 2 + 4 * p.ic50Naa * uninhibitedNaa p a / p.kNaa
  have hd : p.ic50Naa ^ 2 ≤ d := le_add_of_nonneg_right (by positivity)
  have hroot : p.ic50Naa ≤ Real.sqrt d := by
    simpa [Real.sqrt_sq hi.le] using Real.sqrt_le_sqrt hd
  have hN : 0 ≤ steadyNaa p a := div_nonneg (sub_nonneg.mpr hroot) (by norm_num)
  have hsq := Real.sq_sqrt ((sq_nonneg p.ic50Naa).trans hd)
  have hquad : steadyNaa p a * (p.ic50Naa + steadyNaa p a) =
      p.ic50Naa * uninhibitedNaa p a / p.kNaa := by
    change ((Real.sqrt d - p.ic50Naa) / 2) *
      (p.ic50Naa + (Real.sqrt d - p.ic50Naa) / 2) = _
    calc
      _ = ((Real.sqrt d) ^ 2 - p.ic50Naa ^ 2) / 4 := by ring
      _ = _ := by rw [hsq]; dsimp [d]; ring
  refine ⟨hN, ?_⟩
  change p.vAspnat * (a / (p.kmAspAspnat + a)) *
    (p.acetylCoA / (p.kmAcetylCoA + p.acetylCoA)) *
    (1 / (1 + steadyNaa p a / p.ic50Naa)) * (1 / (1 + p.coASH / p.ic50CoASH)) = _
  rw [show p.vAspnat * (a / (p.kmAspAspnat + a)) *
    (p.acetylCoA / (p.kmAcetylCoA + p.acetylCoA)) *
    (1 / (1 + steadyNaa p a / p.ic50Naa)) * (1 / (1 + p.coASH / p.ic50CoASH)) =
    uninhibitedNaa p a / (1 + steadyNaa p a / p.ic50Naa) by
      unfold uninhibitedNaa
      rw [div_eq_mul_inv, one_div]
      ring]
  apply (div_eq_iff (by positivity)).2
  have hmul := (eq_div_iff hn.ne').1 hquad
  apply (mul_right_inj' hi.ne').1
  field_simp
  nlinarith

theorem core_real_steady_state_exists (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vf) (hc : 0 ≤ p.vAspnat)
    (he : 0 < p.kExport) (hk : 0 < p.kAkg) (hn : 0 < p.kNaa) :
    ∃ x : State, NonnegativeSteady p x := by
  let upper := p.vf / p.kExport
  let residual := fun a : ℝ ↦ aat p (steadyCandidate p a) -
    (p.kNaa * steadyNaa p a + p.kExport * a)
  have hU : 0 ≤ upper := div_nonneg hv he.le
  have hNonneg (a : ℝ) (ha : 0 ≤ a) : 0 ≤ (steadyCandidate p a).2.1 := by
    have hN := (steadyNaa_properties p hp hc hn a ha).1
    unfold steadyCandidate
    positivity
  have hcont : ContinuousOn residual (Icc 0 upper) := by
    intro a ha
    have hN := (steadyNaa_properties p hp hc hn a ha.1).1
    have hAsp : 0 ≤ a := ha.1
    have hA := hp.kmAspAspnat_pos
    have hAc := hp.kmAcetylCoA_pos
    have hAc₀ := hp.acetylCoA_nonneg
    have hCo := hp.ic50CoASH_pos
    have hCo₀ := hp.coASH_nonneg
    have hCand : ContinuousAt (steadyCandidate p) a := by
      unfold steadyCandidate steadyNaa uninhibitedNaa
      fun_prop (disch := positivity)
    have hAat : ContinuousAt (fun z ↦ aat p (steadyCandidate p z)) a := by
      have h := core_rhs_contDiffAt p hp (steadyCandidate p a) hAsp (hNonneg a hAsp) hN
      have hPos := (h.continuousAt.comp hCand).snd.fst
      have hLin : ContinuousAt (fun z ↦ p.kAkg * (steadyCandidate p z).2.1) a :=
        continuousAt_const.mul hCand.snd.fst
      convert hPos.add hLin using 1
      ext z
      simp [rhs]
    exact (hAat.sub (by
      change ContinuousAt (fun z ↦ p.kNaa * (steadyCandidate p z).2.2 + p.kExport * z) a
      exact (continuousAt_const.mul hCand.snd.snd).add
        (continuousAt_const.mul continuousAt_id))).continuousWithinAt
  have hzero : steadyNaa p 0 = 0 := by
    unfold steadyNaa uninhibitedNaa
    simp [Real.sqrt_sq hp.ic50Naa_pos.le]
  have hlo : 0 ≤ residual 0 := by
    have hg := hp.glu_nonneg
    have ho := hp.oaa_nonneg
    have hG := hp.kmGlu_pos
    have hO := hp.kmOaa_pos
    dsimp [residual, steadyCandidate, aat]
    simp [hzero]
    positivity
  have hhi : residual upper ≤ 0 := by
    have hN := (steadyNaa_properties p hp hc hn upper hU).1
    have hA := core_aat_le_forward_capacity p hp hv (steadyCandidate p upper) hU (hNonneg upper hU)
    have hB : p.kExport * upper = p.vf := by
      unfold upper
      field_simp
    dsimp [residual]
    linarith [mul_nonneg hn.le hN]
  obtain ⟨a,ha,hroot⟩ := intermediate_value_Icc' hU hcont (show 0 ∈ Icc (residual upper) (residual 0) from ⟨hhi,hlo⟩)
  have hA : aat p (steadyCandidate p a) = p.kNaa * steadyNaa p a + p.kExport * a :=
    sub_eq_zero.mp hroot
  obtain ⟨hN,hNB⟩ := steadyNaa_properties p hp hc hn a ha.1
  refine ⟨steadyCandidate p a,ha.1,hNonneg a ha.1,hN, ?_, ?_,hNB⟩
  · simpa only [hNB] using hA
  · rw [hA]
    change _ = p.kAkg * ((_ + _) / p.kAkg)
    field_simp

#print axioms core_real_steady_state_exists

end Frontiers.RealCore

namespace Frontiers.RealCore

private theorem scalar_derivative_limit_eq_zero {f g : ℝ → ℝ} {a l r : ℝ}
    (hf : Tendsto f atTop (𝓝 l)) (hg : Tendsto g atTop (𝓝 r))
    (hd : ∀ t ≥ a, HasDerivAt f (g t) t) : r = 0 := by
  by_contra hr
  have hpos : 0 < |r| := abs_pos.mpr hr
  let ε := |r| / 4
  have hε : 0 < ε := by dsimp [ε]; positivity
  obtain ⟨T, hT⟩ := Metric.tendsto_atTop.1 hf ε hε
  obtain ⟨U, hU⟩ := Metric.tendsto_atTop.1 hg ε hε
  let b := max a (max T U)
  have hab : a ≤ b := le_max_left ..
  have hTb : T ≤ b := (le_max_left T U).trans (le_max_right a _)
  have hUb : U ≤ b := (le_max_right T U).trans (le_max_right a _)
  have hb : b < b + 1 := by linarith
  obtain ⟨c, hc, hslope⟩ := exists_deriv_eq_slope f hb
    (fun t ht ↦ (hd t (hab.trans ht.1)).continuousAt.continuousWithinAt)
    (fun t ht ↦ (hd t (hab.trans ht.1.le)).differentiableAt.differentiableWithinAt)
  rw [(hd c (hab.trans hc.1.le)).deriv, show b + 1 - b = 1 by ring, div_one] at hslope
  have hleft := hT b hTb
  have hright := hT (b + 1) (hTb.trans hb.le)
  have hcenter := hU c (hUb.trans hc.1.le)
  rw [Real.dist_eq] at hleft hright hcenter
  have hsum : |f (b + 1) - f b| ≤ |f (b + 1) - l| + |f b - l| := by
    simpa only [abs_sub_comm l (f b)] using abs_sub_le (f (b + 1)) l (f b)
  have htotal : |r| ≤ |g c| + |g c - r| := by
    simpa only [sub_zero, abs_sub_comm, add_comm] using (abs_sub_le r (g c) 0)
  rw [hslope] at htotal hcenter
  dsimp [ε] at hleft hright hcenter
  linarith

/-- Any finite forward limit of a nonnegative trajectory satisfies the steady balances. -/
theorem core_forward_limit_is_steady (p : Parameters) (hp : p.SmoothDomain)
    {f : ℝ → State} {a : ℝ} {x : State}
    (hN : ∀ t ≥ a, 0 ≤ (f t).1 ∧ 0 ≤ (f t).2.1 ∧ 0 ≤ (f t).2.2)
    (hd : ∀ t ≥ a, HasDerivAt f (rhs p (f t)) t)
    (hf : Tendsto f atTop (𝓝 x)) : NonnegativeSteady p x := by
  have projA : Continuous (fun y : State ↦ y.1) := continuous_fst
  have projK : Continuous (fun y : State ↦ y.2.1) := continuous_fst.comp continuous_snd
  have projN : Continuous (fun y : State ↦ y.2.2) := continuous_snd.comp continuous_snd
  have hfA := projA.continuousAt.tendsto.comp hf
  have hfK := projK.continuousAt.tendsto.comp hf
  have hfN := projN.continuousAt.tendsto.comp hf
  have hA : 0 ≤ x.1 := ge_of_tendsto hfA (eventually_ge_atTop a |>.mono fun t ht ↦ (hN t ht).1)
  have hK : 0 ≤ x.2.1 := ge_of_tendsto hfK
    (eventually_ge_atTop a |>.mono fun t ht ↦ (hN t ht).2.1)
  have hNN : 0 ≤ x.2.2 := ge_of_tendsto hfN
    (eventually_ge_atTop a |>.mono fun t ht ↦ (hN t ht).2.2)
  have hg := (core_rhs_contDiffAt p hp x hA hK hNN).continuousAt.tendsto.comp hf
  have hfirst := scalar_derivative_limit_eq_zero hfA
    (projA.continuousAt.tendsto.comp hg) (fun t ht ↦ (hd t ht).fst)
  have hsecond := scalar_derivative_limit_eq_zero hfK
    (projK.continuousAt.tendsto.comp hg) (fun t ht ↦ (hd t ht).snd.fst)
  have hthird := scalar_derivative_limit_eq_zero hfN
    (projN.continuousAt.tendsto.comp hg) (fun t ht ↦ (hd t ht).snd.snd)
  refine ⟨hA,hK,hNN,?_,?_,?_⟩
  · change aat p x - aspnat p x - p.kExport * x.1 = 0 at hfirst
    linarith
  · exact sub_eq_zero.mp hsecond
  · exact sub_eq_zero.mp hthird

#print axioms core_forward_limit_is_steady

end Frontiers.RealCore

namespace Frontiers.RealCore

private theorem aspnat_pos_of_asp_pos (p : Parameters) (hp : p.SmoothDomain)
    (hcap : 0 < p.vAspnat) (hac : 0 < p.acetylCoA) (x : State)
    (hAsp : 0 < x.1) (hNaa : 0 ≤ x.2.2) : 0 < aspnat p x := by
  have h₁ := hp.kmAspAspnat_pos
  have h₂ := hp.kmAcetylCoA_pos
  have h₃ := hp.ic50Naa_pos
  have h₄ := hp.ic50CoASH_pos
  have h₅ := hp.coASH_nonneg
  unfold aspnat
  positivity

private theorem aat_pos_of_akg_zero (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 < p.vf) (hg : 0 < p.glu) (ho : 0 < p.oaa)
    (x : State) (ha : 0 ≤ x.1) (hk : x.2.1 = 0) : 0 < aat p x := by
  have h₁ := hp.kmGlu_pos
  have h₂ := hp.kmOaa_pos
  have h₃ := hp.kmAspAat_pos
  unfold aat
  rw [hk]
  simp only [mul_zero, zero_div, sub_zero, add_zero]
  positivity

/-- With positive ASPNAT capacity and substrate supply, exact-zero NAA
removal is incompatible with a nonnegative steady state of the core. -/
theorem core_no_steady_state_at_zero_naa_removal (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 < p.vf) (hg : 0 < p.glu) (ho : 0 < p.oaa)
    (hc : 0 < p.vAspnat) (hac : 0 < p.acetylCoA) (hk : 0 < p.kAkg)
    (hn : p.kNaa = 0) : ¬ ∃ x : State, NonnegativeSteady p x := by
  rintro ⟨x,h⟩
  have hN : aspnat p x = 0 := by simpa [hn] using h.naa_balance
  have ha : x.1 = 0 := by
    by_contra hnz
    have ha' := lt_of_le_of_ne h.asp_nonneg (Ne.symm hnz)
    have hpos := aspnat_pos_of_asp_pos p hp hc hac x ha' h.naa_nonneg
    exact hpos.ne' hN
  have hA : aat p x = 0 := by simpa [hN,ha] using h.asp_balance
  have hK : x.2.1 = 0 := by
    have hprod := h.akg_balance.symm.trans hA
    exact (mul_eq_zero.mp hprod).resolve_left hk.ne'
  exact (aat_pos_of_akg_zero p hp hv hg ho x h.asp_nonneg hK).ne' hA

/-- With no export and ASPNAT switched off, the positive AAT input
precludes a nonnegative steady state of the core. -/
theorem core_no_off_steady_state_at_zero_export (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 < p.vf) (hg : 0 < p.glu) (ho : 0 < p.oaa) (hk : 0 < p.kAkg)
    (he : p.kExport = 0) (hc : p.vAspnat = 0) :
    ¬ ∃ x : State, NonnegativeSteady p x := by
  rintro ⟨x,h⟩
  have hA : aat p x = 0 := by simpa [aspnat,hc,he] using h.asp_balance
  have hK : x.2.1 = 0 := by
    have hprod := h.akg_balance.symm.trans hA
    exact (mul_eq_zero.mp hprod).resolve_left hk.ne'
  exact (aat_pos_of_akg_zero p hp hv hg ho x h.asp_nonneg hK).ne' hA

#print axioms core_no_steady_state_at_zero_naa_removal
#print axioms core_no_off_steady_state_at_zero_export

/-- Signed column sums of the core Jacobian under the reaction partial-derivative
sign hypotheses. The diagonal contributes with its sign, as in the L1 matrix measure.
-/
theorem core_signed_column_sums (p : Parameters) (ax ay nx nz : ℝ)
    (hax : ax ≤ 0) (hay : ay ≤ 0) (hnx : 0 ≤ nx) (hnz : nz ≤ 0) :
    (ax - nx - p.kExport) + |ax| + |nx| = -p.kExport ∧
    (ay - p.kAkg) + |ay| = -p.kAkg ∧
    (nz - p.kNaa) + |-nz| = -p.kNaa := by
  rw [abs_of_nonpos hax, abs_of_nonneg hnx, abs_of_nonpos hay,
    abs_of_nonneg (neg_nonneg.mpr hnz)]
  constructor
  · ring
  constructor <;> ring

#print axioms core_signed_column_sums

private theorem affine_ratio_antitone (f r b q x y : ℝ)
    (hf : 0 ≤ f) (hr : 0 ≤ r) (hb : 0 < b) (hq : 0 ≤ q)
    (hx : 0 ≤ x) (hxy : x ≤ y) :
    (f - r * y) / (b + q * y) ≤ (f - r * x) / (b + q * x) := by
  have hy := hx.trans hxy
  apply (div_le_div_iff₀ (by positivity) (by positivity)).2
  have h := mul_nonneg (sub_nonneg.mpr hxy)
    (add_nonneg (mul_nonneg hf hq) (mul_nonneg hr hb.le))
  linarith only [show (f - r * x) * (b + q * y) - (f - r * y) * (b + q * x) =
    (y - x) * (f * q + r * b) by ring, h]

/-- AAT is nonincreasing in aspartate even when the net reaction is reversed. -/
theorem core_aat_antitone_asp (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vf) (x y k n : ℝ) (hx : 0 ≤ x) (hxy : x ≤ y) (hk : 0 ≤ k) :
    aat p (y, k, n) ≤ aat p (x, k, n) := by
  have hg := hp.glu_nonneg
  have ho := hp.oaa_nonneg
  have hG := hp.kmGlu_pos
  have hO := hp.kmOaa_pos
  have hA := hp.kmAspAat_pos
  have hK := hp.kmAkg_pos
  have hE := hp.keq_pos
  have hrc : 0 ≤ reverseCapacity p := by unfold reverseCapacity; positivity
  have h := affine_ratio_antitone
    (p.vf * p.glu * p.oaa / (p.kmGlu * p.kmOaa))
    (reverseCapacity p * k / (p.kmAkg * p.kmAspAat))
    (1 + p.glu / p.kmGlu) (1 / p.kmAspAat) x y
    (by positivity) (by positivity) (by positivity) (by positivity) hx hxy
  unfold aat
  dsimp only [Prod.fst, Prod.snd]
  simp only [div_mul_eq_div_div]
  simp only [div_eq_mul_inv, one_mul] at h ⊢
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  rw [mul_comm p.kmAspAat⁻¹ x, mul_comm p.kmAspAat⁻¹ y] at h
  convert h using 1 <;> ring

#print axioms core_aat_antitone_asp

/-- AAT is nonincreasing in alpha-ketoglutarate even when the net reaction is reversed. -/
theorem core_aat_antitone_akg (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vf) (x y a n : ℝ) (hx : 0 ≤ x) (hxy : x ≤ y) (ha : 0 ≤ a) :
    aat p (a, y, n) ≤ aat p (a, x, n) := by
  have hg := hp.glu_nonneg
  have ho := hp.oaa_nonneg
  have hG := hp.kmGlu_pos
  have hO := hp.kmOaa_pos
  have hA := hp.kmAspAat_pos
  have hK := hp.kmAkg_pos
  have hE := hp.keq_pos
  have hrc : 0 ≤ reverseCapacity p := by unfold reverseCapacity; positivity
  have h := affine_ratio_antitone
    (p.vf * p.glu * p.oaa / (p.kmGlu * p.kmOaa))
    (reverseCapacity p * a / (p.kmAkg * p.kmAspAat))
    (1 + p.oaa / p.kmOaa) (1 / p.kmAkg) x y
    (by positivity) (by positivity) (by positivity) (by positivity) hx hxy
  unfold aat
  dsimp only [Prod.fst, Prod.snd]
  conv_lhs => rw [div_mul_eq_div_div_swap]
  conv_rhs => rw [div_mul_eq_div_div_swap]
  simp only [div_eq_mul_inv, one_mul] at h ⊢
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  rw [mul_comm p.kmAkg⁻¹ x, mul_comm p.kmAkg⁻¹ y] at h
  convert h using 1 <;> ring

#print axioms core_aat_antitone_akg

/-- The four scalar partial derivatives have the required signs in the
positive concentration domain. -/
theorem core_kinetic_partial_signs (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vf) (hc : 0 ≤ p.vAspnat) (x y z : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    deriv (fun t ↦ aat p (t,y,z)) x ≤ 0 ∧
    deriv (fun t ↦ aat p (x,t,z)) y ≤ 0 ∧
    0 ≤ deriv (fun t ↦ aspnat p (t,y,z)) x ∧
    deriv (fun t ↦ aspnat p (x,y,t)) z ≤ 0 := by
  have ax : AntitoneOn (fun t ↦ aat p (t,y,z)) (Ioi (0 : ℝ)) :=
    fun a ha b _ hab ↦ core_aat_antitone_asp p hp hv a b y z
      (mem_Ioi.mp ha).le hab hy.le
  have ay : AntitoneOn (fun t ↦ aat p (x,t,z)) (Ioi (0 : ℝ)) :=
    fun a ha b _ hab ↦ core_aat_antitone_akg p hp hv a b x z
      (mem_Ioi.mp ha).le hab hx.le
  have nx : MonotoneOn (fun t ↦ aspnat p (t,y,z)) (Ioi (0 : ℝ)) :=
    fun a ha b _ hab ↦ aspnat_order p hp hc (a,y,z) (b,y,z)
      (mem_Ioi.mp ha).le hab hz.le le_rfl
  have nz : AntitoneOn (fun t ↦ aspnat p (x,y,t)) (Ioi (0 : ℝ)) :=
    fun a ha b _ hab ↦ aspnat_order p hp hc (x,y,b) (x,y,a)
      hx.le le_rfl (mem_Ioi.mp ha).le hab
  exact ⟨by simpa only [derivWithin_of_mem_nhds (Ioi_mem_nhds hx)] using
      (ax.derivWithin_nonpos (x := x)),
    by simpa only [derivWithin_of_mem_nhds (Ioi_mem_nhds hy)] using
      (ay.derivWithin_nonpos (x := y)),
    by simpa only [derivWithin_of_mem_nhds (Ioi_mem_nhds hx)] using
      (nx.derivWithin_nonneg (x := x)),
    by simpa only [derivWithin_of_mem_nhds (Ioi_mem_nhds hz)] using
      (nz.derivWithin_nonpos (x := z))⟩

#print axioms core_kinetic_partial_signs

/-- The Jacobian columns obtained by differentiating the actual core RHS
have signed sums equal to the negative removal coefficients. -/
theorem core_rhs_signed_column_sums (p : Parameters) (hp : p.SmoothDomain)
    (hv : 0 ≤ p.vf) (hc : 0 ≤ p.vAspnat) (x y z : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    ∃ cx cy cz : State,
      HasDerivAt (fun t ↦ rhs p (t,y,z)) cx x ∧
      HasDerivAt (fun t ↦ rhs p (x,t,z)) cy y ∧
      HasDerivAt (fun t ↦ rhs p (x,y,t)) cz z ∧
      cx.1 + |cx.2.1| + |cx.2.2| = -p.kExport ∧
      cy.2.1 + |cy.1| + |cy.2.2| = -p.kAkg ∧
      cz.2.2 + |cz.1| + |cz.2.1| = -p.kNaa := by
  obtain ⟨sx,sy,snx,snz⟩ := core_kinetic_partial_signs p hp hv hc x y z hx hy hz
  obtain ⟨hg,ho,hac,hco,hk,hkg,hko,hkaa,hkk,hka,hkac,hn,hcK⟩ := hp
  have ax : DifferentiableAt ℝ (fun t ↦ aat p (t,y,z)) x := by
    unfold aat
    fun_prop (disch := positivity)
  have ay : DifferentiableAt ℝ (fun t ↦ aat p (x,t,z)) y := by
    unfold aat
    fun_prop (disch := positivity)
  have nx : DifferentiableAt ℝ (fun t ↦ aspnat p (t,y,z)) x := by
    unfold aspnat
    fun_prop (disch := positivity)
  have nz : DifferentiableAt ℝ (fun t ↦ aspnat p (x,y,t)) z := by
    unfold aspnat
    fun_prop (disch := positivity)
  have dx := ax.hasDerivAt
  have dy := ay.hasDerivAt
  have dnx := nx.hasDerivAt
  have dnz := nz.hasDerivAt
  have hxcol := ((dx.sub dnx).sub ((hasDerivAt_id x).const_mul p.kExport)).prodMk
    ((dx.sub (hasDerivAt_const x (p.kAkg * y))).prodMk
      (dnx.sub (hasDerivAt_const x (p.kNaa * z))))
  have hycol := ((dy.sub (hasDerivAt_const y (aspnat p (x,y,z)))).sub
    (hasDerivAt_const y (p.kExport * x))).prodMk
    ((dy.sub ((hasDerivAt_id y).const_mul p.kAkg)).prodMk
      ((hasDerivAt_const y (aspnat p (x,y,z))).sub (hasDerivAt_const y (p.kNaa * z))))
  have hzcol := (((hasDerivAt_const z (aat p (x,y,z))).sub dnz).sub
    (hasDerivAt_const z (p.kExport * x))).prodMk
    (((hasDerivAt_const z (aat p (x,y,z))).sub (hasDerivAt_const z (p.kAkg * y))).prodMk
      (dnz.sub ((hasDerivAt_id z).const_mul p.kNaa)))
  have ⟨mx,my,mz⟩ := core_signed_column_sums p _ _ _ _ sx sy snx snz
  let a := deriv (fun t ↦ aat p (t,y,z)) x
  let b := deriv (fun t ↦ aat p (x,t,z)) y
  let c := deriv (fun t ↦ aspnat p (t,y,z)) x
  let d := deriv (fun t ↦ aspnat p (x,y,t)) z
  refine ⟨(a - c - p.kExport, a, c), (b, b - p.kAkg, 0), (-d, 0, d - p.kNaa),
    ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simpa only [rhs, mul_one, sub_zero] using hxcol
  · simpa only [rhs, mul_one, sub_zero] using hycol
  · simpa only [rhs, mul_one, sub_zero, zero_sub] using hzcol
  · exact mx
  · simpa only [abs_zero, add_zero] using my
  · simpa only [abs_zero, add_zero] using mz

#print axioms core_rhs_signed_column_sums

end Frontiers.RealCore
