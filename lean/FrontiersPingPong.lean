-- Author: Narayanan Puthillathu
import Lean

namespace Frontiers

-- u and w are the authored forward and reverse rates on adjacent edges.
structure PingPongEdges (R : Type) where
  u0 : R
  u1 : R
  u2 : R
  u3 : R
  w0 : R
  w1 : R
  w2 : R
  w3 : R

def PingPongEdges.rotate {R : Type} (p : PingPongEdges R) : PingPongEdges R :=
  ⟨p.u1, p.u2, p.u3, p.u0, p.w1, p.w2, p.w3, p.w0⟩

def PingPongEdges.tree {R : Type} [Lean.Grind.CommRing R] (p : PingPongEdges R) : R :=
  p.w0 * p.w1 * p.w2 + p.w0 * p.w1 * p.u3 +
    p.w0 * p.u2 * p.u3 + p.u1 * p.u2 * p.u3

def PingPongEdges.drive {R : Type} [Lean.Grind.CommRing R] (p : PingPongEdges R) : R :=
  p.u0 * p.u1 * p.u2 * p.u3 - p.w0 * p.w1 * p.w2 * p.w3

def PingPongEdges.denominator {R : Type} [Lean.Grind.CommRing R] (p : PingPongEdges R) : R :=
  p.tree + p.rotate.tree + p.rotate.rotate.tree + p.rotate.rotate.rotate.tree

theorem pingpong_edge_tree_identity {R : Type} [Lean.Grind.CommRing R] (p : PingPongEdges R) :
    p.u0 * p.tree - p.w0 * p.rotate.tree = p.drive := by
  unfold PingPongEdges.tree PingPongEdges.rotate PingPongEdges.drive
  grind

theorem pingpong_drive_rotation {R : Type} [Lean.Grind.CommRing R] (p : PingPongEdges R) :
    p.rotate.drive = p.drive := by
  unfold PingPongEdges.drive PingPongEdges.rotate
  grind

structure PingPongEdges.Nonnegative (p : PingPongEdges Rat) : Prop where
  u0 : 0 ≤ p.u0
  u1 : 0 ≤ p.u1
  u2 : 0 ≤ p.u2
  u3 : 0 ≤ p.u3
  w0 : 0 ≤ p.w0
  w1 : 0 ≤ p.w1
  w2 : 0 ≤ p.w2
  w3 : 0 ≤ p.w3

theorem pingpong_rotation_nonnegative {p : PingPongEdges Rat} (h : p.Nonnegative) :
    p.rotate.Nonnegative :=
  ⟨h.u1, h.u2, h.u3, h.u0, h.w1, h.w2, h.w3, h.w0⟩

theorem pingpong_tree_nonnegative {p : PingPongEdges Rat} (h : p.Nonnegative) :
    0 ≤ p.tree := by
  exact Rat.add_nonneg (Rat.add_nonneg (Rat.add_nonneg
    (Rat.mul_nonneg (Rat.mul_nonneg h.w0 h.w1) h.w2)
    (Rat.mul_nonneg (Rat.mul_nonneg h.w0 h.w1) h.u3))
    (Rat.mul_nonneg (Rat.mul_nonneg h.w0 h.u2) h.u3))
    (Rat.mul_nonneg (Rat.mul_nonneg h.u1 h.u2) h.u3)

theorem pingpong_denominator_nonnegative {p : PingPongEdges Rat} (h : p.Nonnegative) :
    0 ≤ p.denominator := by
  have h1 := pingpong_rotation_nonnegative h
  have h2 := pingpong_rotation_nonnegative h1
  have h3 := pingpong_rotation_nonnegative h2
  unfold PingPongEdges.denominator
  exact Rat.add_nonneg
    (Rat.add_nonneg (Rat.add_nonneg (pingpong_tree_nonnegative h) (pingpong_tree_nonnegative h1))
      (pingpong_tree_nonnegative h2))
    (pingpong_tree_nonnegative h3)

def PingPongEdges.stationaryRate (p : PingPongEdges Rat) (scale enzyme : Rat) : Rat :=
  if p.denominator = 0 then 0 else scale * enzyme * p.drive / p.denominator

theorem pingpong_zero_denominator_rate (p : PingPongEdges Rat) (scale enzyme : Rat)
    (h : p.denominator = 0) : p.stationaryRate scale enzyme = 0 := by
  simp [PingPongEdges.stationaryRate, h]

theorem pingpong_forward_iff {p : PingPongEdges Rat} {scale enzyme : Rat}
    (hd : 0 < p.denominator) (hs : 0 < scale) (he : 0 < enzyme) :
    0 < p.stationaryRate scale enzyme ↔ 0 < p.drive := by
  have hn : p.denominator ≠ 0 := by grind
  simp only [PingPongEdges.stationaryRate, if_neg hn, Rat.lt_div_iff hd, Rat.zero_mul]
  exact Rat.mul_pos_iff_of_pos_left (Rat.mul_pos hs he)

def associationRate (capacity sumRates release affinity : Rat) : Rat :=
  capacity * sumRates / (release * affinity)

private theorem association_times_release (capacity sumRates release affinity : Rat)
    (hr : 0 < release) (hk : 0 < affinity) :
    associationRate capacity sumRates release affinity * release =
      capacity * sumRates / affinity := by
  have hs := Rat.mul_pos hr hk
  unfold associationRate
  grind

theorem pingpong_half_ratio
    {forward reverse sumRates releaseF releaseR substrateAffinity productAffinity : Rat}
    (hr : 0 < reverse) (hs : 0 < sumRates)
    (hfRelease : 0 < releaseF) (hrRelease : 0 < releaseR)
    (hSub : 0 < substrateAffinity) (hProd : 0 < productAffinity) :
    (associationRate forward sumRates releaseF substrateAffinity * releaseF) /
      (associationRate reverse sumRates releaseR productAffinity * releaseR) =
      forward * productAffinity / (reverse * substrateAffinity) := by
  rw [association_times_release _ _ _ _ hfRelease hSub,
      association_times_release _ _ _ _ hrRelease hProd]
  have hRevProd := Rat.mul_pos hr hs
  have hDen := Rat.mul_pos hr hSub
  have hRevTerm := Rat.mul_pos hRevProd (Rat.inv_pos.mpr hProd)
  grind

theorem pingpong_squared_haldane_from_halves
    {forward reverse subA subB prodP prodQ forwardA forwardB reverseA reverseB : Rat}
    (hA : forwardA / reverseA = forward * prodP / (reverse * subA))
    (hB : forwardB / reverseB = forward * prodQ / (reverse * subB)) :
    (forwardA * forwardB) / (reverseA * reverseB) =
      (forward / reverse) ^ 2 * (prodP * prodQ) / (subA * subB) := by
  calc
    _ = (forwardA / reverseA) * (forwardB / reverseB) := by
      simp only [Rat.div_def, Rat.inv_mul_rev]
      grind
    _ = (forward * prodP / (reverse * subA)) * (forward * prodQ / (reverse * subB)) := by
      rw [hA, hB]
    _ = _ := by
      simp only [Rat.div_def, Rat.inv_mul_rev]
      grind


theorem pingpong_split_capacity {capacity fraction : Rat}
    (hc : 0 < capacity) (hf : 0 < fraction) (hf1 : fraction < 1) :
    (capacity / fraction) * (capacity / (1 - fraction)) /
      ((capacity / fraction) + (capacity / (1 - fraction))) = capacity := by
  have hf' : 0 < 1 - fraction := by grind
  have h1 := Rat.mul_pos hc (Rat.inv_pos.mpr hf)
  have h2 := Rat.mul_pos hc (Rat.inv_pos.mpr hf')
  have hd : 0 < capacity / fraction + capacity / (1 - fraction) := by
    simp only [Rat.div_def]
    grind
  grind

theorem pingpong_native_half_construction
    {forward reverse a2 b2 am1 bm1 subA subB prodP prodQ : Rat}
    (hr : 0 < reverse)
    (ha2 : 0 < a2) (hb2 : 0 < b2) (ham1 : 0 < am1) (hbm1 : 0 < bm1)
    (hA : 0 < subA) (hB : 0 < subB) (hP : 0 < prodP) (hQ : 0 < prodQ) :
    ((associationRate forward (am1 + a2) a2 subA * a2) *
      (associationRate forward (bm1 + b2) b2 subB * b2)) /
      ((associationRate reverse (am1 + a2) am1 prodP * am1) *
        (associationRate reverse (bm1 + b2) bm1 prodQ * bm1)) =
      (forward / reverse) ^ 2 * (prodP * prodQ) / (subA * subB) := by
  exact pingpong_squared_haldane_from_halves
    (pingpong_half_ratio hr (by grind) ha2 ham1 hA hP)
    (pingpong_half_ratio hr (by grind) hb2 hbm1 hB hQ)

theorem pingpong_squared_relation_sets_equilibrium
    {forward reverse subA subB prodP prodQ keq : Rat}
    (hReverse : 0 < reverse) (hA : 0 < subA) (hB : 0 < subB)
    (hSquared : reverse ^ 2 * keq * subA * subB = forward ^ 2 * prodP * prodQ) :
    (forward / reverse) ^ 2 * (prodP * prodQ) / (subA * subB) = keq := by
  have hAB := Rat.mul_pos hA hB
  grind

theorem pingpong_enzyme_normalization_cancels {forward reverse enzyme : Rat}
    (hReverse : 0 < reverse) (hEnzyme : 0 < enzyme) :
    (forward / enzyme) / (reverse / enzyme) = forward / reverse := by
  have hQuot := Rat.mul_pos hReverse (Rat.inv_pos.mpr hEnzyme)
  grind

theorem pingpong_normalized_edge_rate {R : Type} [Lean.Grind.Field R]
    (p : PingPongEdges R) :
    p.u0 * (p.tree / p.denominator) - p.w0 * (p.rotate.tree / p.denominator) =
      p.drive / p.denominator := by
  rw [← pingpong_edge_tree_identity p]
  simp only [Lean.Grind.Field.div_eq_mul_inv]
  grind

#print axioms pingpong_edge_tree_identity
#print axioms pingpong_drive_rotation
#print axioms pingpong_rotation_nonnegative
#print axioms pingpong_tree_nonnegative
#print axioms pingpong_denominator_nonnegative
#print axioms pingpong_zero_denominator_rate
#print axioms pingpong_forward_iff
#print axioms pingpong_half_ratio
#print axioms pingpong_squared_haldane_from_halves
#print axioms pingpong_split_capacity
#print axioms pingpong_native_half_construction
#print axioms pingpong_squared_relation_sets_equilibrium
#print axioms pingpong_enzyme_normalization_cancels
#print axioms pingpong_normalized_edge_rate

end Frontiers
