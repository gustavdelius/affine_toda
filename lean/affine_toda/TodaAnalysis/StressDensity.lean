module

public import TodaAnalysis.Stress

/-! Recover both components of the energy-momentum tensor in cyclic
tau coordinates. P is the spatial rate and Q is minus the temporal rate. -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
variable {h : ℕ} [NeZero h]

def hessian (T P Q PQ : ZMod h → ℂ) (j : ZMod h) :=
  (PQ j * T j - Q j * P j) / T j ^ 2

def gradient (T P : ZMod h → ℂ) (j : ZMod h) :=
  P (j+1) / T (j+1) - P j / T j

def potential (m : ℂ) (T : ZMod h → ℂ) (j : ZMod h) :=
  m^2 * (1 - T (j-1) * T (j+1) / T j^2)

/-- β² times the canonical energy density. The square is bilinear. -/
def scaledEnergy (m : ℂ) (T P Q : ZMod h → ℂ) :=
  ∑ j, (-(gradient T P j ^ 2 + gradient T Q j ^ 2) / 2 + potential m T j)

/-- β² times minus the spatial-temporal pairing. -/
def scaledMomentum (T P Q : ZMod h → ℂ) :=
  ∑ j, -(gradient T P j * gradient T Q j)

omit [NeZero h] in
theorem trace (m : ℂ) (T P Q PP QQ : ZMod h → ℂ) (reg : ∀ j, T j ≠ 0)
    (e : bilinear m T (P+Q) (P-Q) (PP-QQ)) (j : ZMod h) :
    potential m T j = hessian T P P PP j - hessian T Q Q QQ j := by
  have t := e j
  simp only [Pi.sub_apply, Pi.add_apply] at t
  unfold potential hessian
  field_simp [reg j]
  linear_combination -t

omit [NeZero h] in
private theorem quotient (T P Q PQ : ZMod h → ℂ) (reg : ∀ j, T j ≠ 0) (j : ZMod h) :
    hessian T P Q PQ j = PQ j / T j - P j / T j * (Q j / T j) := by
  unfold hessian
  field_simp [reg j]

/-- The two null stresses and the trace give the desired derivatives. Each
pointwise rearrangement leaves a difference which sums to zero by cyclicity. -/
theorem recombine (m : ℂ) (T P Q PP PQ QQ : ZMod h → ℂ) (reg : ∀ j, T j ≠ 0)
    (s : stress T (P+Q) (PP+PQ+PQ+QQ) = 0)
    (d : stress T (P-Q) (PP-PQ-PQ+QQ) = 0)
    (e : bilinear m T (P+Q) (P-Q) (PP-QQ)) :
    scaledEnergy m T P Q = 2 * ∑ j, hessian T P P PP j ∧
    scaledMomentum T P Q = 2 * ∑ j, hessian T P Q PQ j := by
  let F := fun j => (P j / T j)^2 + (Q j / T j)^2
  let G := fun j => 2 * (P j / T j) * (Q j / T j)
  have tel (A : ZMod h → ℂ) : ∑ j, (A j - A (j+1)) = 0 := by
    rw [Finset.sum_sub_distrib]
    exact sub_eq_zero.mpr (Equiv.sum_comp (Equiv.addRight 1) A).symm
  have en : 2 * scaledEnergy m T P Q =
      4 * (∑ j, hessian T P P PP j) - stress T (P+Q) (PP+PQ+PQ+QQ) -
      stress T (P-Q) (PP-PQ-PQ+QQ) + ∑ j, (F j - F (j+1)) := by
    unfold scaledEnergy stress
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib,
      ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [trace m T P Q PP QQ reg e, quotient _ _ _ _ reg, quotient _ _ _ _ reg]
    simp only [gradient, Pi.add_apply, Pi.sub_apply, F]
    ring
  have mom : 2 * scaledMomentum T P Q =
      4 * (∑ j, hessian T P Q PQ j) - stress T (P+Q) (PP+PQ+PQ+QQ) +
      stress T (P-Q) (PP-PQ-PQ+QQ) + ∑ j, (G j - G (j+1)) := by
    unfold scaledMomentum stress
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib,
      ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [quotient _ _ _ _ reg]
    simp only [gradient, Pi.add_apply, Pi.sub_apply, G]
    ring
  rw [s, d, tel] at en mom
  constructor
  · linear_combination en / 2
  · linear_combination mom / 2

end Toda.Hirota
