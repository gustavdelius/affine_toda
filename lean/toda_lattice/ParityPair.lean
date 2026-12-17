import Parity
open Filter Topology ContinuousLinearMap MeasureTheory ProbabilityTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {D J : Type} [Fintype D] [Fintype J]

variable {ν : Measure (Field D)} [IsProbabilityMeasure ν]
  (h : MeasurePreserving Neg.neg ν ν) {m : Factor D}
  (hm : ∀ x, m.f (-x) = conj (m.f x))
include hm

theorem parity_wave (p : Field D) : parity h (m.wave ν p) = m.bar.wave ν (-p) := by
  apply Lp.ext
  filter_upwards [parity_ae h (m.wave ν p), h.quasiMeasurePreserving.ae_eq_comp (m.ae_wave ν p),
    m.bar.ae_wave ν (-p)] with z hz he ht
  rw [hz,he,ht]
  simp [Factor.plane,Factor.bar,hm,vertex_parity,vertex_neg]

theorem theta_wave (p : Field D) : theta h (m.wave ν p) = m.wave ν p := by
  apply Lp.ext
  filter_upwards [theta_ae h (m.wave ν p), h.quasiMeasurePreserving.ae_eq_comp (m.ae_wave ν p),
    m.ae_wave ν p] with z hz he ht
  simp only [Function.comp_apply] at he
  rw [hz,he,ht]
  simp [Factor.plane,hm,vertex_parity]

theorem bar_parity (x : Field D) : m.bar.f (-x) = conj (m.bar.f x) := by
  simp only [Factor.bar,hm]

theorem adjoint_pair :
    adjoint (m.pair ν).op = (parity h).comp ((m.pair ν).op.comp (parity h)) := by
  apply ContinuousLinearMap.ext
  intro x
  apply ext_inner_left ℂ
  intro y
  rw [adjoint_inner_right,← inner_conj_symm,comp_apply,comp_apply,
    ← parity_inner h y (parity h _),parity_inv h,Pair.matrix_element,Pair.matrix_element,
    ← integral_conj]
  rw [← (even_standard D).integral_comp measurableEmbedding_neg
    (fun p => inner ℂ ((m.pair ν).v p) (parity h x) *
      inner ℂ (parity h y) ((m.pair ν).u p))]
  apply integral_congr_ae
  refine Eventually.of_forall fun p => ?_
  dsimp only
  have hu : (m.pair ν).v (-p) = parity h ((m.pair ν).u p) := (parity_wave h hm p).symm
  have hv : (m.pair ν).u (-p) = parity h ((m.pair ν).v p) := by
    rw [show (m.pair ν).v p = m.bar.wave ν p from rfl,parity_wave h (bar_parity hm)]
    have hh : m.bar.bar = m := by simp [Factor.bar]
    rw [hh]; rfl
  rw [hu,hv,parity_inner,parity_inner,map_mul,inner_conj_symm,inner_conj_symm,mul_comm]

theorem theta_pair (x : Slice ν) : theta h ((m.pair ν).op x) = (m.pair ν).op (theta h x) := by
  apply ext_inner_left ℂ
  intro y
  obtain ⟨z,rfl⟩ := (theta_inv h).surjective y
  rw [theta_inner,Pair.matrix_element,Pair.matrix_element,← integral_conj]
  apply integral_congr_ae
  refine Eventually.of_forall fun p => ?_
  dsimp only
  have hu : theta h ((m.pair ν).u p) = (m.pair ν).u p := theta_wave h hm p
  have hv : theta h ((m.pair ν).v p) = (m.pair ν).v p := theta_wave h (bar_parity hm) p
  rw [map_mul,← theta_inner h,← theta_inner h,hu,hv]

end Toda.Transfer
