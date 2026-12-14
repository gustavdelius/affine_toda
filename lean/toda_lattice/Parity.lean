import Waves
open Filter Topology ContinuousLinearMap MeasureTheory ProbabilityTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {D J : Type} [Fintype D] [Fintype J]

theorem even_measure (ν : Measure (Field D)) [IsProbabilityMeasure ν]
    (he : ∀ p, charFun ν (-p) = charFun ν p) :
    MeasurePreserving Neg.neg ν ν := by
  refine ⟨measurable_neg, Measure.ext_of_charFun (funext fun t => ?_)⟩
  rw [← he t]
  change (∫ x, vertex t x ∂ν.map Neg.neg) = ∫ x, vertex (-t) x ∂ν
  rw [integral_map measurable_neg.aemeasurable (continuous_vertex t).aestronglyMeasurable]
  simp_rw [vertex_neg,vertex_parity]

theorem even_free [DecidableEq D] {C : Matrix D D ℝ} (hC : C.PosSemidef) :
    MeasurePreserving Neg.neg (free C) (free C) := by
  apply even_measure
  intro p
  rw [charFun_neg]
  change conj (∫ x, vertex p x ∂free C) = ∫ x, vertex p x ∂free C
  rw [gaussian_vertex hC,Complex.conj_ofReal]

theorem even_standard (D : Type) [Fintype D] :
    MeasurePreserving Neg.neg (stdGaussian (Field D)) (stdGaussian (Field D)) := by
  apply even_measure
  intro t; rw [charFun_stdGaussian,charFun_stdGaussian,norm_neg]

variable {ν : Measure (Field D)} (h : MeasurePreserving Neg.neg ν ν)

def parity : Slice ν →L[ℂ] Slice ν :=
  (Lp.compMeasurePreservingₗᵢ ℂ Neg.neg h).toContinuousLinearMap

def theta (x : Slice ν) := star (parity h x)

omit [Fintype D]
theorem parity_ae (x : Slice ν) : ⇑(parity h x) =ᵐ[ν] x ∘ Neg.neg :=
  Lp.coeFn_compMeasurePreserving x h

theorem theta_ae (x : Slice ν) : ⇑(theta h x) =ᵐ[ν] fun z => conj (x (-z)) := by
  filter_upwards [Lp.coeFn_star (parity h x),parity_ae h x] with z hz hp
  change star (parity h x) z = _
  rw [hz]
  change conj (parity h x z) = _
  rw [hp]; rfl

theorem parity_inv : Function.Involutive (parity h) := by
  intro x
  apply Lp.ext
  refine ((parity_ae h _).trans (h.quasiMeasurePreserving.ae_eq_comp (parity_ae h x))).trans ?_
  exact Eventually.of_forall fun z => by simp

theorem theta_inv : Function.Involutive (theta h) := by
  intro x
  apply Lp.ext
  filter_upwards [theta_ae h (theta h x),h.quasiMeasurePreserving.ae_eq_comp (theta_ae h x)]
    with z hz he
  simpa [Function.comp_def, he] using hz.trans (congrArg conj he)

theorem theta_sub (x y : Slice ν) : theta h (x-y) = theta h x - theta h y := by
  apply Lp.ext
  filter_upwards [theta_ae h (x-y),Lp.coeFn_sub (theta h x) (theta h y),
    theta_ae h x,theta_ae h y,h.quasiMeasurePreserving.ae_eq_comp (Lp.coeFn_sub x y)] with z hz hs hx hy he
  simp only [Function.comp_apply,Pi.sub_apply] at *
  rw [hz,hs,hx,hy,he,map_sub]

theorem theta_smul (a : ℂ) (x : Slice ν) : theta h (a • x) = conj a • theta h x := by
  apply Lp.ext
  filter_upwards [theta_ae h (a • x),Lp.coeFn_smul (conj a) (theta h x),
    theta_ae h x,h.quasiMeasurePreserving.ae_eq_comp (Lp.coeFn_smul a x)] with z hz hs hx he
  simp only [Function.comp_apply,Pi.smul_apply,smul_eq_mul] at *
  rw [hz,hs,hx,he,map_mul]

theorem parity_inner (x y : Slice ν) :
    inner ℂ (parity h x) (parity h y) = inner ℂ x y :=
  (Lp.compMeasurePreservingₗᵢ ℂ Neg.neg h).inner_map_map x y

theorem theta_inner (x y : Slice ν) :
    inner ℂ (theta h x) (theta h y) = conj (inner ℂ x y) := by
  rw [← parity_inner h x y,L2.inner_def,L2.inner_def,← integral_conj]
  apply integral_congr_ae
  filter_upwards [Lp.coeFn_star (parity h x),Lp.coeFn_star (parity h y)] with z hx hy
  unfold theta
  rw [hx,hy]
  simp [RCLike.inner_apply]

end Toda.Transfer
