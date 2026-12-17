import Twist
open MeasureTheory Filter Topology Toda.Cylinder Toda.Transfer
open scoped ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Reflection
variable {D J : Type} [Fintype D] [Fintype J] {n : ℕ}

variable (ν : Measure (Field D)) [IsProbabilityMeasure ν]

abbrev Cuts (ν : Measure (Field D)) := Lp ℂ 2 (ν.prod ν)

def flip (h : MeasurePreserving Neg.neg ν ν) : Cuts ν →L[ℂ] Cuts ν :=
  (Lp.compMeasurePreservingₗᵢ ℂ Neg.neg
    (show MeasurePreserving Neg.neg (ν.prod ν) (ν.prod ν) from h.prod h)).toContinuousLinearMap

theorem flip_ae (h : MeasurePreserving Neg.neg ν ν) (x : Cuts ν) :
    ⇑(flip ν h x) =ᵐ[ν.prod ν] x ∘ Neg.neg :=
  Lp.coeFn_compMeasurePreserving _ _

theorem flip_inv (h : MeasurePreserving Neg.neg ν ν) : Function.Involutive (flip ν h) := by
  have he : MeasurePreserving Neg.neg (ν.prod ν) (ν.prod ν) := h.prod h
  intro x
  apply Lp.ext
  refine ((flip_ae ν h _).trans (he.quasiMeasurePreserving.ae_eq_comp (flip_ae ν h x))).trans ?_
  exact Eventually.of_forall fun z => by simp

theorem flip_inner (h : MeasurePreserving Neg.neg ν ν) (x y : Cuts ν) :
    inner ℂ (flip ν h x) (flip ν h y) = inner ℂ x y := by
  have he : MeasurePreserving Neg.neg (ν.prod ν) (ν.prod ν) := h.prod h
  rw [L2.inner_def,L2.inner_def,← he.integral_comp measurableEmbedding_neg
    (fun z => inner ℂ (x z) (y z))]
  apply integral_congr_ae
  filter_upwards [flip_ae ν h x,flip_ae ν h y] with z hx hy
  rw [hx,hy]
  rfl

omit [Fintype D] in
theorem extend_cont (n : ℕ) :
    Continuous (fun z : Boundary D × Path D n => extend z.1 z.2) := by
  apply continuous_pi
  intro i
  cases i using Fin.cases with
  | zero => simp only [extend,Fin.cons_zero]; fun_prop
  | succ i =>
    cases i using Fin.lastCases <;> simp [extend] <;> fun_prop

theorem amp_mem (m : Factor D) {F : Boundary D → Path D n → ℂ}
    (hf : Continuous (Function.uncurry F)) {B : ℝ} (hb : ∀ s x, ‖F s x‖ ≤ B) :
    MemLp (amp ν (dress m F)) 2 (ν.prod ν) := by
  have : IsProbabilityMeasure (interior ν n) := by unfold interior; infer_instance
  have hu : amp ν (dress m F) = fun s => ∫ x, bridge m s x * F s x ∂interior ν n := by
    funext s
    simp only [amp,dress,split,mul_assoc]
  rw [hu]
  refine MemLp.of_bound ?_ B (Eventually.of_forall fun s => ?_)
  · exact (((m.links_cont (n+1)).comp (extend_cont n)).mul hf).stronglyMeasurable.integral_prod_right'.aestronglyMeasurable
  refine (norm_integral_le_of_norm_le_const (C := B) (Eventually.of_forall fun x => ?_)).trans_eq (by simp)
  rw [norm_mul]
  exact (mul_le_of_le_one_left (norm_nonneg _) (m.links_bound (extend s x))).trans (hb s x)

theorem boundary_form (h : MeasurePreserving Neg.neg ν ν) (m : Factor D)
    (hm : ∀ y, m.f (-y) = conj (m.f y))
    {F G : Boundary D → Path D n → ℂ}
    (hf : Continuous (Function.uncurry F)) (hg : Continuous (Function.uncurry G))
    {A B : ℝ} (hA : ∀ s x, ‖F s x‖ ≤ A) (hB : ∀ s x, ‖G s x‖ ≤ B) :
    glued ν m F G = inner ℂ ((amp_mem ν m hf hA).toLp _)
      (flip ν h ((amp_mem ν m hg hB).toLp _)) := by
  let x := (amp_mem ν m hf hA).toLp _
  let y := (amp_mem ν m hg hB).toLp _
  have he : MeasurePreserving Neg.neg (ν.prod ν) (ν.prod ν) := h.prod h
  have hx : ⇑x =ᵐ[ν.prod ν] amp ν (dress m F) := (amp_mem ν m hf hA).coeFn_toLp
  have hy : ⇑y =ᵐ[ν.prod ν] amp ν (dress m G) := (amp_mem ν m hg hB).coeFn_toLp
  rw [twisted ν m hm,os_flip h,os,L2.inner_def]
  apply integral_congr_ae
  filter_upwards [hx,(flip_ae ν h y).trans (he.quasiMeasurePreserving.ae_eq_comp hy)] with z hz hw
  change conj (amp ν (dress m F) z) * amp ν (reflect (dress m G)) z =
    inner ℂ (x z) (flip ν h y z)
  rw [hz,hw,amp_reflect h,RCLike.inner_apply,mul_comm]
  rfl

end Toda.Reflection
