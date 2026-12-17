module

public import TodaFredholm.FirstResolvent
public import TodaDet.Intrinsic

@[expose] public section
noncomputable section
namespace Toda.Fred
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

open Toda.Sector (R)
open Toda.Generation (Realizes)
variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop} {w z : ℂ}

def delta (B : E →ₗ.[ℂ] E) (L : E →L[ℂ] F) (J : F →L[ℂ] E) (z : ℂ) :=
  Det.detOneAdd (L.comp ((R B z).comp J))

/-- The trace ideal hypotheses are imposed at just one free resolvent point. -/
structure Ideals (B : E →ₗ.[ℂ] E) (L : E →L[ℂ] F) (J : F →L[ℂ] E) (w : ℂ) : Prop where
  free : -w ∈ B.resolventSet
  nuclear : Summable (L.comp ((R B w).comp J)).singularValue
  left : HS (L.comp (R B w))
  right : HS ((R B w).comp J)

theorem Ideals.move (h : Ideals B L J w) (r : -z ∈ B.resolventSet) : Ideals B L J z := by
  obtain ⟨s,u,v⟩ := transport h.free r h.nuclear h.left h.right
  exact ⟨r,s,u,v⟩

theorem Ideals.local_bound (h : Ideals B L J w) :
    ∃ M : ℝ, ∀ᶠ z in 𝓝 w, Summable (L.comp ((R B z).comp J)).singularValue ∧
      (L.comp ((R B z).comp J)).nuclearENorm.toReal ≤ M := by
  let X := L.comp ((R B w).comp J)
  have nx : X.nuclearENorm ≠ ⊤ := X.nuclearENorm_ne_top_iff_summable.mpr h.nuclear
  obtain ⟨C,_,b⟩ := hs_bound h.left h.right
  let D := fun z => 1 + (z-w) • R B z
  have c : ContinuousAt D w :=
    continuousAt_const.add ((continuousAt_id.sub continuousAt_const).smul (free_continuous h.free))
  have d : Tendsto (fun z => ‖z-w‖ * (C * ‖D z‖)) (𝓝 w) (𝓝 0) := by
    simpa using ((tendsto_id : Tendsto id (𝓝 w) (𝓝 w)).sub_const w).norm.mul ((tendsto_const_nhds (x := C)).mul c.norm.tendsto)
  refine ⟨X.nuclearENorm.toReal + 1, ?_⟩
  filter_upwards [free_near h.free,d.eventually (gt_mem_nhds zero_lt_one)] with z hz small
  refine ⟨(h.move hz).nuclear,?_⟩
  let Y := ((L.comp (R B w)).comp (D z)).comp ((R B w).comp J)
  have ny : ((z-w) • Y).nuclearENorm ≠ ⊤ := by
    rw [ContinuousLinearMap.nuclearENorm_smul]
    exact ENNReal.mul_ne_top eNorm_ne_top (Y.nuclearENorm_ne_top_iff_summable.mpr
      (hs_product (hs_right (D z) h.left) h.right))
  have a : L.comp ((R B z).comp J) = X + (z-w) • Y := by
    ext1 x
    apply sub_eq_iff_eq_add'.mp
    change L (R B z (J x)) - L (R B w (J x)) = _
    rw [← map_sub,← sub_apply,free_step h.free hz,smul_apply,map_smul]
    rfl
  rw [a]
  refine (ENNReal.toReal_mono (ENNReal.add_ne_top.mpr ⟨nx,ny⟩)
    (X.nuclearENorm_add_le ((z-w) • Y))).trans ?_
  rw [ENNReal.toReal_add nx ny,ContinuousLinearMap.nuclearENorm_smul,ENNReal.toReal_mul,toReal_eNorm]
  exact add_le_add le_rfl ((mul_le_mul_of_nonneg_left (b (D z)) (norm_nonneg _)).trans small.le)

end Toda.Fred
