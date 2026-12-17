module

public import TauCeti.Analysis.Normed.Operator.Resolvent.Analytic
public import TauCeti.Analysis.Normed.Operator.Resolvent.LowerBound
public import TodaGeneration.LapGraph
public import TodaGeneration.GenSemigroup

/-! A denotes the generator, i.e. minus the operator of the chapter.
The book's R(z) is therefore the resolvent of A at -z. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

def R (A : E →ₗ.[ℂ] E) (z : ℂ) := A.resolvent (-z)

theorem deriv_R (hz : -z ∈ A.resolventSet) :
    HasDerivAt (R A) (R A z * R A z) z := by
  have c : ContinuousAt (R A) z :=
    (TauCeti.LinearPMap.analyticAt_resolvent hz).continuousAt.comp (continuousAt_id.neg)
  rw [hasDerivAt_iff_tendsto_slope]
  refine ((c.mul (continuousAt_const (y := R A z))).tendsto.mono_left nhdsWithin_le_nhds).congr' ?_
  have d : ∀ᶠ w : ℂ in 𝓝 z, -w ∈ A.resolventSet :=
    continuous_neg.continuousAt.eventually (A.isOpen_resolventSet.mem_nhds hz)
  filter_upwards [d.filter_mono nhdsWithin_le_nhds,self_mem_nhdsWithin] with w hw h
  have e := LinearPMap.resolvent_sub_resolvent hw hz
  rw [neg_sub_neg] at e
  rw [slope_def_module]
  change R A w * R A z = (w-z)⁻¹ • (A.resolvent (-w) - A.resolvent (-z))
  rw [e,inv_smul_smul₀ (sub_ne_zero.mpr h)]
  rfl

variable {G : E → E → Prop} {U : ℝ → E →L[ℂ] E} {C ω : ℝ}
theorem lap_inverse (p : Generation.Realizes G A) (u : Generation.CZero G U)
    (g : ∀ t : ℝ, 0 < t → ‖U t‖ ≤ C * Real.exp (ω*t)) (hz : ω < (-z).re) :
    -z ∈ A.resolventSet ∧ ∀ x, R A z x = Generation.lap U (-z) x := by
  obtain ⟨B,e,q⟩ := Generation.lap_graph u g hz
  have s (y : E) := (p _ _).mp ((q (B y) y).mpr rfl)
  have r : A.IsResolventAt (-z) B := by
    refine ⟨fun y => (s y).choose,fun y => ?_,fun x => ?_⟩
    · rw [(s y).choose_spec,neg_sub,sub_sub_cancel]
    · apply (q _ _).mp
      rw [p,sub_right_comm,sub_self,zero_sub,neg_neg]
      exact ⟨x.property,rfl⟩
  exact ⟨r.mem_resolventSet,by rw [R,LinearPMap.resolvent_eq_of_isResolventAt r]; exact e⟩

end Toda.Sector
