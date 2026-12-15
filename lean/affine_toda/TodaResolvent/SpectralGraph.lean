module

public import TodaResolvent.RieszBirman
public import TodaResolvent.RieszWeak

/-! A factored multiplication perturbation of the actual weak H² graph. -/
@[expose] public section
noncomputable section
namespace Toda.Isolated
open Filter Topology MeasureTheory Toda.Domain Toda.Riesz Toda.WeakDomain
variable {ι : Type*} [Fintype ι] {V V₀ : ℝ → ι → ι → ℂ}
  {F : Type*} [NormedAddCommGroup F] [NormedSpace ℂ F]
  {L : State ι →L[ℂ] F} {B : F →L[ℂ] State ι}

def Factors (V₀ V : ℝ → ι → ι → ℂ) (L : State ι →L[ℂ] F) (B : F →L[ℂ] State ι) : Prop :=
  ∀ (u : State ι) i, ∀ᵐ x : ℝ, B (L u) i x = ∑ j, (V x i j - V₀ x i j) * u j x

theorem graph (z : ℂ) (h : Factors V₀ V L B) :
    Graph V z = shifted (Graph V₀ z) L B := by
  funext u r
  apply propext
  have eq (f : FieldVec ι) (a : ∀ i, u i =ᵐ[volume] f i) (i : ι) :
      ∀ᵐ x : ℝ, applyV V f i x - z * f i x - r i x =
        applyV V₀ f i x - z * f i x - (r - B (L u)) i x := by
    filter_upwards [h u i,ae_all_iff.mpr a,Lp.coeFn_sub (r i) (B (L u) i)] with x b t s
    simp only [Pi.sub_apply,s,b,applyV,t,sub_mul,Finset.sum_sub_distrib]
    ring
  constructor
  · rintro ⟨f,g,k,d,a,p⟩
    refine ⟨f,g,k,d,a,fun i => ?_⟩
    filter_upwards [eq f a i,p i] with x e q using q.trans e
  · rintro ⟨f,g,k,d,a,p⟩
    refine ⟨f,g,k,d,a,fun i => ?_⟩
    filter_upwards [eq f a i,p i] with x e q using q.trans e.symm

end Toda.Isolated
