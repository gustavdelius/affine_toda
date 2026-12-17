module

public import TodaResolvent.SpectralGraph
public import TodaResolvent.RieszResolvent

/-! Construct the resolvent used in the net count from the free graph. -/
@[expose] public section
noncomputable section
namespace Toda.Isolated
open Filter Topology Toda.Riesz Toda.WeakDomain

theorem inverse {ι : Type*} [Fintype ι] {V V₀ : ℝ → ι → ι → ℂ} {z : ℂ}
    {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
    {L : State ι →L[ℂ] F} {B : F →L[ℂ] State ι} {R₀ : ℂ → State ι →L[ℂ] State ι}
    (eq : Factors V₀ V L B) (a : AnalyticAt ℂ R₀ z) (h : Resolves (Graph V₀ z) R₀ z)
    (c : ∀ᶠ w in 𝓝 z, IsCompactOperator (L.comp ((R₀ w).comp B)))
    (no : ∃ᶠ w in 𝓝[≠] z, ¬ ∃ x, x ≠ 0 ∧ Graph V z x ((w-z) • x)) :
    Resolves (Graph V z) (resolvent L B R₀) z ∧ MeromorphicAt (resolvent L B R₀) z := by
  rw [graph z eq] at no ⊢
  exact resolvent_isolated _ _ _ a h c no

end Toda.Isolated
