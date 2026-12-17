module

public import TodaFluctuation.JostContinuation
public import TodaFluctuation.Multiplicity

/-! Net multiplicity from Jost data off the real axis and a local spectral reduction. -/
@[expose] public section
noncomputable section
namespace Toda.Multiplicity
open Filter Topology Module Toda.Wronskian
variable {E : Type*} [AddCommGroup E] [Module ℂ E] [FiniteDimensional ℂ E]
variable {z : ℂ} {d g : ℂ → ℂ} {N : Module.End ℂ E}

theorem spectral_count {C ι : Type*} [DecidableEq C] [Fintype C] [Fintype ι]
    {V : Potential ι} {bar : Equiv.Perm C} {e : C → ι → ℂ}
    (X : C → ℂ → ℂ) (hn : IsNilpotent N) (hg : AnalyticAt ℂ g z) (nz : g z ≠ 0)
    (red : d =ᶠ[𝓝[≠] z] fun w => g w * block N (w-z))
    (mer : ∀ i, MeromorphicAt (X i) z)
    (h : ∀ᶠ w in 𝓝[≠] z, w.im ≠ 0 → Toda.Jost.Scattering V bar e w (d w) (fun i => X i w)) :
    (finrank ℂ E : WithTop ℤ) = ∑ i, meromorphicOrderAt (X i) z := by
  have hd : MeromorphicAt d z := by
    rw [MeromorphicAt.meromorphicAt_congr red]
    simp only [power hn]
    exact (hg.mul ((analyticAt_id.sub analyticAt_const).pow _)).meromorphicAt
  exact count X hn hg nz red mer (Toda.Jost.determinant_germ hd mer h)

end Toda.Multiplicity
