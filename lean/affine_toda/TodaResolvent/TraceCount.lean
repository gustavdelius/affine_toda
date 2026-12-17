module

public import TodaResolvent.TraceIntegral
public import TodaResolvent.RieszBlock
public import TodaSpectral.Threshold

/-! Isolated multiplicity from the trace of the resolvent difference.
There is no hypothesis about the order of d or a local block reduction. -/
@[expose] public section
noncomputable section
namespace Toda.Trace
open Filter Topology Toda.Riesz Module
variable {E T : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  [NormedAddCommGroup T] [NormedSpace ℂ T] [CompleteSpace T] [CompleteSpace E]
  {z : ℂ} {R R₀ : ℂ → E →L[ℂ] E} {D : ℂ → T} {d : ℂ → ℂ} {G : E → E → Prop}

theorem multiplicity (M : Model T E) (res : Resolves G R z) (free : AnalyticAt ℂ R₀ z)
    (mer : MeromorphicAt R z) (cont : ∀ᶠ w in 𝓝[≠] z, ContinuousAt D w)
    (delta : ∀ᶠ w in 𝓝[≠] z, M.op (D w) = R₀ w - R w)
    (trace : ∀ᶠ w in 𝓝[≠] z, M.tr (D w) = logDeriv d w)
    (hd : MeromorphicAt d z) (nz : ∀ᶠ w in 𝓝[≠] z, d w ≠ 0) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), FiniteDimensional ℂ (space R z r) ∧
      meromorphicOrderAt d z = finrank ℂ (space R z r) := by
  have nt : meromorphicOrderAt d z ≠ ⊤ := fun e =>
    (nz.and (meromorphicOrderAt_eq_top_iff.mp e)).exists.elim fun _ h => h.1 h.2
  lift meromorphicOrderAt d z to ℤ using nt with n hn
  filter_upwards [residue M free mer cont delta trace hd hn.symm, spectral res mer]
    with r hr hp
  obtain ⟨a,ha,ta⟩ := hr
  have e : ∀ x, M.op a (M.op a x) = M.op a x := by rw [ha]; exact hp.1
  have f := finite e (M.compact a)
  have t := ta.symm.trans (rank M a e)
  rw [ha] at f t
  have q : n = (finrank ℂ (space R z r) : ℤ) := by exact_mod_cast t
  exact ⟨f,by rw [q]; simp⟩

theorem count {ι : Type*} [Fintype ι] (X : ι → ℂ → ℂ) (M : Model T E)
    (res : Resolves G R z) (free : AnalyticAt ℂ R₀ z)
    (mer : MeromorphicAt R z) (cont : ∀ᶠ w in 𝓝[≠] z, ContinuousAt D w)
    (delta : ∀ᶠ w in 𝓝[≠] z, M.op (D w) = R₀ w - R w)
    (trace : ∀ᶠ w in 𝓝[≠] z, M.tr (D w) = logDeriv d w)
    (hd : MeromorphicAt d z) (nz : ∀ᶠ w in 𝓝[≠] z, d w ≠ 0)
    (hx : ∀ i, MeromorphicAt (X i) z)
    (p : d =ᶠ[𝓝[≠] z] fun w => ∏ i, X i w) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), Set.range (projection R z r) = {x | ∃ k, tower G k x} ∧
      FiniteDimensional ℂ (space R z r) ∧
      (finrank ℂ (space R z r) : WithTop ℤ) = ∑ i, meromorphicOrderAt (X i) z := by
  filter_upwards [multiplicity M res free mer cont delta trace hd nz, spectral res mer]
    with r hr hp
  exact ⟨hp.2.1,hr.1,Threshold.net_count X d _ hx p hr.2⟩

end Toda.Trace
