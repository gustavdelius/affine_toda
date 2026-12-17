module

public import TodaSpectral.Threshold
public import Mathlib.LinearAlgebra.Eigenspace.Zero

/-! Local determinant reduction. The analytic comparison with an isolated
spectral block is an input. Its determinant order is a conclusion. -/
@[expose] public section
noncomputable section
namespace Toda.Multiplicity
open Filter Topology Module
variable {E : Type*} [AddCommGroup E] [Module ℂ E] [FiniteDimensional ℂ E]
variable {z : ℂ} {d g : ℂ → ℂ} {N : Module.End ℂ E}

def block (N : Module.End ℂ E) (w : ℂ) := LinearMap.det (algebraMap ℂ (Module.End ℂ E) w - N)

theorem power (hn : IsNilpotent N) (w : ℂ) :
    block N w = w ^ finrank ℂ E := by
  rw [block, ← LinearMap.eval_charpoly, hn.charpoly_eq_X_pow_finrank]
  simp

theorem order (hn : IsNilpotent N) (hg : AnalyticAt ℂ g z) (nz : g z ≠ 0)
    (red : d =ᶠ[𝓝[≠] z] fun w => g w * block N (w-z)) :
    meromorphicOrderAt d z = finrank ℂ E := by
  have h : d =ᶠ[𝓝[≠] z] g * ((· - z) ^ finrank ℂ E) := by
    simpa only [power hn, Pi.mul_def, Pi.pow_def] using red
  have hm : MeromorphicAt ((· - z) ^ finrank ℂ E) z :=
    (analyticAt_id.sub analyticAt_const).meromorphicAt.pow _
  rw [meromorphicOrderAt_congr h, meromorphicOrderAt_mul hg.meromorphicAt hm,
    hg.meromorphicOrderAt_eq, hg.analyticOrderAt_eq_zero.mpr nz, meromorphicOrderAt_pow_id_sub_const]
  simp

theorem count {ι : Type*} [Fintype ι] (X : ι → ℂ → ℂ) (hn : IsNilpotent N)
    (hg : AnalyticAt ℂ g z) (nz : g z ≠ 0)
    (red : d =ᶠ[𝓝[≠] z] fun w => g w * block N (w-z))
    (mer : ∀ i, MeromorphicAt (X i) z)
    (eqn : d =ᶠ[𝓝[≠] z] fun w => ∏ i, X i w) :
    (finrank ℂ E : WithTop ℤ) = ∑ i, meromorphicOrderAt (X i) z :=
  Toda.Threshold.net_count X d _ mer eqn (order hn hg nz red)

end Toda.Multiplicity
