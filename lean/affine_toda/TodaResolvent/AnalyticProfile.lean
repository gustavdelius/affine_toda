module

public import TodaResolvent.AnalyticWave
public import TodaResolvent.AnalyticTails

/-! Half-line analyticity, including transmission coefficients and reflected probes. -/
@[expose] public section
noncomputable section
namespace Toda.HalfPlane
open Toda.Classical Toda.Cyclic Toda.Regular Toda.Domain Complex MeasureTheory Filter Topology
variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h) (ξ : ℂ) (j : ZMod h)
variable {k A B : ℂ → ℂ} {z : ℂ}

private theorem combine {μ : Measure ℝ} {u v : ℂ → Lp ℂ 2 μ}
    (hu : AnalyticAt ℂ u z) (hv : AnalyticAt ℂ v z) (aA : AnalyticAt ℂ A z) (aB : AnalyticAt ℂ B z)
    (eu : ∀ᶠ w in 𝓝 z, ∀ᵐ x ∂μ, u w x = exp (k w*x) * U m a b ξ j x)
    (ev : ∀ᶠ w in 𝓝 z, ∀ᵐ x ∂μ, v w x = exp (k w*x) * W m a b ξ j x) :
    ∃ F : ℂ → Lp ℂ 2 μ, AnalyticAt ℂ F z ∧
      ∀ᶠ w in 𝓝 z, ∀ᵐ x ∂μ, F w x = profile m a b ξ (k w) (A w) (B w) j x := by
  refine ⟨_, (aA.smul hu).add (aB.smul hv), ?_⟩
  filter_upwards [eu,ev] with w h₁ h₂
  filter_upwards [h₁,h₂,Lp.coeFn_add (A w • u w) (B w • v w), Lp.coeFn_smul (A w) (u w),
    Lp.coeFn_smul (B w) (v w)] with x u₁ v₁ add smu smv
  change (A w • u w + B w • v w : Lp ℂ 2 μ) x = _
  simp only [Pi.add_apply, Pi.smul_apply, add, smu, smv, smul_eq_mul, u₁, v₁, profile]
  ring

theorem left_profile (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (ak : AnalyticAt ℂ k z) (p : 0 < (k z).re) (aA : AnalyticAt ℂ A z) (aB : AnalyticAt ℂ B z) :
    ∃ F : ℂ → Lp ℂ 2 leftMeasure, AnalyticAt ℂ F z ∧
      ∀ᶠ w in 𝓝 z, ∀ᵐ x ∂leftMeasure, F w x = profile m a b ξ (k w) (A w) (B w) j x := by
  obtain ⟨_,bu⟩ := bounded_U m a b ξ j hm ha reg
  obtain ⟨_,bv⟩ := bounded_W m a b ξ j hm ha reg
  have cu := continuous_U m a b ξ j reg
  have cv : Continuous (W m a b ξ j) := continuous_const.sub cu
  obtain ⟨_,hu,eu⟩ := left ak p cu (fun x _ => bu x)
  obtain ⟨_,hv,ev⟩ := left ak p cv (fun x _ => bv x)
  exact combine m a b ξ j hu hv aA aB eu ev

theorem right_profile (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (ak : AnalyticAt ℂ k z) (p : (k z).re < 0) (aA : AnalyticAt ℂ A z) (aB : AnalyticAt ℂ B z) :
    ∃ F : ℂ → Lp ℂ 2 rightMeasure, AnalyticAt ℂ F z ∧
      ∀ᶠ w in 𝓝 z, ∀ᵐ x ∂rightMeasure, F w x = profile m a b ξ (k w) (A w) (B w) j x := by
  obtain ⟨_,bu⟩ := bounded_U m a b ξ j hm ha reg
  obtain ⟨_,bv⟩ := bounded_W m a b ξ j hm ha reg
  have cu := continuous_U m a b ξ j reg
  have cv : Continuous (W m a b ξ j) := continuous_const.sub cu
  obtain ⟨_,hu,eu⟩ := right ak p cu (fun x _ => bu x)
  obtain ⟨_,hv,ev⟩ := right ak p cv (fun x _ => bv x)
  exact combine m a b ξ j hu hv aA aB eu ev

end Toda.HalfPlane
