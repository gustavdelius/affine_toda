module

public import TodaResolvent.RegularData
public import Mathlib.Analysis.Calculus.ContDiff.Deriv

/-! The cyclic wave belongs to a differential algebra of spatially smooth
functions with analytic coefficients and phases. The algebra is closed
under differentiation in the spectral parameter. -/
@[expose] public section
noncomputable section
namespace Toda.HalfPlane
open Complex Filter Topology Toda.Regular Toda.Cyclic Toda.Probe
open scoped ContDiff

inductive Expr (z : ℂ) : (ℂ → ℝ → ℂ) → Prop
  | base {f : ℝ → ℂ} (h : ContDiff ℝ ∞ f) : Expr z (fun _ => f)
  | amp {a : ℂ → ℂ} (h : AnalyticAt ℂ a z) : Expr z (fun w _ => a w)
  | phase {a : ℂ → ℂ} (h : AnalyticAt ℂ a z) : Expr z (fun w x => exp (a w*x))
  | add {f g} (u : Expr z f) (v : Expr z g) : Expr z (f+g)
  | mul {f g} (u : Expr z f) (v : Expr z g) : Expr z (f*g)

variable {z : ℂ} {f : ℂ → ℝ → ℂ}

theorem spatial (a : Expr z f) (w : ℂ) : ContDiff ℝ ∞ (f w) := by
  induction a with
  | base h => exact h
  | amp _ => exact contDiff_const
  | phase _ => exact (contDiff_const.mul ofRealCLM.contDiff).cexp
  | add _ _ b c => exact b.add c
  | mul _ _ b c => exact b.mul c

theorem variation (a : Expr z f) : ∃ g, Expr z g ∧ ∀ᶠ w in 𝓝 z, Vary f (g w) w := by
  induction a with
  | base h =>
    obtain ⟨u,v⟩ := contDiff_infty_iff_deriv.mp h
    have h₀ : ContDiff ℝ ∞ (0 : ℝ → ℂ) := contDiff_const
    exact ⟨_,.base h₀,Eventually.of_forall fun w =>
      fixed ⟨u,(contDiff_infty_iff_deriv.mp v).1⟩⟩
  | amp h =>
    exact ⟨_,.amp h.deriv,h.eventually_analyticAt.mono fun w hw =>
      scale hw.differentiableAt.hasDerivAt⟩
  | phase h =>
    have e : ContDiff ℝ ∞ (fun x : ℝ => (x:ℂ)) := ofRealCLM.contDiff
    exact ⟨_,.mul (.phase h) (.mul (.amp h.deriv) (.base e)),
      h.eventually_analyticAt.mono fun w hw => exponential hw.differentiableAt.hasDerivAt⟩
  | add _ _ left right =>
    obtain ⟨_,u,h⟩ := left
    obtain ⟨_,v,k⟩ := right
    exact ⟨_,.add u v,(h.and k).mono fun _ hw => vary_add hw.1 hw.2⟩
  | mul a b left right =>
    obtain ⟨_,u,h⟩ := left
    obtain ⟨_,v,k⟩ := right
    exact ⟨_,.add (.mul u b) (.mul a v),(h.and k).mono fun _ hw => vary_mul hw.1 hw.2⟩

variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h) (ξ : ℂ) (j : ZMod h)
  {k A B : ℂ → ℂ}

theorem profile_expr (reg : ∀ i x, single m a ξ i x ≠ 0)
    (ak : AnalyticAt ℂ k z) (aA : AnalyticAt ℂ A z) (aB : AnalyticAt ℂ B z) :
    Expr z (fun w => profile m a b ξ (k w) (A w) (B w) j) := by
  have c (i) : ContDiff ℝ ∞ (base m a b ξ i) := by
    have ht : ContDiff ℝ ∞ (single m a ξ i) := by
      unfold single Toda.Classical.tau Toda.Classical.pulse
      exact contDiff_const.add (contDiff_const.mul
        (contDiff_const.mul ((ofRealCLM.contDiff.mul contDiff_const).sub
          contDiff_const) |>.add contDiff_const).cexp)
    unfold Toda.Regular.base
    simp only [div_eq_mul_inv]
    exact contDiff_const.mul (ht.fun_inv (reg i))
  have cu : ContDiff ℝ ∞ (U m a b ξ j) := (c j).sub (c (j-1))
  have cv : ContDiff ℝ ∞ (W m a b ξ j) := contDiff_const.sub cu
  exact .mul (.phase ak) (.add (.mul (.amp aA) (.base cu)) (.mul (.amp aB) (.base cv)))

theorem vary_profile (reg : ∀ i x, single m a ξ i x ≠ 0)
    (ak : AnalyticAt ℂ k z) (aA : AnalyticAt ℂ A z) (aB : AnalyticAt ℂ B z) :
    ∃ g, Vary (fun w => profile m a b ξ (k w) (A w) (B w) j) g z := by
  obtain ⟨g,_,hg⟩ := variation (profile_expr m a b ξ j reg ak aA aB)
  exact ⟨g z,hg.self_of_nhds⟩

end Toda.HalfPlane
