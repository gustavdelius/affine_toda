module

public import TodaSector.Maximal
public import TauCeti.Analysis.InnerProductSpace.LinearPMap.SelfAdjoint

/-! Derive the sharp free estimates from a self-adjoint vacuum with nonnegative lower bound. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

open scoped InnerProductSpace
variable {P : E →ₗ.[ℂ] E} {μ : ℝ}

def graph (P : E →ₗ.[ℂ] E) (x y : E) : Prop := ∃ h : x ∈ P.domain, P ⟨x,h⟩ = y

def Floor (P : E →ₗ.[ℂ] E) (μ : ℝ) : Prop :=
  ∀ x : P.domain, μ * ‖(x:E)‖^2 ≤ (⟪(x:E),P x⟫_ℂ).re

variable (p : IsSelfAdjoint P) (m : 0 ≤ μ) (bnd : Floor P μ)

include m bnd in
omit [CompleteSpace E] in
theorem vacuum_lower (s : ℝ) (x : P.domain) :
    s * ‖(x:E)‖ ≤ ‖(-(s:ℂ)) • (x:E) - P x‖ := by
  rcases (norm_nonneg (x:E)).eq_or_lt with h|h
  · rw [← h,mul_zero]
    exact norm_nonneg _
  apply le_of_mul_le_mul_left _ h
  have g := (Complex.re_le_norm (-⟪(x:E),(-(s:ℂ)) • (x:E) - P x⟫_ℂ)).trans
    ((norm_neg _).le.trans (norm_inner_le_norm _ _))
  rw [neg_re,inner_sub_right,inner_smul_right,inner_self_eq_norm_sq_to_K,sub_re,
    neg_mul,neg_re,RCLike.ofReal_eq_complex_ofReal,← ofReal_pow,← ofReal_mul,ofReal_re] at g
  linarith [le_trans (mul_nonneg m (sq_nonneg ‖(x:E)‖)) (bnd x)]

include p m bnd in
theorem vacuum_sharp : Generation.Sharp (graph P) := by
  intro s hs
  have q := vacuum_lower m bnd s
  have r := LinearPMap.isResolventAt_resolvent
    (LinearPMap.mem_resolventSet_of_surjective_of_norm_le
      (p.smul_sub_surjective_of_norm_le hs q) hs q)
  let B := P.resolvent (-(s:ℂ))
  have d : ∀ x y : E, graph P x (y - (s:ℂ) • x) ↔ (-B) y = x := by
    intro x y
    rw [neg_apply,← map_neg]
    constructor
    · rintro ⟨hx,e⟩
      have f := r.apply_smul_sub ⟨x,hx⟩
      rw [e,neg_smul] at f
      change B (-y) = x
      change B (-((s:ℂ) • x) - (y - (s:ℂ) • x)) = x at f
      rwa [show -((s:ℂ) • x) - (y - (s:ℂ) • x) = -y by abel] at f
    · rintro rfl
      refine ⟨r.mem_domain (-y),?_⟩
      have f := r.smul_sub_apply (-y)
      rw [neg_smul] at f
      change P ⟨B (-y),_⟩ = y - (s:ℂ) • B (-y)
      change -((s:ℂ) • B (-y)) - P ⟨B (-y),_⟩ = -y at f
      have k := congrArg (fun w => -((s:ℂ) • B (-y)) - w) f
      simp only [sub_sub_cancel] at k
      exact k.trans (by abel)
  refine ⟨-B,d,?_,?_,by rw [norm_neg]; exact r.norm_le_inv hs q⟩
  · intro x y e
    have g := (d _ x).mpr e
    obtain ⟨u,h⟩ := g
    obtain ⟨_,j⟩ := (d _ y).mpr rfl
    have k := congrArg (fun w => w + (s:ℂ) • (-B) y) (h.symm.trans j)
    simpa only [sub_add_cancel] using k
  · refine p.dense_domain.mono ?_
    intro x hx
    exact ⟨P ⟨x,hx⟩ + (s:ℂ) • x, (d _ _).mp ⟨hx,(add_sub_cancel_right _ _).symm⟩⟩

end Toda.Sector
