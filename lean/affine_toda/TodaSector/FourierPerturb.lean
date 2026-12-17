module

public import TodaGeneration.GenSemigroup

/-! A bounded complex perturbation of a graph with real numerical range
yields a generator with the corresponding half-strip estimate. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Toda.Generation (Realizes Sharp CZero maximal_map generate)
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
  {G : E → E → Prop} {μ v : ℝ}

theorem perturb_range (h : ∀ x y, G x y → ‖x‖ = 1 →
    μ ≤ (inner ℂ x y).re ∧ (inner ℂ x y).im = 0)
    (D : E →L[ℂ] E) (q : ‖D‖ ≤ v) {A : E →ₗ.[ℂ] E}
    (r : Realizes (fun x y => G x (y - D x)) A) (x : A.domain) (p : ‖(x:E)‖ = 1) :
    μ-v ≤ (inner ℂ (x:E) (-A x)).re ∧ |(inner ℂ (x:E) (-A x)).im| ≤ v := by
  have f : G x.val (-A x - D x.val) :=
    (r x.val (-A x)).mpr ⟨x.property,(neg_neg _).symm⟩
  obtain ⟨a,b⟩ := h _ _ f p
  rw [inner_sub_right,Complex.sub_re] at a
  rw [inner_sub_right,Complex.sub_im,sub_eq_zero] at b
  have g : ‖inner ℂ x.val (D x.val)‖ ≤ v := by
    refine (norm_inner_le_norm (𝕜 := ℂ) x.val (D x.val)).trans ?_
    rw [p,one_mul]
    exact (D.le_opNorm _).trans (by rwa [p,mul_one])
  refine ⟨?_,?_⟩
  · have l := (abs_le.mp ((Complex.abs_re_le_norm _).trans g)).1
    linarith
  · rw [b]
    exact (Complex.abs_im_le_norm _).trans g

variable [CompleteSpace E]

theorem perturb (res : Sharp G)
    (h : ∀ x y, G x y → ‖x‖ = 1 → μ ≤ (inner ℂ x y).re ∧ (inner ℂ x y).im = 0)
    (D : E →L[ℂ] E) (q : ‖D‖ ≤ v) :
    ∃ (A : E →ₗ.[ℂ] E) (U : ℝ → E →L[ℂ] E),
      Dense (A.domain : Set E) ∧ Realizes (fun x y => G x (y - D x)) A ∧ CZero (fun x y => G x (y - D x)) U ∧
      ∀ x : A.domain, ‖(x:E)‖ = 1 →
        μ-v ≤ (inner ℂ (x:E) (-A x)).re ∧ |(inner ℂ (x:E) (-A x)).im| ≤ v := by
  obtain ⟨A,r,d,_⟩ := maximal_map res
  obtain ⟨U,u⟩ := generate G res D
  refine ⟨(-D.toLinearMap) +ᵥ A,U,?_,r.perturb D,u,perturb_range h D q (r.perturb D)⟩
  rw [LinearPMap.vadd_domain]
  exact d

end Toda.Sector
