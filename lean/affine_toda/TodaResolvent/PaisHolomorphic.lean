module

public import TodaResolvent.PaisFredholm
public import Mathlib.Analysis.Complex.LocallyUniformLimit

/-! Analyticity in the energy variable from locally uniform quadrature
for each order and locally summable majorants. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Filter Topology Matrix

variable {U : Set ℂ}
private theorem diff_prod {I : Type*} (s : Finset I) (f : I → ℂ → ℂ)
    (h : ∀ i, DifferentiableOn ℂ (f i) U) :
    DifferentiableOn ℂ (fun z => ∏ i ∈ s, f i z) U := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    simp only [Finset.prod_insert hi]
    exact (h i).mul ih

variable {C : Type*} [Fintype C] {κ : ℂ → C → ℂ}

theorem diff_order (m : Grid C) (k : ℕ)
    (h : ∀ c, DifferentiableOn ℂ (fun z => κ z c) U)
    (nz : ∀ c, ∀ z ∈ U, κ z c ≠ 0) :
    DifferentiableOn ℂ (fun z => coefficient (κ z) m k) U := by
  have entry (i j) : DifferentiableOn ℂ (fun z => kernel (κ z) m.x m.P m.Q i j) U := by
    simp only [kernel,Matrix.of_apply,green]
    refine DifferentiableOn.fun_sum fun c _ => ?_
    refine DifferentiableOn.mul_const ?_ _
    refine DifferentiableOn.const_mul ?_ _
    refine DifferentiableOn.fun_div ?_ ((h c).const_mul 2)
      (fun z hz => mul_ne_zero two_ne_zero (nz c z hz))
    exact ((h c).neg.mul_const _).cexp
  simp only [coefficient,minors,det_apply',submatrix_apply]
  refine DifferentiableOn.fun_sum fun s _ => DifferentiableOn.fun_sum fun σ _ =>
    DifferentiableOn.const_mul ?_ _
  exact diff_prod _ (fun i z => kernel (κ z) m.x m.P m.Q (σ i).val i.val)
    (fun _ => entry _ _)

theorem analytic_series {a : ℕ → Grid C} {f : ℕ → ℂ → ℂ} {b : ℕ → ℝ}
    (hu : IsOpen U) (h : ∀ c, DifferentiableOn ℂ (fun z => κ z c) U)
    (nz : ∀ c, ∀ z ∈ U, κ z c ≠ 0)
    (l : ∀ k, TendstoLocallyUniformlyOn (fun j z => coefficient (κ z) (a j) k) (f k) atTop U)
    (s : Summable b)
    (d : ∀ z ∈ U, ∀ᶠ j in atTop, ∀ k, ‖coefficient (κ z) (a j) k‖ ≤ b k) :
    AnalyticOnNhd ℂ (fun z => ∑' k, f k z) U ∧
    ∀ z ∈ U, HasSum (fun k => deriv (f k) z) (deriv (fun w => ∑' k, f k w) z) ∧
      Tendsto (fun j => sampled (κ z) (a j)) atTop (𝓝 (∑' k, f k z)) := by
  have c (k) := (l k).differentiableOn (Eventually.of_forall fun j =>
    diff_order (a j) k h nz) hu
  have bd (k z) (hz : z ∈ U) : ‖f k z‖ ≤ b k :=
    le_of_tendsto ((l k).tendsto_at hz).norm ((d z hz).mono fun j hj => hj k)
  exact ⟨(Complex.differentiableOn_tsum_of_summable_norm s c hu bd).analyticOnNhd hu,
    fun z hz => ⟨Complex.hasSum_deriv_of_summable_norm s c hu bd hz,
      fredholm_limit (term := fun k => f k z)
        ⟨fun k => (l k).tendsto_at hz,b,s,d z hz⟩⟩⟩

end Toda.Pais
