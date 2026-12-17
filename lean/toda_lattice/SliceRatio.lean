import SliceEnergy
open MeasureTheory Matrix Toda.Density
open scoped ENNReal RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder
variable {R J : Type} [Fintype R] [DecidableEq R] [Fintype J] {T W : ℕ}

abbrev rowLaw (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :=
  free (covariance R (green 0 W))

abbrev paths (T W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :=
  Measure.pi (fun _ : Time T => rowLaw W R)

def timeWeight (x : Time T → Row W R) : ℂ := (Real.exp (-timeSq x/2) : ℂ)

/-- Reweight the product of the spatial Gaussians by all temporal bonds.
The unknown positive scalar is common to every test function. -/
theorem comparison (T W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    ∃ c : ℝ, 0 < c ∧ ∀ f : Field (Site T W × R) → ℂ, Measurable f →
      (∫ x, timeWeight x * f (joinRows T W R x) ∂paths T W R) =
      (c:ℂ) * ∫ y, f y ∂free (covariance R (green T W)) := by
  let e := joinRows T W R
  let μ := free (covariance R (green T W))
  let ρ := Measure.pi (fun _ : Time T => (volume : Measure (Row W R)))
  let P := fun x => energy (covariance R (laplacian T W)) (e x)
  let Q := fun x : Time T → Row W R => ∑ t, energy (covariance R (laplacian 0 W)) (x t)
  have hp : Measurable P := (energy_cont _).measurable.comp e.continuous.measurable
  have hq : Measurable Q := by
    unfold Q
    exact Finset.measurable_sum _ fun i _ => (energy_cont _).measurable.comp (measurable_pi_apply i)
  have hr : ρ.IsAddHaarMeasure := Measure.pi.isAddHaarMeasure (fun _ : Time T => (volume : Measure (Row W R)))
  have hp' : Law (μ.map e.symm) ρ P :=
    law_map ρ e.symm (free_law (field_pos R T W) (field_inverse R T W)) hp
      (fun y => by unfold P; rw [e.apply_symm_apply])
  have hq' : Law (paths T W R) ρ Q :=
    law_pi _ (free_law (field_pos R 0 W) (field_inverse R 0 W)) (energy_cont _).measurable
  obtain ⟨a,ha,he⟩ := integral_law hp' hp
  obtain ⟨b,hb,hf⟩ := integral_law hq' hq
  refine ⟨b/a,div_pos hb ha,fun f h => ?_⟩
  have hi := he (fun x => f (e x))
  rw [integral_map (f := fun x => f (e x)) e.symm.continuous.measurable.aemeasurable
    (show Measurable (fun x => f (e x)) from h.comp e.continuous.measurable).aestronglyMeasurable] at hi
  simp only [e.apply_symm_apply] at hi
  have hrel (x) : (Real.exp (-Q x / 2) : ℂ) * (timeWeight x * f (e x)) =
      (Real.exp (-P x / 2) : ℂ) * f (e x) := by
    have h1 : P x = Q x + timeSq x := split_energy x
    rw [h1,neg_add,add_div,Real.exp_add,Complex.ofReal_mul,mul_assoc]; rfl
  change (∫ x, timeWeight x * f (e x) ∂paths T W R) = _ * ∫ y, f y ∂μ
  rw [hf,hi]
  simp_rw [hrel]
  rw [Complex.ofReal_div,← mul_assoc,div_mul_cancel₀ _ (Complex.ofReal_ne_zero.mpr ha.ne')]

theorem normalization (T W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    ∃ c : ℝ, 0 < c ∧ (∫ x, timeWeight x ∂paths T W R) = (c:ℂ) ∧
    ∀ f : Field (Site T W × R) → ℂ, Measurable f →
      (∫ x, timeWeight x * f (joinRows T W R x) ∂paths T W R) =
      (c:ℂ) * ∫ y, f y ∂free (covariance R (green T W)) := by
  obtain ⟨c,hc,h⟩ := comparison T W R
  exact ⟨c,hc,by simpa using h (fun _ => 1) measurable_const,h⟩

end Toda.Cylinder
