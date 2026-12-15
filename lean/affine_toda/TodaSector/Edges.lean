module

public import TodaSector.Kernel
public import TodaSector.RectRight
public import TodaSector.RectTail
public import TodaSector.PrimitiveLinear

/-! Integrability in operator norm on the boundary of the half-strip. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

omit [CompleteSpace E] in
theorem edge_int {F : ℂ → E} {M : ℝ} (ht : 0 < t)
    (d : ∀ z : ℂ, c ≤ |z.im| → DifferentiableAt ℂ F z)
    (m : ∀ z : ℂ, c ≤ |z.im| → ‖F z‖ ≤ Real.exp (-t*z.re) * M)
    (y : ℝ) (hy : c ≤ |y|) :
    IntegrableOn (fun x : ℝ => F (x+y*I)) (Ioi b) := by
  have h : Continuous (fun x : ℝ => F (x+y*I)) := by
    refine continuous_iff_continuousAt.mpr fun x => ?_
    exact (d _ (by simpa using hy : c ≤ |((x:ℂ)+y*I).im|)).continuousAt.comp
      (f := fun x : ℝ => x+y*I) (by fun_prop)
  refine ((integrableOn_exp_mul_Ioi (neg_neg_of_pos ht) b).mul_const M).mono'
    h.aestronglyMeasurable (Eventually.of_forall fun x => ?_)
  simpa using m (x+y*I) (by simpa using hy)

omit [CompleteSpace E] in
theorem side_cont {F : ℂ → E} (d : ∀ z : ℂ, z.re ≤ a → DifferentiableAt ℂ F z) :
    Continuous (fun y : ℝ => F (a+y*I)) := by
  refine continuous_iff_continuousAt.mpr fun y => ?_
  exact (d (a+y*I) (by simp)).continuousAt.comp (f := fun y : ℝ => a+y*I) (by fun_prop)

variable (s : Strip A α v) (l : Left A) (ha : a < α) (hc : v < c) (ht : 0 < t)
include s l hc

theorem first_edge (h : c ≤ |z.im|) :
    ‖first A t z‖ ≤ Real.exp (-t*z.re) * (c-v)⁻¹ :=
  first_bound s l (sub_pos.mpr hc) (.inr (by linarith))

theorem second_edge (h : c ≤ |z.im|) :
    ‖second A t z‖ ≤ Real.exp (-t*z.re) * ((c-v)⁻¹)^2 :=
  second_bound s l (sub_pos.mpr hc) (.inr (by linarith))

include ht
theorem first_int (y : ℝ) (hy : c ≤ |y|) :
    IntegrableOn (fun x : ℝ => first A t (x+y*I)) (Ioi b) :=
  edge_int ht (fun _ h => (first_deriv (outside s l (sub_pos.mpr hc)
    (.inr (by linarith))) t).differentiableAt) (fun _ => first_edge s l hc) y hy

theorem second_int (y : ℝ) (hy : c ≤ |y|) :
    IntegrableOn (fun x : ℝ => second A t (x+y*I)) (Ioi b) :=
  edge_int ht (fun _ h => second_diff (outside s l (sub_pos.mpr hc)
    (.inr (by linarith))) t) (fun _ => second_edge s l hc) y hy

theorem first_zero (y : ℝ) (hy : c ≤ |y|) :
    Tendsto (fun x : ℝ => first A t (x+y*I)) atTop (𝓝 0) := by
  have g : Tendsto (fun x : ℝ => Real.exp (-t*x) * (c-v)⁻¹) atTop (𝓝 0) := by
    simpa only [Function.comp_def,id_eq,zero_mul] using
      (Real.tendsto_exp_atBot.comp (tendsto_id.const_mul_atTop_of_neg
        (neg_neg_of_pos ht))).mul_const (c-v)⁻¹
  exact squeeze_zero_norm (fun x => by
    simpa using first_edge s l hc (z := x+y*I) (t := t) (by simpa using hy)) g

include ha
theorem reduce (hp : 0 < c) :
    contour (second A t) a c = (t:ℂ) • contour (first A t) a c :=
  contour_eq_of_derivative hp (fun _ h => first_deriv (region s l ha hc h) t)
    (first_int s l hc ht) (second_int s l hc ht) (first_zero s l hc ht)
    ((side_cont (fun _ h => (first_deriv (region s l ha hc (.inl h)) t).differentiableAt)).intervalIntegrable _ _)
    ((side_cont (fun _ h => second_diff (region s l ha hc (.inl h)) t)).intervalIntegrable _ _)

end Toda.Sector
