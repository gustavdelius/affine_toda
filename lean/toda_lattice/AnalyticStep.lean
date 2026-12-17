import BoundedMul
open MeasureTheory Filter Topology Toda.Cylinder
open scoped ComplexConjugate BoundedContinuousFunction
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {D : Type} [Fintype D] {ν : Measure (Field D)}

theorem multiply_form (f : Field D →ᵇ ℂ) (x y : Slice ν) :
    inner ℂ y (multiply ν f x) = inner ℂ (multiply ν (star f) y) x := by
  rw [L2.inner_def,L2.inner_def]
  apply integral_congr_ae
  filter_upwards [multiply_ae f x,multiply_ae (star f) y] with t hx hy
  rw [hx,hy,RCLike.inner_apply,RCLike.inner_apply]
  change f t * x t * conj (y t) = x t * conj (conj (f t) * y t)
  rw [map_mul,starRingEnd_self_apply]
  ring

variable [IsProbabilityMeasure ν]

def sandwich (ν : Measure (Field D)) [IsProbabilityMeasure ν] (f : Field D →ᵇ ℂ) :=
  multiply ν f * ((freeHalf D).pair ν).op * multiply ν f

theorem sandwich_eq (f : Field D →ᵇ ℂ) (m : Factor D) (b : ℝ)
    (he : ∀ s t, f s * f t = (Real.exp b:ℂ) * (m.f s * m.f t)) :
    sandwich ν f = (Real.exp b:ℂ) • (m.pair ν).op := by
  apply ContinuousLinearMap.ext
  intro x
  apply ext_inner_left ℂ
  intro y
  change inner ℂ y (multiply ν f (((freeHalf D).pair ν).op (multiply ν f x))) =
    inner ℂ y ((Real.exp b:ℂ) • (m.pair ν).op x)
  rw [multiply_form,Factor.kernel_matrix,inner_smul_right,Factor.kernel_matrix,← integral_const_mul]
  apply integral_congr_ae
  filter_upwards [Measure.quasiMeasurePreserving_fst.ae_eq_comp (multiply_ae (star f) y),
    Measure.quasiMeasurePreserving_snd.ae_eq_comp (multiply_ae f x)] with z hy hx
  simp only [Function.comp_apply] at hy hx
  rw [hy,hx]
  have h : (star f) z.1 = conj (f z.1) := rfl
  simp only [Factor.kernel,freeHalf,h,map_mul,starRingEnd_self_apply]
  linear_combination (↑(Real.exp (-‖z.1 - z.2‖^2/2)) * (x z.2 * conj (y z.1))) * he z.1 z.2

def family (ν : Measure (Field D)) [IsProbabilityMeasure ν] (a : ℝ) (f : Field D →ᵇ ℂ)
    (z : ℂ) := (a:ℂ) • sandwich ν (NormedSpace.exp (z • f))

theorem family_diff (a : ℝ) (f : Field D →ᵇ ℂ) (n : ℕ) :
    Differentiable ℂ (fun z => family ν a f z ^ n) := by
  have he : Differentiable ℂ (NormedSpace.exp : (Field D →ᵇ ℂ) → (Field D →ᵇ ℂ)) :=
    fun _ => (NormedSpace.exp_analytic (𝕂 := ℂ) _).differentiableAt
  have hm := (multiply ν).differentiable.comp (he.comp
    ((differentiable_id (𝕜 := ℂ) (E := ℂ)).smul (differentiable_const f)))
  exact (((hm.mul (differentiable_const ((freeHalf D).pair ν).op)).mul hm).const_smul (a:ℂ)).pow n

theorem family_schwarz (a : ℝ) (f : Field D →ᵇ ℂ) (n : ℕ) {M : ℝ}
    (hb : ∀ z : ℂ, ‖z‖ ≤ 1 → ‖family ν a f z ^ n‖ ≤ M)
    {z : ℂ} (hz : ‖z‖ < 1) :
    ‖family ν a f z ^ n - family ν a f 0 ^ n‖ ≤ 2 * M * ‖z‖ := by
  have h := Complex.dist_le_div_mul_dist_of_mapsTo_ball
    (c := 0) (R₁ := 1) (R₂ := 2*M) (z := z) (family_diff (ν := ν) a f n).differentiableOn
  rw [← dist_eq_norm]
  simpa only [div_one,dist_zero_right] using h (fun w hw => by
    rw [Metric.mem_ball,dist_zero_right] at hw
    rw [Metric.mem_closedBall,dist_eq_norm,two_mul]
    exact (norm_sub_le _ _).trans (add_le_add (hb w hw.le) (hb 0 (by simp))))
    (by simpa [Metric.mem_ball] using hz)

end Toda.Transfer
