import PlanePair
open Filter Topology ContinuousLinearMap MeasureTheory ProbabilityTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {D J : Type} [Fintype D] [Fintype J]

abbrev Slice (ν : Measure (Field D)) := Lp ℂ 2 ν

structure Factor (D : Type) [Fintype D] where
  f : Field D → ℂ
  cont : Continuous f
  bound : ∀ x, ‖f x‖ ≤ 1

namespace Factor
variable (m : Factor D) (ν : Measure (Field D)) [IsProbabilityMeasure ν]

def plane (p x : Field D) := m.f x * vertex p x

theorem bound_plane (p x : Field D) : ‖m.plane p x‖ ≤ 1 := by
  simpa only [plane,norm_mul,norm_vertex,mul_one] using m.bound x

theorem mem (p : Field D) : MemLp (m.plane p) 2 ν :=
  MemLp.of_bound (m.cont.mul (continuous_vertex p)).aestronglyMeasurable 1
    (Eventually.of_forall (m.bound_plane p))

def wave (p : Field D) : Slice ν := (m.mem ν p).toLp _

theorem ae_wave (p : Field D) : ⇑(m.wave ν p) =ᵐ[ν] m.plane p := (m.mem ν p).coeFn_toLp

theorem matrix (p q : Field D) :
    inner ℂ (m.wave ν p) (m.wave ν q) =
      ∫ x, m.plane q x * conj (m.plane p x) ∂ν := by
  rw [L2.inner_def]
  apply integral_congr_ae
  filter_upwards [m.ae_wave ν p,m.ae_wave ν q] with x hx hy
  rw [hx,hy,RCLike.inner_apply]

theorem wave_bound (p : Field D) : ‖m.wave ν p‖ ≤ 1 := by
  have h : ‖inner ℂ (m.wave ν p) (m.wave ν p)‖ ≤ 1 := by
    rw [matrix]
    refine (norm_integral_le_of_norm_le_const (C := 1) (Eventually.of_forall fun x => ?_)).trans_eq (by simp)
    rw [norm_mul,RCLike.norm_conj]
    nlinarith [m.bound_plane p x,norm_nonneg (m.plane p x)]
  rw [inner_self_eq_norm_sq_to_K,norm_pow,RCLike.norm_ofReal,
    abs_of_nonneg (norm_nonneg _)] at h
  nlinarith

theorem wave_cont : Continuous (m.wave ν) := by
  have hc : Continuous (fun w : Field D × Field D =>
      inner ℂ (m.wave ν w.1) (m.wave ν w.2)) := by
    simp_rw [matrix]
    refine continuous_of_dominated ?_ ?_ (integrable_const (1:ℝ) (μ := ν)) ?_
    · intro w
      exact ((m.cont.mul (continuous_vertex _)).mul (Complex.continuous_conj.comp
        (m.cont.mul (continuous_vertex _)))).aestronglyMeasurable
    · refine fun w => Eventually.of_forall fun x => ?_
      rw [norm_mul,RCLike.norm_conj]
      exact (mul_le_of_le_one_left (norm_nonneg _) (m.bound_plane _ _)).trans (m.bound_plane _ _)
    · refine Eventually.of_forall fun x => ?_
      unfold plane vertex
      fun_prop
  rw [continuous_iff_continuousAt]
  intro p
  have hd : Continuous (fun q => ‖m.wave ν q - m.wave ν p‖^2) := by
    simp_rw [norm_sub_sq (𝕜 := ℂ),InnerProductSpace.norm_sq_eq_re_inner (𝕜 := ℂ)]
    have hr := Complex.continuous_re.comp hc
    exact ((hr.comp (continuous_id.prodMk continuous_id)).sub
      (continuous_const.mul (hr.comp (continuous_id.prodMk continuous_const)))).add continuous_const
  have he : Continuous (fun q => ‖m.wave ν q - m.wave ν p‖) := by
    simpa [Real.sqrt_sq (norm_nonneg _)] using hd.sqrt
  rw [ContinuousAt,tendsto_iff_norm_sub_tendsto_zero]
  simpa using he.tendsto p

end Factor
end Toda.Transfer
