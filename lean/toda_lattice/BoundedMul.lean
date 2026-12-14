import AbsKernel
import Mathlib.Topology.ContinuousMap.Bounded.Normed
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Complex.Schwarz
open scoped BoundedContinuousFunction
open Filter MeasureTheory
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {D : Type} [Fintype D] {ν : Measure (Field D)}

theorem bounded_mul_mem (f : Field D →ᵇ ℂ) (x : Slice ν) :
    MemLp (fun t => f t * x t) 2 ν := by
  refine ((Lp.memLp x).const_mul (‖f‖:ℂ)).mono
    (f.continuous.aestronglyMeasurable.mul (Lp.memLp x).aestronglyMeasurable) ?_
  refine Eventually.of_forall fun t => ?_
  simp only [norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg (norm_nonneg _)]
  exact mul_le_mul_of_nonneg_right (f.norm_coe_le_norm _) (norm_nonneg _)

def pointMul (f : Field D →ᵇ ℂ) (x : Slice ν) := (bounded_mul_mem f x).toLp _

theorem pointMul_ae (f : Field D →ᵇ ℂ) (x : Slice ν) :
    ⇑(pointMul f x) =ᵐ[ν] fun t => f t * x t := (bounded_mul_mem f x).coeFn_toLp

theorem pointMul_bound (f : Field D →ᵇ ℂ) (x : Slice ν) :
    ‖pointMul f x‖ ≤ ‖f‖ * ‖x‖ := by
  apply Lp.norm_le_mul_norm_of_ae_le_mul
  filter_upwards [pointMul_ae f x] with t ht
  rw [ht,norm_mul]
  exact mul_le_mul_of_nonneg_right (f.norm_coe_le_norm _) (norm_nonneg _)

def times (ν : Measure (Field D)) (f : Field D →ᵇ ℂ) : Slice ν →L[ℂ] Slice ν :=
  LinearMap.mkContinuous
    { toFun := pointMul f
      map_add' := by
        intro x y
        apply Lp.ext
        filter_upwards [pointMul_ae f (x+y),Lp.coeFn_add x y,
          Lp.coeFn_add (pointMul f x) (pointMul f y),pointMul_ae f x,pointMul_ae f y]
          with t h1 h2 h3 h4 h5
        rw [h1,h2,h3,Pi.add_apply,Pi.add_apply,h4,h5,mul_add]
      map_smul' := by
        intro c x
        apply Lp.ext
        filter_upwards [pointMul_ae f (c • x),Lp.coeFn_smul c x,
          Lp.coeFn_smul c (pointMul f x),pointMul_ae f x] with t h1 h2 h3 h4
        simp [h1,h2,h3,h4,mul_left_comm] }
    ‖f‖ (pointMul_bound f)

def multiply (ν : Measure (Field D)) :
    (Field D →ᵇ ℂ) →L[ℂ] (Slice ν →L[ℂ] Slice ν) :=
  LinearMap.mkContinuous
    { toFun := times ν
      map_add' := by
        intro f g
        apply ContinuousLinearMap.ext
        intro x
        change pointMul (f+g) x = pointMul f x + pointMul g x
        apply Lp.ext
        filter_upwards [pointMul_ae (f+g) x,Lp.coeFn_add (pointMul f x) (pointMul g x),
          pointMul_ae f x,pointMul_ae g x] with t h1 h2 h3 h4
        rw [h1,h2,Pi.add_apply,h3,h4]
        exact add_mul _ _ _
      map_smul' := by
        intro c f
        apply ContinuousLinearMap.ext
        intro x
        change pointMul (c • f) x = c • pointMul f x
        apply Lp.ext
        filter_upwards [pointMul_ae (c • f) x,Lp.coeFn_smul c (pointMul f x),
          pointMul_ae f x] with t h1 h2 h3
        simp [h1,h2,h3,mul_assoc] }
    1 (by
      intro f
      rw [one_mul]
      exact ContinuousLinearMap.opNorm_le_bound (times ν f) (norm_nonneg _) (pointMul_bound f))

theorem multiply_ae (f : Field D →ᵇ ℂ) (x : Slice ν) :
    ⇑(multiply ν f x) =ᵐ[ν] fun t => f t * x t := pointMul_ae f x

omit [Fintype D] in
theorem exp_eval (f : Field D →ᵇ ℂ) (t : Field D) :
    (NormedSpace.exp f) t = Complex.exp (f t) := by
  let e : (Field D →ᵇ ℂ) →+* ℂ :=
    { toFun := fun g => g t
      map_zero' := rfl
      map_add' := fun _ _ => rfl
      map_one' := rfl
      map_mul' := fun _ _ => rfl }
  have he : Continuous e := by
    change Continuous (fun g : Field D →ᵇ ℂ => g t)
    fun_prop
  rw [Complex.exp_eq_exp_ℂ]
  exact NormedSpace.map_exp e he f

end Toda.Transfer
