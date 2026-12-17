import SineBasis
open MeasureTheory ProbabilityTheory Real Toda.Density
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {D : Type} [Fintype D]

def times (d : D → ℝ) (x : Field D) : Field D := WithLp.toLp 2 fun j => d j * x j

def rescale {d : D → ℝ} (hd : ∀ j, 0 < d j) : Field D ≃L[ℝ] Field D :=
  LinearEquiv.toContinuousLinearEquiv
    { toFun := times d
      invFun := times (fun j => (d j)⁻¹)
      left_inv := by intro x; ext j; exact inv_mul_cancel_left₀ (hd j).ne' _
      right_inv := by intro x; ext j; exact mul_inv_cancel_left₀ (hd j).ne' _
      map_add' := by intro x y; ext j; exact mul_add _ _ _
      map_smul' := by intro r x; ext j; exact mul_left_comm _ _ _ }

theorem times_symm (d : D → ℝ) (x y : Field D) : ⟪times d x,y⟫ = ⟪x,times d y⟫ := by
  simp only [EuclideanSpace.inner_eq_star_dotProduct,dotProduct,times,
    Pi.star_apply,star_trivial]
  exact Finset.sum_congr rfl fun i _ => by ring

theorem times_norm (d : D → ℝ) (x : Field D) :
    ‖times d x‖^2 = ∑ j, (d j)^2 * (x j)^2 := by
  simp [PiLp.norm_sq_eq_of_L2,times,Real.norm_eq_abs,mul_pow]

variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

abbrev B (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] := (basis W R).repr

def quad (d : Index W R → ℝ) (y : Row W R) : ℝ := ∑ j, d j * (B W R y j)^2

theorem quad_cont (d : Index W R → ℝ) : Continuous (quad d) := by
  unfold quad
  fun_prop

/-- The constant in the translated Gaussian Fourier integral is common to
all centres and all frequencies. -/
theorem gaussian {d : Index W R → ℝ} (hd : ∀ j, 0 < d j) :
    ∃ c : ℝ, 0 < c ∧ ∀ u : Row W R, ∀ v : Field (Index W R),
      (∫ y, (exp (-quad d (y-u)/2) : ℂ) * vertex v (B W R y)) =
        (c:ℂ) * (exp (-(∑ j, (v j)^2 / d j)/2) : ℂ) * vertex v (B W R u) := by
  let s := fun j => (√(d j))⁻¹
  have hs : ∀ j, 0 < s j := fun j => inv_pos.mpr (sqrt_pos.mpr (hd j))
  let e := (rescale hs).trans (B W R).symm.toContinuousLinearEquiv
  have he (x) : B W R (e x) = times s x := (B W R).apply_symm_apply _
  have hq (x) : ‖x‖^2 = quad d (e x) := by
    rw [quad,he,PiLp.norm_sq_eq_of_L2]
    refine Finset.sum_congr rfl fun j _ => ?_
    change ‖x j‖^2 = d j * ((√(d j))⁻¹ * x j)^2
    rw [Real.norm_eq_abs,sq_abs,mul_pow,inv_pow,Real.sq_sqrt (hd j).le,
      mul_inv_cancel_left₀ (hd j).ne']
  have hl := law_map volume e (standard_density (Index W R)) (quad_cont d).measurable hq
  obtain ⟨c,hc,h⟩ := integral_law hl (quad_cont d).measurable
  refine ⟨c⁻¹,inv_pos.mpr hc,fun u v => ?_⟩
  have h0 := h (fun y => vertex v (B W R y))
  rw [integral_map (f := fun y => vertex v (B W R y)) e.continuous.measurable.aemeasurable
    ((continuous_vertex v).comp (B W R).continuous).aestronglyMeasurable] at h0
  have hv (x) : vertex v (B W R (e x)) = vertex (times s v) x := by
    rw [he,vertex,vertex,times_symm]
  simp_rw [hv] at h0
  have hg : (∫ x, vertex (times s v) x ∂stdGaussian (Field (Index W R))) =
      (exp (-(∑ j, (v j)^2 / d j)/2):ℂ) := by
    change charFun (stdGaussian _) (times s v) = _
    have hn : ‖times s v‖^2 = ∑ j, (v j)^2 / d j := by
      rw [times_norm]
      refine Finset.sum_congr rfl fun j _ => ?_
      simp only [s,inv_pow,Real.sq_sqrt (hd j).le,div_eq_inv_mul]
    rw [charFun_stdGaussian,← hn,Complex.ofReal_exp]
    push_cast
    rfl
  rw [hg] at h0
  rw [← integral_add_right_eq_self _ u,h0,Complex.ofReal_inv,
    inv_mul_cancel_left₀ (Complex.ofReal_ne_zero.mpr hc.ne'),← integral_mul_const]
  apply integral_congr_ae
  exact Filter.Eventually.of_forall fun y => by
    dsimp only
    rw [add_sub_cancel_right,map_add,vertex,vertex,vertex,inner_add_left,
      Complex.ofReal_add,add_mul,Complex.exp_add,mul_assoc]

end Toda.Cylinder.Sine
