import ModeGaussian
import SineRates
import RowAction
open Real MeasureTheory Toda.Transfer Toda.Density
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ} {R : Type}

def r (j : Index W R) := decay j.1
def stiff (j : Index W R) := (r j)⁻¹ - r j

theorem stiff_pos (j : Index W R) : 0 < stiff j := by
  have h := decay_lt j.1
  exact sub_pos.mpr (h.trans (one_lt_inv₀ (decay_pos j.1) |>.mpr h))

theorem square (j : Index W R) (x y : ℝ) :
    gap j.1 ^ 2 * y^2 + (x-y)^2 + (1-r j) * y^2 =
      (1-r j) * x^2 + (r j)⁻¹ * (y-r j*x)^2 := by
  have he : gap j.1 ^ 2 = (r j)⁻¹ + r j - 2 := by
    unfold r
    linarith [roots j.1]
  have hr : 0 < r j := decay_pos _
  rw [he]
  field_simp
  ring

variable [Fintype R] [DecidableEq R]

def form (x : Row W R) := quad (fun j => 1 - r j) x
def drift (x : Row W R) := (B W R).symm (times r (B W R x))

theorem complete (x y : Row W R) :
    energy (precision W R) y + ‖x-y‖^2 + form y =
      form x + quad (fun j => (r j)⁻¹) (y - drift x) := by
  rw [row_form,distance_form,form,form,quad,quad,quad,map_sub,drift,
    LinearIsometryEquiv.apply_symm_apply]
  simp only [← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun j _ => square j _ _

theorem doubled (x : Row W R) :
    energy (precision W R) x + form x + form x = quad stiff x := by
  rw [row_form,form,quad,quad,← Finset.sum_add_distrib,← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  change gap j.1 ^ 2 * (B W R x j)^2 + _ + _ = _
  unfold stiff r
  linear_combination (B W R x j)^2 * roots j.1

def ground (x : Row W R) := exp (-form x / 2)

theorem ground_bound (x : Row W R) : ground x ≤ 1 := by
  have hf : 0 ≤ form x :=
    Finset.sum_nonneg fun j _ => mul_nonneg (sub_nonneg.mpr (decay_lt j.1).le) (sq_nonneg _)
  exact exp_le_one_iff.mpr (by linarith)

theorem ground_cont : Continuous (ground (W := W) (R := R)) :=
  Real.continuous_exp.comp (((quad_cont (fun j : Index W R => 1-r j)).neg).div_const 2)

theorem row_density (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    ∃ c : ℝ, 0 < c ∧ ∀ f : Row W R → ℂ, (∫ x, f x ∂rowLaw W R) =
      (c:ℂ) * ∫ x, (exp (-energy (precision W R) x/2) : ℂ) * f x :=
  integral_law (free_law (field_pos R 0 W) (field_inverse R 0 W)) (energy_cont _).measurable

def raw (v : Field (Index W R)) (x : Row W R) := (ground x:ℂ) * vertex v (B W R x)

theorem raw_mem (v : Field (Index W R)) : MemLp (raw v) 2 (rowLaw W R) := by
  refine MemLp.of_bound ?_ 1 (Filter.Eventually.of_forall fun x => ?_)
  · exact ((Complex.continuous_ofReal.comp ground_cont).mul
      ((continuous_vertex v).comp (B W R).continuous)).aestronglyMeasurable
  rw [raw,norm_mul,norm_vertex,mul_one,Complex.norm_real,Real.norm_eq_abs,
    abs_of_pos (show 0 < ground x from exp_pos _)]
  exact ground_bound x

def packet (v : Field (Index W R)) : Slice (rowLaw W R) := (raw_mem v).toLp _

theorem packet_ae (v : Field (Index W R)) :
    ⇑(packet v) =ᵐ[rowLaw W R] raw v := (raw_mem v).coeFn_toLp

end Toda.Cylinder.Sine
