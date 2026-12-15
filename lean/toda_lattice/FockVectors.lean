import OccupationSum
import GramIsometry
import ModeGaussian
open Real
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

abbrev Space (I : Type) := lp (fun _ : I => ℂ) 2

variable {D I : Type} [Fintype D] (e : (D → ℕ) ↪ I)

def coeff (u : Field D) : I → ℂ :=
  Function.extend e (fun n => (monomial u n:ℂ)) 0

theorem coeff_on (u : Field D) (n : D → ℕ) : coeff e u (e n) = monomial u n :=
  e.injective.extend_apply _ _ _

theorem coeff_off (u : Field D) {i : I} (hi : i ∉ Set.range e) : coeff e u i = 0 :=
  Function.extend_apply' _ _ _ hi

theorem coeff_sum (u v : Field D) :
    HasSum (fun i => inner ℂ (coeff e u i) (coeff e v i)) (exp (inner ℝ u v):ℂ) := by
  rw [← e.injective.hasSum_iff (by
    intro i hi
    simp only [coeff_off e u hi,inner_zero_left])]
  refine (Complex.hasSum_ofReal.mpr (monomial_sum u v)).congr_fun fun n => ?_
  change inner ℂ (coeff e u (e n)) (coeff e v (e n)) = _
  rw [coeff_on,coeff_on,RCLike.inner_apply,Complex.conj_ofReal,← Complex.ofReal_mul,mul_comm]

def vector (u : Field D) : Space I := by
  refine ⟨coeff e u,(memℓp_gen_iff (by norm_num : 0 < (2:ENNReal).toReal)).mpr ?_⟩
  have h := (coeff_sum e u u).summable.norm
  simpa [inner_self_eq_norm_sq_to_K] using h

theorem vector_inner (u v : Field D) :
    inner ℂ (vector e u) (vector e v) = (exp (inner ℝ u v):ℂ) :=
  (coeff_sum e u v).tsum_eq

def value (d : D → ℝ) (n : D → ℕ) : ℝ := ∏ j, (d j)^(n j)

theorem vector_times (d : D → ℝ) (u : Field D) (n : D → ℕ) :
    vector e (times d u) (e n) = (value d n:ℂ) * vector e u (e n) := by
  change coeff e _ _ = _ * coeff e _ _
  rw [coeff_on,coeff_on,← Complex.ofReal_mul]
  simp only [monomial,value,← Finset.prod_mul_distrib]
  congr 1
  refine Finset.prod_congr rfl fun j _ => ?_
  change (d j * u j) ^ n j / _ = _
  rw [mul_pow,mul_div_assoc]

end Toda.Cylinder.Sine
