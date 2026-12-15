import GroundForm
open Real MeasureTheory Toda.Transfer
open scoped ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

theorem split_bell {a b c d e : ℝ} (h : a + b + c = d + e) :
    (exp (-a/2):ℂ) * exp (-b/2) * exp (-c/2) =
      (exp (-d/2):ℂ) * exp (-e/2) := by
  rw [← Complex.ofReal_mul,← Complex.ofReal_mul,← Complex.ofReal_mul,
    ← exp_add,← exp_add,← exp_add]
  congr 2
  linarith

theorem packet_kernel (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    ∃ ρ : ℝ, 0 < ρ ∧ ∀ (v : Field (Index W R)) (x : Row W R),
      (∫ y, (exp (-‖x-y‖^2/2):ℂ) * raw v y ∂rowLaw W R) =
        (ρ:ℂ) * exp (-(∑ j, (v j)^2 * r j)/2) * raw (times r v) x := by
  obtain ⟨a,ha,h⟩ := row_density W R
  obtain ⟨c,hc,hg⟩ := gaussian (d := fun j : Index W R => (r j)⁻¹)
    (fun j => inv_pos.mpr (decay_pos j.1))
  refine ⟨a*c,mul_pos ha hc,fun v x => ?_⟩
  have he (y : Row W R) :
      (exp (-energy (precision W R) y/2) : ℂ) * (exp (-‖x-y‖^2/2) * raw v y) =
      (ground x:ℂ) * (exp (-quad (fun j => (r j)⁻¹) (y-drift x)/2) * vertex v (B W R y)) := by
    rw [raw,ground,ground,← mul_assoc,← mul_assoc,← mul_assoc,
      split_bell (complete x y)]
  rw [h]
  simp_rw [he]
  rw [integral_const_mul,hg,raw,drift,LinearIsometryEquiv.apply_symm_apply,vertex,
    times_symm,vertex,Complex.ofReal_mul]
  simp only [div_inv_eq_mul]
  ring

theorem packet_action (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    ∃ ρ : ℝ, 0 < ρ ∧ ∀ v : Field (Index W R),
      transferStep W R (freeHalf _) (packet v) =
        ((ρ:ℂ) * exp (-(∑ j, (v j)^2 * r j)/2)) • packet (times r v) := by
  obtain ⟨ρ,hρ,h⟩ := packet_kernel W R
  refine ⟨ρ,hρ,fun v => ?_⟩
  let z := (ρ:ℂ) * exp (-(∑ j, (v j)^2 * r j)/2)
  refine act (packet_ae v) (g := fun x => z * raw (times r v) x) ?_ (h v)
  filter_upwards [Lp.coeFn_smul z (packet (times r v)),packet_ae (times r v)] with x hx he
  rw [hx,Pi.smul_apply,he,smul_eq_mul]

theorem packet_gram (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    ∃ c : ℝ, 0 < c ∧ ∀ u v : Field (Index W R),
      inner ℂ (packet u) (packet v) =
        (c:ℂ) * exp (-(∑ j, (v j-u j)^2 / stiff j)/2) := by
  obtain ⟨a,ha,h⟩ := row_density W R
  obtain ⟨c,hc,hg⟩ := gaussian (stiff_pos (W := W) (R := R))
  refine ⟨a*c,mul_pos ha hc,fun u v => ?_⟩
  have hi : inner ℂ (packet u) (packet v) =
      ∫ x, raw v x * conj (raw u x) ∂rowLaw W R := by
    rw [L2.inner_def]
    apply integral_congr_ae
    filter_upwards [packet_ae u,packet_ae v] with x hx hy
    rw [RCLike.inner_apply,hx,hy]
  have he (x : Row W R) :
      (exp (-energy (precision W R) x/2) : ℂ) * (raw v x * conj (raw u x)) =
        (exp (-quad stiff x/2) : ℂ) * vertex (v-u) (B W R x) := by
    have ht := split_bell (show energy (precision W R) x + form x + form x =
      quad stiff x + 0 by rw [doubled,add_zero])
    simp only [neg_zero,zero_div,exp_zero,Complex.ofReal_one,mul_one] at ht
    rw [raw,raw,ground,map_mul,Complex.conj_ofReal,vertex_diff,← ht]
    ring
  rw [hi,h]
  simp_rw [he]
  have hz := hg 0 (v-u)
  simp only [sub_zero,map_zero,vertex,inner_zero_left,Complex.ofReal_zero,zero_mul,
    Complex.exp_zero,mul_one,PiLp.sub_apply] at hz
  rw [show (∫ x, (exp (-quad stiff x/2) : ℂ) * vertex (v-u) (B W R x)) = _ from hz,
    Complex.ofReal_mul,mul_assoc]

end Toda.Cylinder.Sine
