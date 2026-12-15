import PacketAction
import PacketTotal
open Real MeasureTheory Toda.Transfer
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ} {R : Type}

def freqVec (u : Field (Index W R)) := times (fun j => √(stiff j)) u

theorem freq_surj : Function.Surjective (freqVec (W := W) (R := R)) := by
  intro v
  refine ⟨times (fun j => (√(stiff j))⁻¹) v,?_⟩
  ext j
  exact mul_inv_cancel_left₀ (sqrt_pos.mpr (stiff_pos j)).ne' _

theorem freq_step (u : Field (Index W R)) : times r (freqVec u) = freqVec (times r u) := by
  ext j
  exact mul_left_comm _ _ _

variable [Fintype R]

theorem noise (u : Field (Index W R)) :
    ∑ j, (freqVec u j)^2 * r j = ‖u‖^2 - ‖times r u‖^2 := by
  rw [times_norm,PiLp.norm_sq_eq_of_L2,← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  change (√(stiff j) * u j)^2 * r j = _
  rw [mul_pow,sq_sqrt (stiff_pos j).le,Real.norm_eq_abs,sq_abs,stiff]
  have hr : 0 < r j := decay_pos _
  field_simp

theorem separation (u v : Field (Index W R)) :
    ∑ j, (freqVec v j - freqVec u j)^2 / stiff j =
      ‖u‖^2 + ‖v‖^2 - 2 * ⟪u,v⟫ := by
  rw [show ‖u‖^2 + ‖v‖^2 - 2 * ⟪u,v⟫ = ‖u-v‖^2 by linarith [norm_sub_sq_real u v],norm_sub_rev,PiLp.norm_sq_eq_of_L2]
  refine Finset.sum_congr rfl fun j _ => ?_
  change (√(stiff j) * v j - √(stiff j) * u j)^2 / stiff j = ‖v j-u j‖^2
  rw [← mul_sub,mul_pow,sq_sqrt (stiff_pos j).le,Real.norm_eq_abs,sq_abs,
    mul_div_cancel_left₀ _ (stiff_pos j).ne']

variable [DecidableEq R]

def coherent (c : ℝ) (u : Field (Index W R)) :=
  ((exp (‖u‖^2/2) / √c : ℝ):ℂ) • packet (freqVec u)

theorem total {c : ℝ} (hc : 0 < c) {z : Slice (rowLaw W R)}
    (h : ∀ u, inner ℂ z (coherent c u) = 0) : z = 0 := by
  apply packet_total
  intro v
  obtain ⟨u,rfl⟩ := freq_surj v
  specialize h u
  rw [coherent,inner_smul_right] at h
  exact (mul_eq_zero.mp h).resolve_left (Complex.ofReal_ne_zero.mpr (by positivity))

theorem reflect (c : ℝ) (u : Field (Index W R)) :
    flip W R (coherent c u) = coherent c (-u) := by
  have hn : freqVec (-u) = -freqVec u := by ext j; simp [freqVec,times]
  rw [coherent,map_smul,packet_flip,coherent,norm_neg,hn]

theorem gram (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    ∃ c : ℝ, 0 < c ∧ ∀ u v : Field (Index W R),
      inner ℂ (coherent c u) (coherent c v) = (exp ⟪u,v⟫:ℂ) := by
  obtain ⟨c,hc,h⟩ := packet_gram W R
  refine ⟨c,hc,fun u v => ?_⟩
  rw [coherent,coherent,inner_smul_left,inner_smul_right,Complex.conj_ofReal,h,separation,
    ← Complex.ofReal_mul,← Complex.ofReal_mul,← Complex.ofReal_mul]
  congr 1
  have hs := sqrt_pos.mpr hc
  field_simp
  rw [sq_sqrt hc.le]
  rw [← exp_add,mul_comm _ c,mul_assoc,← exp_add]
  ring_nf

theorem evolution (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    ∃ ρ : ℝ, 0 < ρ ∧ ∀ (c : ℝ) (u : Field (Index W R)),
      transferStep W R (freeHalf _) (coherent c u) = (ρ:ℂ) • coherent c (times r u) := by
  obtain ⟨ρ,hρ,h⟩ := packet_action W R
  refine ⟨ρ,hρ,fun c u => ?_⟩
  rw [coherent,map_smul,h,noise,freq_step,coherent,smul_smul,smul_smul]
  congr 1
  rw [← Complex.ofReal_mul,← Complex.ofReal_mul,← Complex.ofReal_mul]
  congr 1
  rw [neg_sub,sub_div,exp_sub]
  have hp := (exp_pos (‖u‖^2 / 2)).ne'
  rw [div_eq_mul_inv _ (√c),div_eq_mul_inv _ (√c),div_eq_mul_inv (exp _) (exp _)]
  calc
    _ = (exp (‖u‖^2/2) * (exp (‖u‖^2/2))⁻¹) *
        (ρ * (exp (‖times r u‖^2/2) * (√c)⁻¹)) := by ring
    _ = _ := by rw [mul_inv_cancel₀ hp,one_mul]

end Toda.Cylinder.Sine
