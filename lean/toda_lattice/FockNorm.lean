import FockRow
open Real Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ} {R I : Type} [Fintype R]

theorem weight_pos (n : Index W R → ℕ) : 0 < value r n :=
  Finset.prod_pos fun j _ => pow_pos (decay_pos j.1) _

theorem weight_le (n : Index W R → ℕ) : value r n ≤ 1 :=
  Finset.prod_le_one₀ (fun j _ => (pow_pos (decay_pos j.1) _).le)
    (fun j _ => pow_le_one₀ (decay_pos j.1).le (decay_lt j.1).le)

variable [DecidableEq R]

namespace Model
variable {e : (Index W R → ℕ) ↪ I} (m : Model e)

theorem power (x : States W R) (k : ℕ) (n : Index W R → ℕ) :
    m.embed ((K W R ^ k) x) (e n) =
      (((m.ρ * value r n)^k:ℝ):ℂ) * m.embed x (e n) := by
  induction k with
  | zero => rw [pow_zero,pow_zero,Complex.ofReal_one,one_mul]; rfl
  | succ k ih =>
    rw [pow_succ',mul_apply_eq_comp,m.diagonal,ih,
      pow_succ',Complex.ofReal_mul (m.ρ * value r n),mul_assoc]

theorem norm_eq : ‖K W R‖ = m.ρ := by
  apply le_antisymm
  · apply ContinuousLinearMap.opNorm_le_bound _ m.pos.le
    intro x
    rw [← m.embed.norm_map (K W R x),← m.embed.norm_map x]
    have hn : m.ρ * ‖m.embed x‖ = ‖(m.ρ:ℂ) • m.embed x‖ := by
      rw [norm_smul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos m.pos]
    rw [hn]
    refine lp.norm_mono (by norm_num) fun i => ?_
    by_cases hi : i ∈ Set.range e
    · obtain ⟨n,rfl⟩ := hi
      change ‖m.embed (K W R x) (e n)‖ ≤ ‖(m.ρ:ℂ) * m.embed x (e n)‖
      rw [diagonal,norm_mul,norm_mul,Complex.norm_real,Complex.norm_real,Real.norm_eq_abs,
        Real.norm_eq_abs,abs_of_pos m.pos,abs_of_pos (mul_pos m.pos (weight_pos _))]
      exact mul_le_mul_of_nonneg_right (mul_le_of_le_one_right m.pos.le (weight_le _))
        (norm_nonneg _)
    · rw [outside m hi,norm_zero]; exact norm_nonneg _
  · have hn : 0 < ‖coherent m.c (0 : Field (Index W R))‖ := by
      rw [← m.embed.norm_map,m.on_vector,norm_pos_iff]
      intro he
      have h := vector_inner e (0 : Field (Index W R)) 0
      simp [he] at h
    have hb := (K W R).le_opNorm (coherent m.c 0)
    rw [act,show times r (0 : Field (Index W R)) = 0 by ext; simp [times],
      norm_smul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos m.pos] at hb
    exact le_of_mul_le_mul_right hb hn

end Model
end Toda.Cylinder.Sine
