import HeatProduct
import FockTrace
import FreeFraction

open Real MeasureTheory Toda.Transfer Toda.NN Toda.OS Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {P L : ℝ} [Fact (0 < P)]

def cost (P L : ℝ) (R : Type) [Fintype R] :=
  Fintype.card R * (exp (-(P/L)) / (1-exp (-(P/L)))^2)

theorem partition_bound (m : Mesh P L) (R : Type) [Fintype R] :
    partition m.W R (m.T+1) ≤ exp (cost P L R) := by
  have hp : 0 < P := Fact.out
  have hl : 0 < L := by rw [← m.space]; exact mul_pos (by positivity) m.pos
  let q := exp (-(P/L))
  have hq : 0 < q := exp_pos _
  have hu : q < 1 := exp_lt_one_iff.mpr (neg_neg_of_pos (div_pos hp hl))
  have h (j : Fin (m.W+1)) : decay j ^ (m.T+1) ≤ q ^ (j.val+1) := by
    have he := rate_majorant (k := m.T+1) m.pos m.space j
    rw [Nat.cast_add,Nat.cast_one,m.time] at he
    exact he
  have hb := geometric_product hq hu (fun j => pow_nonneg (decay_pos j).le _) h
  rw [partition,Fintype.prod_prod_type,Finset.prod_comm,cost,exp_nat_mul]
  simp only [r,Finset.prod_const,Finset.card_univ]
  exact pow_le_pow_left₀ (Finset.prod_nonneg fun j _ => inv_nonneg.mpr (sub_nonneg.mpr
    (pow_le_one₀ (decay_pos j).le (decay_lt j).le))) hb _

theorem free_ceiling (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :
    ‖K m.W R‖^(m.T+1) ≤ freeTrace m R := by
  let G := (freeHalf _).pair (rowLaw m.W R)
  have hc : G.positive := bare_positive (field_pos R 0 m.W).posSemidef
  obtain ⟨s,hp,hs,hv,_⟩ := Pair.vacuum hc ((freeHalf _).k_cont _) zero_lt_one
  have he (p) : G.v p = G.u p := by
    have h : (freeHalf (Site 0 m.W × R)).bar = freeHalf _ := by simp [Factor.bar,freeHalf]
    change (freeHalf _).bar.wave _ _ = (freeHalf _).wave _ _
    rw [h]
  have : TopologicalSpace.SeparableSpace (States m.W R) := by
    have := slice_countable (rowLaw m.W R)
    infer_instance
  exact G.gram_trace he m.T hp hs hv

theorem share_identity (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :
    freeShare m R = ‖K m.W R‖^(m.T+1) / freeTrace m R := by
  have hf : 0 < 1 / freeTrace m R := one_div_pos.mpr (freeTrace_spec m R).1
  rw [← free_share_norm,reference,norm_smul,Complex.norm_real,Real.norm_eq_abs,freeScale,
    abs_of_pos (rpow_pos_of_pos hf _),mul_pow,rpow_inv_natCast_pow hf.le
      (Nat.succ_ne_zero _),one_div,inv_mul_eq_div]
  rfl

theorem share_bounds (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :
    exp (-cost P L R) ≤ freeShare m R ∧ freeShare m R ≤ 1 := by
  obtain ⟨b⟩ := model_exists (W := m.W) (R := R) (Function.Embedding.refl _)
  have hp := (freeTrace_spec m R).1
  rw [share_identity]
  refine ⟨?_,(div_le_one hp).mpr (free_ceiling m R)⟩
  rw [exp_neg,le_div_iff₀ hp,inv_mul_le_iff₀ (exp_pos _),b.norm_eq,mul_comm]
  exact (b.trace_bound m.T).trans
    (mul_le_mul_of_nonneg_left (partition_bound m R) (pow_nonneg b.pos.le _))

end Toda.Cylinder.Sine
