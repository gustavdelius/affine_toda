import FullModes
import FreeHeat
import NestedModes
open Real MeasureTheory Toda.Transfer Toda.NN Toda.OS
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

theorem trace_eq (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] (T : ℕ) :
    (tr (K W R ^ (T+1))).re = ‖K W R‖^(T+1) * partition W R (T+1) := by
  classical
  obtain ⟨m⟩ := model_exists (W := W) (R := R) (Function.Embedding.refl _)
  let b : HilbertBasis (Index W R → ℕ) ℂ (States W R) :=
    .ofRepr (LinearIsometryEquiv.ofSurjective m.embed m.onto)
  let F := (freeHalf _).pair (rowLaw W R)
  have : TopologicalSpace.SeparableSpace (States W R) := by
    have := slice_countable (rowLaw W R)
    infer_instance
  have hs : HasSum (fun n => inner ℂ (b n) ((K W R ^ (T+1)) (b n)))
      (tr (K W R ^ (T+1))) := by
    change HasSum (fun n => inner ℂ (b n) ((F.op ^ (T+1)) (b n))) (tr (F.op ^ (T+1)))
    rw [F.tr_power,pow_succ]
    exact F.diagonal b _
  rw [m.norm_eq]
  refine (hs.mapL Complex.reCLM).unique (((partition_sum (W := W) (R := R)
    (Nat.succ_pos T)).mul_left (m.ρ^(T+1))).congr_fun fun n => ?_)
  change (inner ℂ (b n) ((K W R ^ (T+1)) (b n))).re = _
  rw [← b.repr_apply_apply]
  have hp : b.repr ((K W R ^ (T+1)) (b n)) n =
      (((m.ρ * value r n)^(T+1):ℝ):ℂ) * b.repr (b n) n := m.power (b n) (T+1) n
  rw [hp,b.repr_self,lp.single_apply_self,mul_one,Complex.ofReal_re,mul_pow]

theorem exact_share {P L : ℝ} [Fact (0 < P)] (m : Mesh P L)
    (R : Type) [Fintype R] [DecidableEq R] :
    freeShare m R = ∏ j : Index m.W R, (1 - r j ^ (m.T+1)) := by
  have he : freeTrace m R = ‖K m.W R‖^(m.T+1) * partition m.W R (m.T+1) :=
    trace_eq m.W R m.T
  have hn : ‖K m.W R‖ ≠ 0 := by
    rw [(model m.W R).norm_eq]
    exact (model m.W R).pos.ne'
  rw [share_identity,he,div_mul_eq_div_div,div_self (pow_ne_zero _ hn),one_div,
    partition,Finset.prod_inv_distrib,inv_inv]

end Toda.Cylinder.Sine
