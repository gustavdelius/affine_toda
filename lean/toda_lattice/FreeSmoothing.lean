import ModeCutoff
import FreeContinuity
open Filter Topology MeasureTheory Real Toda.Transfer Toda.OS Toda.NN
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩

variable {L s M : ℝ} {R : Type} [Fintype R] [DecidableEq R]

def outputs (L s M : ℝ) (R : Type) [Fintype R] [DecidableEq R] : Set (ambient R) :=
  {z | ∃ (m : Mesh 1 L) (k : ℕ) (x : States m.W R), s ≤ k*m.a ∧ ‖x‖ ≤ M ∧
    (model m.W R).embed ((reference m R ^ k) x) = z}

theorem output_bound {z : ambient R} (hz : z ∈ outputs L s M R) : ‖z‖ ≤ M := by
  obtain ⟨m,k,x,_,hx,rfl⟩ := hz
  rw [LinearIsometry.norm_map]
  by_cases hk : k = 0
  · subst k; simpa using hx
  have h : ‖reference m R ^ k‖ ≤ 1 :=
    (norm_pow_le' _ (Nat.pos_of_ne_zero hk)).trans (pow_le_one₀ (norm_nonneg _) (base_bounds m R).2)
  exact ((reference m R ^ k).le_opNorm x).trans
    ((mul_le_of_le_one_left (norm_nonneg _) h).trans hx)

theorem output_compact (R : Type) [Fintype R] [DecidableEq R]
    (hl : 0 < L) (hs : 0 < s) (hm : 0 < M) :
    IsCompact (closure (outputs L s M R)) := by
  apply compact_tail hm (fun _ => output_bound)
  intro ε hε
  obtain ⟨B,hB⟩ := exists_nat_gt ((-log ε) * L / s)
  obtain ⟨S,hS⟩ := finite_low R B
  refine ⟨S,?_⟩
  rintro _ ⟨m,k,x,hk,hx,rfl⟩
  let b := model m.W R
  refine ⟨b.embed x,by rw [LinearIsometry.norm_map]; exact hx,fun i hi => ?_⟩
  by_cases h : i ∈ Set.range (tag m.W R)
  · obtain ⟨n,rfl⟩ := h
    have hn : (B:ℝ) < energyN n := lt_of_not_ge (fun h => hi (hS _ n h))
    have he : factor m n ^ k ≤ ε := by
      refine (damping m n k).2.trans ((exp_le_exp.mpr ?_).trans_eq (exp_log hε))
      have ht : -log ε * L < energyN n * (k*m.a) :=
        ((div_lt_iff₀ hs).mp hB).trans_le
          (mul_le_mul hn.le hk hs.le (energy_nonneg n))
      rw [← mul_div_assoc,neg_le]
      apply (le_div_iff₀ hl).mpr
      rw [mul_comm ((k:ℝ)*m.a)]
      exact ht.le
    rw [reference_power,norm_mul,Complex.norm_real,Real.norm_eq_abs,
      abs_of_nonneg (pow_nonneg (factor_pos m n).le _)]
    exact mul_le_mul_of_nonneg_right he (norm_nonneg _)
  · rw [Model.outside _ h,norm_zero]
    positivity

namespace Schedule
variable (b : Schedule L)

theorem free_compact (R : Type) [Fintype R] [DecidableEq R] : (b.rows R).freeCompact := by
  intro s M hs hm
  let D := closure (outputs L (s/2) M R)
  have hc : IsCompact D := output_compact R b.length (half_pos hs) hm
  have he := (levels R).isClosed_topologicalClosure.isClosedEmbedding_subtypeVal
  refine ⟨Subtype.val ⁻¹' D,he.isCompact_preimage hc,?_⟩
  filter_upwards [(b.rows R).small.eventually (gt_mem_nhds (half_pos hs))] with i hi x hx
  let m := (b.rows R).m i
  have ht := (div_lt_iff₀ m.pos).mp (Nat.lt_floor_add_one (s/m.a))
  have hd : m.a < s/2 := hi
  have hk : s/2 ≤ (⌊s/m.a⌋₊:ℝ)*m.a := by linarith
  exact subset_closure (s := outputs L (s/2) M R) (show
    (model m.W R).embed ((reference m R ^ ⌊s/m.a⌋₊) x) ∈ outputs L (s/2) M R from
      ⟨m,_,x,hk,hx,rfl⟩)

end Schedule
end Toda.Cylinder.Sine
