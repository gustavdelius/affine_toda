module

public import TodaHeat.LaplaceTraceBase
public import Mathlib.Analysis.SpecificLimits.Basic
public import Mathlib.Tactic.Push

/-! Trace class in the finite-rank dual characterization. Unbounded
finite-rank tests would perturb a given trace approximation without
changing its strong limit, contradicting independence of the trace. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]

def TraceClass (A : E →L[ℂ] E) : Prop :=
  ∃ C : ℝ, ∀ (k : ℕ) (x : Fin k → E) (v : Fin k → E →L[ℂ] ℂ),
    ‖∑ i, (v i).smulRight (x i)‖ ≤ 1 → ‖∑ i, v i (A (x i))‖ ≤ C

theorem test_of_unbounded {A : E →L[ℂ] E} (h : ¬ TraceClass A) (n : ℕ) :
    ∃ (p : E →L[ℂ] E) (tr : (E →L[ℂ] E) →L[ℂ] ℂ),
      ‖p‖ ≤ 1/((n:ℝ)+1) ∧ 1 ≤ ‖tr A‖ ∧
      ∀ (y : E) (w : E →L[ℂ] ℂ), tr (w.smulRight y) = w (p y) := by
  unfold TraceClass at h
  push Not at h
  obtain ⟨k,x,v,b,q⟩ := h ((n:ℝ)+1)
  let z : ℂ := ↑(1/((n:ℝ)+1) : ℝ)
  have c : ‖z‖ = 1/((n:ℝ)+1) := by
    unfold z
    rw [Complex.norm_real,Real.norm_of_nonneg (by positivity)]
  refine ⟨z • ∑ i, (v i).smulRight (x i),
    z • ∑ i, (v i).comp (ContinuousLinearMap.apply ℂ E (x i)),?_,?_,?_⟩
  · rw [norm_smul,c]
    exact mul_le_of_le_one_right (by positivity) b
  · simp only [smul_apply,sum_apply,ContinuousLinearMap.comp_apply,ContinuousLinearMap.apply_apply]
    rw [norm_smul,c,one_div,inv_mul_eq_div,one_le_div (by positivity)]
    exact q.le
  intro y w
  simp only [smul_apply,sum_apply,ContinuousLinearMap.comp_apply,ContinuousLinearMap.apply_apply,
    ContinuousLinearMap.smulRight_apply,map_sum,map_smul,smul_eq_mul]
  exact congrArg (z * ·) (Finset.sum_congr rfl fun i _ => mul_comm _ _)

theorem class_of_limit (P : PartialTrace E) {A : E →L[ℂ] E} {l : ℂ}
    (h : ∀ Q : PartialTrace E, Tendsto (fun n => Q.tr n A) atTop (𝓝 l)) : TraceClass A := by
  by_contra t
  choose p tr b d r using test_of_unbounded t
  have a (x : E) : Tendsto (fun n => p n x) atTop (𝓝 0) := by
    have u : Tendsto (fun n : ℕ => 1/((n:ℝ)+1) * ‖x‖) atTop (𝓝 0) := by
      simpa only [zero_mul] using
        (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)).mul_const ‖x‖
    exact squeeze_zero_norm (fun n => ((p n).le_opNorm _).trans
      (mul_le_mul_of_nonneg_right (b n) (norm_nonneg _))) u
  obtain ⟨C,c,g⟩ := P.bound
  let Q : PartialTrace E :=
    { p := fun n => P.p n + p n
      tr := fun n => P.tr n + tr n
      bound := by
        refine ⟨C+1,by positivity,fun n => ?_⟩
        exact (norm_add_le _ _).trans (add_le_add (g n) ((b n).trans
          ((div_le_one (by positivity)).mpr (by simp))))
      strong := fun x => by simpa only [add_zero,add_apply] using (P.strong x).add (a x)
      rank := fun n x v => by rw [add_apply,add_apply,map_add,P.rank,r] }
  have j := ((h Q).sub (h P)).norm
  rw [sub_self,norm_zero] at j
  apply not_le.mpr (show (0:ℝ) < 1 from zero_lt_one)
  refine ge_of_tendsto' j fun n => ?_
  change 1 ≤ ‖P.tr n A + tr n A - P.tr n A‖
  rw [add_sub_cancel_left]
  exact d n

end Toda.Heat
