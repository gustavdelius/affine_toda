module

public import TodaHeat.Waves

/-! Continuity and uniform norm bounds for the physical free waves
and their paired kernel. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Toda.Modal (plane)
open Toda.Classical (particleMass)
open Toda.CyclicLimit (Particle first second first_cont)
variable {h : ℕ} [NeZero h] {m s : ℝ} {a : ZMod h} {ξ : ℂ}

theorem waves (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (hs : 0 < s) : RankFamily (outgoing m a ξ s) (incoming h m s) := by
  have c (i : Particle h) : Continuous (fun x : ℝ × Fin h => wave m s i x.1) :=
    (Gauss.column_cont (root_pos (particleMass m i.val) hs)).comp continuous_fst
  have d (i : Particle h) : Continuous (fun x : ℝ × Fin h => second h x.1 x.2 i) := by
    apply continuous_prod_of_discrete_right.mpr
    intro j
    exact continuous_const (y := second h 0 j i)
  obtain ⟨D,p,l,r⟩ := CyclicLimit.bounded hm ha reg
  have b (i : Particle h) : ∃ B : ℝ, ∀ x, ‖wave m s i x‖ ≤ B :=
    Gauss.column_bound (root_pos (particleMass m i.val) hs)
  choose B q using b
  constructor
  · unfold outgoing
    exact continuous_finsetSum _ fun i _ =>
      (emit i).continuous.comp ((first_cont hm ha reg i).smul (c i))
  · unfold incoming
    refine continuous_finsetSum _ fun i _ => (d i).smul ?_
    exact ((innerSL ℂ (E := FreeMode.H)).continuous.comp (c i)).clm_comp continuous_const
  · refine ⟨∑ i : Particle h, ‖emit i‖ * (D * B i),fun y => ?_⟩
    unfold outgoing
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    refine ((emit i).le_opNorm _).trans (mul_le_mul_of_nonneg_left ?_ (norm_nonneg _))
    rw [norm_smul]
    exact mul_le_mul (r _ _ _) (q i _) (norm_nonneg _) p
  · refine ⟨∑ i : Particle h, D * (B i * ‖readMode i‖),fun x => ?_⟩
    unfold incoming
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    rw [norm_smul]
    refine mul_le_mul (l _ _ _) ?_ (norm_nonneg _) p
    refine (ContinuousLinearMap.opNorm_comp_le _ _).trans ?_
    rw [innerSL_apply_norm]
    exact mul_le_mul_of_nonneg_right (q i _) (norm_nonneg _)

theorem paired {u : ℝ × Fin h → plane h} {v : ℝ × Fin h → plane h →L[ℂ] ℂ}
    (r : RankFamily u v) : Minor.Good (fun x y => v x (u y)) := by
  obtain ⟨U,p⟩ := r.bu
  obtain ⟨V,q⟩ := r.bv
  refine ⟨(r.cv.comp continuous_fst).clm_apply (r.cu.comp continuous_snd),
    |V| * |U|,by positivity,fun x y => ?_⟩
  exact ((v x).le_opNorm _).trans (mul_le_mul ((q x).trans (le_abs_self _))
    ((p y).trans (le_abs_self _)) (norm_nonneg _) (abs_nonneg _))

end Toda.Heat
