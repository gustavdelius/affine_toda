import OccupationEnergy
open Filter Topology Real Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {R : Type} [Fintype R] {W : ℕ}

theorem energy_coord (n : Index W R → ℕ) (j : Index W R) :
    (n j:ℝ) * coord j.1 ≤ energyN n :=
  Finset.single_le_sum (f := fun j => (n j:ℝ) * coord j.1)
    (fun i _ => mul_nonneg (Nat.cast_nonneg _) (coord_pos i.1).le) (Finset.mem_univ j)

theorem tag_cost (n : Index W R → ℕ) (j : ℕ × R) :
    (tag W R n j:ℝ) * ((j.1:ℝ)+1) ≤ energyN n := by
  by_cases hj : j ∈ Set.range (label W R)
  · obtain ⟨i,rfl⟩ := hj
    rw [tag,pad_on]
    exact energy_coord n i
  · rw [tag,pad_off _ _ hj,Nat.cast_zero,zero_mul]
    exact energy_nonneg n

theorem finite_low (R : Type) [Fintype R] (B : ℕ) :
    ∃ s : Finset (Labels R), ∀ W (n : Index W R → ℕ), energyN n ≤ B → tag W R n ∈ s := by
  classical
  let pack := fun f : Index B R → Fin (B+1) => tag B R (fun j => (f j).val)
  refine ⟨Finset.univ.image pack,fun W n hn => ?_⟩
  let v := tag W R n
  have h (j : ℕ × R) : v j * (j.1+1) ≤ B := by
    exact_mod_cast (tag_cost n j).trans hn
  have hl (j : ℕ × R) : v j < B+1 := by
    have hh := h j
    rw [Nat.mul_add,Nat.mul_one] at hh
    omega
  let f : Index B R → Fin (B+1) := fun i => ⟨v (label B R i),hl _⟩
  refine Finset.mem_image.mpr ⟨f,Finset.mem_univ _,?_⟩
  funext j
  change pad (label B R) _ j = v j
  by_cases hj : j ∈ Set.range (label B R)
  · obtain ⟨i,rfl⟩ := hj
    rw [pad_on]
  rw [pad_off _ _ hj]
  by_contra hh
  have he := le_trans (Nat.le_mul_of_pos_left (j.1+1) (Nat.pos_of_ne_zero (Ne.symm hh))) (h j)
  exact hj ⟨(⟨j.1,by omega⟩,j.2),rfl⟩

variable {I : Type}

open scoped Classical in
theorem compact_truncations (s : Finset I) (M : ℝ) :
    ∃ K : Set (Space I), IsCompact K ∧ ∀ y : Space I, ‖y‖ ≤ M →
      ∃ z ∈ K, ∀ i, z i = if i ∈ s then y i else 0 := by
  classical
  let F := fun x : I → ℂ => ∑ i ∈ s, (lp.single 2 i (x i) : Space I)
  have hf : Continuous F := by
    apply continuous_finsetSum
    intro i _
    exact (lp.singleContinuousLinearMap ℂ (fun _ : I => ℂ) 2 i).continuous.comp (continuous_apply i)
  let D := Set.univ.pi (fun _ : I => Metric.closedBall (0 : ℂ) M)
  have hd : IsCompact D := isCompact_univ_pi fun _ => isCompact_closedBall _ _
  refine ⟨F '' D,hd.image hf,fun y hy => ⟨F y,⟨y,?_,rfl⟩,?_⟩⟩
  · intro i _
    rw [Metric.mem_closedBall,dist_zero_right]
    exact (lp.norm_apply_le_norm (by norm_num) y i).trans hy
  · intro i
    simp only [F,lp.coeFn_sum,Finset.sum_apply,lp.single_apply,Finset.sum_pi_single]

theorem compact_tail {D : Set (Space I)} {M : ℝ} (hm : 0 < M) (hb : ∀ x ∈ D, ‖x‖ ≤ M)
    (ht : ∀ ε : ℝ, 0 < ε → ∃ s : Finset I, ∀ x ∈ D, ∃ y : Space I, ‖y‖ ≤ M ∧
      ∀ i ∉ s, ‖x i‖ ≤ ε * ‖y i‖) : IsCompact (closure D) := by
  classical
  have hd : TotallyBounded D := by
    apply Metric.totallyBounded_iff.mpr
    intro ε hε
    let δ := ε/4/M
    have hp : 0 < δ := by unfold δ; positivity
    obtain ⟨s,hs⟩ := ht _ hp
    obtain ⟨K,hK,hk⟩ := compact_truncations s M
    obtain ⟨t,ht,hu⟩ := Metric.totallyBounded_iff.mp hK.totallyBounded (ε/2) (half_pos hε)
    refine ⟨t,ht,fun x hx => ?_⟩
    obtain ⟨y,hy,hd⟩ := hs x hx
    obtain ⟨z,hz,he⟩ := hk x (hb x hx)
    have hl : ‖x-z‖ ≤ ‖(δ:ℂ) • y‖ := by
      refine lp.norm_mono (by norm_num) fun i => ?_
      change ‖x i-z i‖ ≤ ‖(δ:ℂ) * y i‖
      rw [he,norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hp]
      split
      · rw [sub_self,norm_zero]; positivity
      · rename_i hi
        rw [sub_zero]
        exact hd i hi
    rw [norm_smul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos hp] at hl
    have hl' : dist x z ≤ ε/4 := by
      rw [dist_eq_norm]
      exact hl.trans ((mul_le_mul_of_nonneg_left hy hp.le).trans_eq (div_mul_cancel₀ _ hm.ne'))
    obtain ⟨w,hw,hw'⟩ := Set.mem_iUnion₂.mp (hu hz)
    refine Set.mem_iUnion₂.mpr ⟨w,hw,Metric.mem_ball.mpr ?_⟩
    linarith [Metric.mem_ball.mp hw',dist_triangle x z w]
  exact isCompact_iff_totallyBounded_isComplete.mpr ⟨hd.closure,isClosed_closure.isComplete⟩

end Toda.Cylinder.Sine
