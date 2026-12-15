module

public import TodaHeat.PhaseRoot

/-! For any odd weight, summing over channels amounts to summing over
distinct positive radii with the net meromorphic multiplicity. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
variable {ι : Type*}

def radii (s : Finset ι) (x : ι → ℝ) : Finset ℝ :=
  (s.image (fun i => |x i|)).filter (fun r => 0 < r)

theorem jump_off {r a : ℝ} (hr : 0 < r) (hn : r ≠ |a|) : jump a (point r) = 0 := by
  have p : r ≠ a := by
    intro e
    exact hn (by rw [← e,abs_of_pos hr])
  have n : r ≠ -a := by
    intro e
    exact hn (by rw [← abs_neg a,← e,abs_of_pos hr])
  rw [jump_at,ite_eq_right p,ite_eq_right n,sub_self]

theorem jump_weight (a : ℝ) (f : ℝ → ℝ) (hf : ∀ r, f (-r) = -f r) :
    (jump a (point |a|) : ℝ) * f |a| = f a := by
  rcases lt_trichotomy a 0 with ha|ha|ha
  · have n : -a ≠ a := by linarith
    simp [abs_of_neg ha,jump_at,n,hf]
  · subst a
    have e := hf 0
    rw [neg_zero] at e
    simp [jump_at,show f 0 = 0 by linarith]
  · have n : a ≠ -a := by linarith
    simp [abs_of_pos ha,jump_at,n]

theorem collect (s : Finset ι) (x : ι → ℝ) (f : ℝ → ℝ) (hf : ∀ r, f (-r) = -f r) :
    (∑ r ∈ radii s x, (↑(∑ i ∈ s, jump (x i) (point r)) : ℝ) * f r) =
      ∑ i ∈ s, f (x i) := by
  simp_rw [Int.cast_sum,Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i hi => ?_
  by_cases h : x i = 0
  · have e := hf 0
    rw [neg_zero] at e
    simp [h,jump_at,show f 0 = 0 by linarith]
  have mem : |x i| ∈ radii s x :=
    Finset.mem_filter.mpr ⟨Finset.mem_image_of_mem _ hi,abs_pos.mpr h⟩
  rw [Finset.sum_eq_single_of_mem _ mem]
  · exact jump_weight _ _ hf
  · intro r hr ne
    rw [jump_off (Finset.mem_filter.mp hr).2 ne,Int.cast_zero,zero_mul]

end Toda.Phase
