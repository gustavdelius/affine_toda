import FullHamiltonian
open Toda Toda.Transfer Toda.OS Toda.Cylinder.Sine
set_option autoImplicit false
noncomputable section

/-- Any schedule forces a rational length. -/
theorem probe_schedule_rational {L : ℝ} (b : Schedule L) : ∃ r : ℚ, (r:ℝ) = L := by
  refine ⟨((b.w 0 : ℚ) + 2) / ((b.t 0 : ℚ) + 1), ?_⟩
  have h := b.space 0
  unfold Toda.Transfer.dt at h
  push_cast
  rw [div_eq_mul_one_div]
  exact h

/-- Non-vacuity: the full theorem at L = 3/2, one component, one charge. -/
theorem probe_instance :
    let b := Schedule.rational 3 2 (by norm_num) (by norm_num)
    let g := background (J := Unit) (R := Unit) (fun _ => 0) 1 1 (fun _ => 1) one_pos (fun _ => one_pos)
    ∃ U : ℝ → H Unit →L[ℂ] H Unit,
      PositiveTimes ((b.rows Unit).step g) b.t U ∧ GridLimit ((b.rows Unit).step g) b.t U := by
  intro b g
  obtain ⟨U, h1, h2, -⟩ := b.full_hamiltonian (J := Unit) (R := Unit) (fun _ => 0) 1 1 (fun _ => 1)
    one_pos (fun _ => one_pos) (by simp) (by have := Real.pi_gt_three; nlinarith)
  exact ⟨U, h1, h2⟩

#check @Schedule.full_hamiltonian
#check @Schedule.same_evolution
#print axioms Schedule.full_hamiltonian
#print axioms Schedule.same_evolution
#print axioms Schedule.rational
#print axioms probe_schedule_rational
#print axioms probe_instance
