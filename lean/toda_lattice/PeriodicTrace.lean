import TraceCycle
import SliceRatio
open MeasureTheory Matrix Toda.Density
open scoped ENNReal RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder
variable {R J : Type} [Fintype R] [DecidableEq R] [Fintype J] {T W : ℕ}

open Toda.Transfer

theorem next_index (i : Fin T) : i.castSucc + 1 = i.succ := by
  apply Fin.ext
  rw [Fin.val_add_one_of_lt (Fin.castSucc_lt_last i)]
  rfl

theorem periodic_links {D : Type} [Fintype D] (m : Factor D) (x : Time T → Field D) :
    m.loop x = ∏ t, m.kernel (x (t+1)) (x t) := by
  rw [Fin.prod_univ_castSucc,Fin.last_add_one,mul_comm]
  simp only [Factor.loop,Factor.links,next_index]

omit [DecidableEq R] in
theorem periodic_weight (m : Factor (Site 0 W × R)) (x : Time T → Row W R) :
    m.loop x = timeWeight x * ∏ t, (m.f (x t) * m.f (x t)) := by
  have he : (∏ t, m.f (x (t+1))) = ∏ t, m.f (x t) :=
    Equiv.prod_comp (Equiv.addRight (1 : Time T)) (fun t => m.f (x t))
  rw [periodic_links]
  simp only [Factor.kernel,Finset.prod_mul_distrib,he]
  have ht : (∏ t, (Real.exp (-‖x (t+1) - x t‖^2/2) : ℂ)) = timeWeight x := by
    rw [← Complex.ofReal_prod,← Real.exp_sum,← Finset.sum_div,Finset.sum_neg_distrib]
    unfold timeWeight timeSq
    simp_rw [show ∀ t, ‖x (t+1) - x t‖ = ‖x t - x (t+1)‖ from fun _ => norm_sub_rev _ _]
  rw [ht]
  ring

def freeHalf (D : Type) [Fintype D] : Factor D :=
  ⟨fun _ => 1,continuous_const,fun _ => by simp⟩

def transferStep (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] (m : Factor (Site 0 W × R)) :=
  (m.pair (rowLaw W R)).op

theorem step_trace (T : ℕ) (m : Factor (Site 0 W × R)) :
    tr (transferStep W R m ^ (T+1)) =
      ∫ x, timeWeight x * ∏ t, (m.f (x t) * m.f (x t)) ∂paths T W R := by
  rw [transferStep,Factor.trace_loop]
  simp_rw [periodic_weight]

theorem free_trace (T W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    tr (transferStep W R (freeHalf _) ^ (T+1)) = ∫ x, timeWeight x ∂paths T W R := by
  simp [step_trace,freeHalf]

variable (a : ℝ) {n : J → ℝ} (hn : ∀ j, 0 ≤ n j)
  {z : Fin (W+1) → J → ℝ} (hz : ∀ i j, 0 ≤ z i j) (q : J → Field R)

def multiplier : Factor (Site 0 W × R) :=
  half (activity_nonneg a hn (z := fun i : Site 0 W => z i.2) (fun i => hz i.2))
    (atSites (Site 0 W) q)

omit [DecidableEq R] in
theorem full_step (x : Time T → Row W R) :
    (∏ t, ((multiplier a hn hz q).f (x t) * (multiplier a hn hz q).f (x t))) =
      weight (activity a n (fun i : Site T W => z i.2)) (atSites (Site T W) q)
        (joinRows T W R x) := by
  have ht (f : Time 0 → ℂ) : ∑ t, f t = f 0 := Fin.sum_univ_one f
  simp only [multiplier,half,half_product,lattice_weight,Fintype.sum_prod_type,ht,
    ← Complex.exp_sum]
  rfl

end Toda.Cylinder
