import SlabDeriv
open Real Toda.NN Toda.OS Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (m : Mesh 1 L) (g : GasData J R 0)
  (φ : (States m.W R →L[ℂ] States m.W R) →L[ℂ] ℂ)

def jet (z : ℂ) : ℕ → Slab m.W R → ℂ
  | 0 => fun s => φ (slab m g z s)
  | n+1 => markSum m g (jet z n)

theorem jet_deriv (z : ℂ) (n : ℕ) (s : Slab m.W R) :
    HasDerivAt (fun w => jet m g φ w n s) (jet m g φ z (n+1) s) z := by
  induction n generalizing s with
  | zero =>
    have h := φ.hasFDerivAt.comp_hasDerivAt z (slab_deriv m g s z)
    simp only [markSum,map_sum,map_smul] at h
    exact h
  | succ n ih =>
    rw [show jet m g φ z (n+1+1) s = markSum m g (jet m g φ z (n+1)) s from rfl]
    simp only [jet,markSum]
    refine HasDerivAt.fun_sum fun i _ => HasDerivAt.fun_sum fun j _ => ?_
    exact (ih _).const_smul (rowB m g j:ℂ)

theorem jet_eq (n : ℕ) (s : Slab m.W R) :
    iteratedDeriv n (fun z => φ (slab m g z s)) = fun z => jet m g φ z n s := by
  induction n with
  | zero => rw [iteratedDeriv_zero]; rfl
  | succ n ih =>
    rw [iteratedDeriv_succ,ih]
    exact funext fun z => (jet_deriv m g φ z n s).deriv

def evaluation (u v : Field (Index m.W R)) :
    (States m.W R →L[ℂ] States m.W R) →L[ℂ] ℂ :=
  (innerSL ℂ (state m.W u)).comp
    (ContinuousLinearMap.apply ℂ (States m.W R) (state m.W v))

/-- The ordered sum. Insert one site and species at any half row at each step. -/
def ordered (u v : Field (Index m.W R)) : ℕ → Slab m.W R → ℝ
  | 0 => fun s => ‖reference m R‖ ^ duration s * exp (slabLog u v s)
  | n+1 => fun s => ∑ i ∈ Finset.range s.length, ∑ j,
    rowB m g j * ordered u v n (addAt (rowQ m g j) i s)

theorem jet_zero (u v : Field (Index m.W R)) (n : ℕ) (s : Slab m.W R) :
    jet m g (evaluation m u v) 0 n s = (ordered m g u v n s:ℂ) := by
  induction n generalizing s with
  | zero =>
    simp only [jet,slab_zero,ordered]
    exact slab_matrix m u v s
  | succ n ih =>
    simp only [jet,markSum,ordered,Complex.ofReal_sum,Complex.ofReal_mul,smul_eq_mul,ih]

theorem ordered_nonneg (u v : Field (Index m.W R)) (n : ℕ) (s : Slab m.W R) :
    0 ≤ ordered m g u v n s := by
  induction n generalizing s with
  | zero => rw [ordered]; positivity
  | succ n ih =>
    rw [ordered]
    exact Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun j _ =>
      mul_nonneg (rowB_nonneg m g j) (ih _)

end Toda.Cylinder.Sine
