import ChargeShift
open Real
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

abbrev Slab (W : ℕ) (R : Type) := List (Row W R × ℕ)

def propagate (k : ℕ) (v : Field (Index W R)) :=
  times (fun j => r j ^ k) v

omit [DecidableEq R] [Fintype R] in
theorem propagate_add (k : ℕ) (v w : Field (Index W R)) :
    propagate k (v+w) = propagate k v + propagate k w := by
  ext j
  exact mul_add _ _ _

/-- Each entry is a charge, then a free time gap. The first entry acts first. -/
def duration : Slab W R → ℕ
  | [] => 0
  | (_,k)::s => k + duration s

/-- Interaction of an incoming mode vector with all later charges and the bra. -/
def response (u v : Field (Index W R)) : Slab W R → ℝ
  | [] => ⟪u,v⟫
  | (q,k)::s => -⟪v,shift q⟫ + response u (propagate k v) s

/-- Each unordered pair of insertions occurs once, also at coincident times. -/
def pairsLog (u : Field (Index W R)) : Slab W R → ℝ
  | [] => 0
  | (q,k)::s => -‖shift q‖^2/2 + response u (propagate k (shift q)) s + pairsLog u s

theorem response_add (u v w : Field (Index W R)) (s : Slab W R) :
    response u (v+w) s = response u v s + response u w s := by
  induction s generalizing v w with
  | nil => exact inner_add_right _ _ _
  | cons p s ih =>
    obtain ⟨q,k⟩ := p
    rw [response,propagate_add,ih,response,response,inner_add_left]
    ring

def slabLog (u v : Field (Index W R)) (s : Slab W R) := response u v s + pairsLog u s

theorem slab_cons (u v : Field (Index W R)) (q : Row W R) (k : ℕ) (s : Slab W R) :
    slabLog u v ((q,k)::s) =
      -⟪v,shift q⟫ - ‖shift q‖^2/2 + slabLog u (propagate k (v+shift q)) s := by
  rw [slabLog,slabLog,response,pairsLog,propagate_add,response_add]
  ring

end Toda.Cylinder.Sine
