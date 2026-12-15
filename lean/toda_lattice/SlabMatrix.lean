import SlabWeights
import FreeTests
open Real Toda.NN Toda.OS Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {R : Type} [Fintype R] [DecidableEq R]

def state (W : ℕ) {R : Type} [Fintype R] [DecidableEq R] (v : Field (Index W R)) :=
  coherent (model W R).c v

theorem reference_state (m : Mesh 1 L) (v : Field (Index m.W R)) (k : ℕ) :
    (reference m R ^ k) (state m.W v) =
      (↑(‖reference m R‖^k):ℂ) • state m.W (propagate k v) := by
  apply (inclusion m.W R).injective
  rw [map_smul]
  exact (lift_action m k (state m.W v)).symm.trans (lift_test_power m v k)

theorem state_gram (W : ℕ) (u v : Field (Index W R)) :
    inner ℂ (state W u) (state W v) = (exp (inner ℝ u v):ℂ) :=
  ((inclusion W R).inner_map_map (state W u) (state W v)).symm.trans (test_inner u v)

def insertedRows (m : Mesh 1 L) : Slab m.W R → (States m.W R →L[ℂ] States m.W R)
  | [] => 1
  | (q,k)::s => insertedRows m s * (reference m R ^ k) * insertCharge q

theorem slab_matrix (m : Mesh 1 L) (u v : Field (Index m.W R)) (s : Slab m.W R) :
    inner ℂ (state m.W u) (insertedRows m s (state m.W v)) =
      (↑(‖reference m R‖ ^ duration s * exp (slabLog u v s)):ℂ) := by
  induction s generalizing v with
  | nil =>
    rw [duration,pow_zero,one_mul,slabLog,response,pairsLog,add_zero,insertedRows]
    exact state_gram _ _ _
  | cons p s ih =>
    obtain ⟨q,k⟩ := p
    have hc : insertCharge q (state m.W v) =
        (exp (-inner ℝ v (shift q) - ‖shift q‖^2/2):ℂ) • state m.W (v+shift q) :=
      shift_coherent _ _ _
    rw [insertedRows,mul_apply_eq_comp,hc,map_smul,mul_apply_eq_comp,reference_state,
      map_smul,inner_smul_right,inner_smul_right,ih,slab_cons,duration,pow_add,exp_add]
    simp only [Complex.ofReal_mul]
    ring

theorem slab_positive (m : Mesh 1 L) (u v : Field (Index m.W R)) (s : Slab m.W R) :
    0 < (inner ℂ (state m.W u) (insertedRows m s (state m.W v))).re ∧
    (inner ℂ (state m.W u) (insertedRows m s (state m.W v))).im = 0 := by
  rw [slab_matrix,Complex.ofReal_re,Complex.ofReal_im]
  exact ⟨mul_pos (pow_pos ((exp_pos _).trans_le (base_bounds m R).1) _) (exp_pos _),rfl⟩

end Toda.Cylinder.Sine
