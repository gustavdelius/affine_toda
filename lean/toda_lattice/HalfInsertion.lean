import ChargeShift
open Toda.Transfer Toda.OS Toda.NN
open scoped BoundedContinuousFunction
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩

variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (m : Mesh 1 L) (g : GasData J R 0)

def X := halfPotential m (enlarge g (by norm_num : (0:ℝ) ≤ 2))

omit [DecidableEq R] in
theorem X_value (x : Row m.W R) : X m g x = source (rowB m g) (rowQ m g) x := by
  rw [X,potential_scale]
  change ((2:ℝ):ℂ) * (potential m g x / 2) = potential m g x
  rw [Complex.ofReal_ofNat,mul_div_cancel₀ _ two_ne_zero]

omit [DecidableEq R] in
theorem X_sum (q : Row m.W R) :
    X m g * vertexFn q =
      ∑ j, (rowB m g j:ℂ) • vertexFn (rowQ m g j + q) := by
  apply BoundedContinuousFunction.ext
  intro x
  rw [mul_apply,X_value,source,Finset.sum_mul,
    sum_apply]
  refine Finset.sum_congr rfl fun j _ => ?_
  change (rowB m g j:ℂ) * vertex (rowQ m g j) x * vertex q x =
    (rowB m g j:ℂ) * vertex (rowQ m g j + q) x
  rw [vertex_add,mul_assoc]

def halfInsert (q : Row m.W R) (z : ℂ) :=
  multiply (rowLaw m.W R) (NormedSpace.exp (z • X m g) * vertexFn q)

theorem half_deriv (q : Row m.W R) (z : ℂ) :
    HasDerivAt (halfInsert m g q)
      (∑ j, (rowB m g j:ℂ) • halfInsert m g (rowQ m g j + q) z) z := by
  have h := (multiply (rowLaw m.W R)).hasFDerivAt.comp_hasDerivAt z
    ((hasDerivAt_exp_smul_const (X m g) z).mul_const (vertexFn q))
  rw [mul_assoc,X_sum,Finset.mul_sum,map_sum] at h
  simp only [mul_smul_comm,map_smul] at h
  exact h

theorem half_zero (q : Row m.W R) : halfInsert m g q 0 = insertCharge q := by
  rw [halfInsert,zero_smul,NormedSpace.exp_zero,one_mul]
  rfl

end Toda.Cylinder.Sine
