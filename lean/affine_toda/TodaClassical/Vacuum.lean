module

public import TodaClassical.Roots
public import TodaClassical.Potential
public import Mathlib.LinearAlgebra.Matrix.DotProduct

/-! The cyclic model on its physical field space. -/

@[expose] public section
open Matrix
noncomputable section
namespace Toda.Classical

variable {h : ℕ} [NeZero h]

def rootForm (j : ZMod h) : plane ℝ h →ₗ[ℝ] ℝ where
  toFun x := root j ⬝ᵥ x.val
  map_add' x y := dotProduct_add _ x.val y.val
  map_smul' c x := dotProduct_smul c _ x.val

theorem rootForm_apply (j : ZMod h) (x : plane ℝ h) :
    rootForm j x = x.val j - x.val (j+1) := root_dot j x.val

theorem rootForm_balance (x : plane ℝ h) : ∑ j, rootForm j x = 0 := by
  change ∑ j : ZMod h, root j ⬝ᵥ x.val = 0
  rw [← sum_dotProduct, balance, zero_dotProduct]

theorem rootForm_separate (x : plane ℝ h) (hx : ∀ j, rootForm j x = 0) : x = 0 := by
  have hspan : x.val ∈ Submodule.span ℝ (Set.range (root (h := h) (K := ℝ))) :=
    (span_roots ℝ h).symm ▸ x.property
  apply Subtype.ext
  change x.val = 0
  apply dotProduct_self_eq_zero.mp
  refine Submodule.span_induction (p := fun v _ => v ⬝ᵥ x.val = 0) ?_ ?_ ?_ ?_ hspan
  · rintro _ ⟨j, rfl⟩
    exact hx j
  · exact zero_dotProduct _
  · intro u v _ _ hu hv
    rw [add_dotProduct, hu, hv, add_zero]
  · intro c v _ hv
    rw [smul_dotProduct, hv, smul_zero]

def cyclicPotential (m β : ℝ) : plane ℝ h → ℝ := potential rootForm (fun _ => 1) m β

theorem cyclic_vacuum (m β : ℝ) (hm : 0 < m) (hβ : 0 < β)
    {x : plane ℝ h} (hx : x ≠ 0) :
    cyclicPotential m β (0 : plane ℝ h) < cyclicPotential m β x :=
  unique_vacuum rootForm (fun _ => 1) m β hm hβ (fun _ => one_pos)
    (fun v => by simpa only [one_mul] using rootForm_balance v) rootForm_separate hx

/-- The mixed second derivative at the physical vacuum is the mass bilinear form. -/
theorem cyclic_hessian (m β : ℝ) (hβ : β ≠ 0) (u v : plane ℝ h) :
    mixed [u,v] (cyclicPotential m β) 0 =
      u.val ⬝ᵥ (mass root (fun _ => 1) m *ᵥ v.val) := by
  unfold cyclicPotential
  rw [n_point_couplings _ _ _ _ hβ [u,v] (by simp)]
  simp only [List.length_cons, List.length_nil, Nat.reduceAdd, Nat.sub_self, pow_zero, mul_one,
    List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, one_mul]
  change m^2 * (∑ j : ZMod h, (root j ⬝ᵥ u.val) * (root j ⬝ᵥ v.val)) = _
  conv_rhs =>
    unfold dotProduct
    simp only [mass_apply, one_mul, Finset.mul_sum]
  simp only [dotProduct, Finset.sum_mul, Finset.mul_sum]
  conv_lhs =>
    enter [2, j]
    rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  refine Finset.sum_congr rfl fun k _ => ?_
  ring

end Toda.Classical

