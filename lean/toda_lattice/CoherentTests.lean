import SubsequenceToda
open Filter Topology Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W V : ℕ} {R : Type} [Fintype R] [DecidableEq R]

def test (u : Field (Index W R)) : H R :=
  inj W R (coherent (model W R).c u)

theorem test_widen (h : W ≤ V) (u : Field (Index W R)) :
    test (fill (widen h R) u) = test u := by
  apply Subtype.ext
  change (model V R).embed (coherent _ _) = (model W R).embed (coherent _ _)
  rw [Model.on_vector,Model.on_vector,vector_widen]

theorem tests_total (x : H R)
    (h : ∀ W, ∀ u : Field (Index W R), inner ℂ x (test u) = 0) : x = 0 := by
  have hp (W) : proj W R x = 0 := by
    apply total (model W R).hc
    intro u
    rw [proj,ContinuousLinearMap.adjoint_inner_left]
    exact h _ _
  by_contra hn
  obtain ⟨W,y,hy⟩ := dense_levels x (norm_pos_iff.mpr hn)
  have he : inner ℂ x (inj W R y) = 0 := by
    rw [← ContinuousLinearMap.adjoint_inner_left,show (inj W R).adjoint x = 0 from hp W,
      inner_zero_left]
  rw [dist_eq_norm] at hy
  have hu := norm_sub_sq (𝕜 := ℂ) x (inj W R y)
  rw [he] at hu
  simp only [map_zero,mul_zero,sub_zero] at hu
  nlinarith [norm_nonneg (x-inj W R y),sq_nonneg ‖inj W R y‖]

theorem tests_ext {A B : H R →L[ℂ] H R}
    (h : ∀ W V, ∀ (u : Field (Index W R)) (v : Field (Index V R)),
      inner ℂ (test u) (A (test v)) = inner ℂ (test u) (B (test v))) : A = B := by
  have he (V) (v : Field (Index V R)) : (A-B) (test v) = 0 := by
    apply tests_total
    intro W u
    apply inner_eq_zero_symm.mp
    rw [sub_apply,inner_sub_right,h,sub_self]
  apply ContinuousLinearMap.ext
  intro x
  apply sub_eq_zero.mp
  change (A-B) x = 0
  apply inner_self_eq_zero (𝕜 := ℂ) |>.mp
  rw [← ContinuousLinearMap.adjoint_inner_left]
  have hz : (A-B).adjoint ((A-B) x) = 0 := by
    apply tests_total
    intro V v
    rw [ContinuousLinearMap.adjoint_inner_left,he,inner_zero_right]
  rw [hz,inner_zero_left]

theorem reciprocal_ext {U V : ℝ → H R →L[ℂ] H R} (hU : Evolution U) (hV : Evolution V)
    (h : ∀ᶠ n in atTop, U (dt n) = V (dt n)) (t : ℝ) (ht : 0 ≤ t) : U t = V t := by
  let k := fun n : ℕ => ⌊t*((n:ℝ)+1)⌋₊
  let s := fun n => (k n:ℝ) * dt n
  have hs (n) : 0 ≤ s n := mul_nonneg (Nat.cast_nonneg _) (dt_pos _).le
  apply ContinuousLinearMap.ext
  intro x
  refine tendsto_nhds_unique (hU.joint s (fun _ => x) t x hs (mesh_approx t ht)
    tendsto_const_nhds) ((hV.joint s (fun _ => x) t x hs (mesh_approx t ht)
    tendsto_const_nhds).congr' ?_)
  filter_upwards [h] with n hn
  dsimp only [s]
  rw [iterate_time hU,iterate_time hV,hn]

end Toda.Cylinder.Sine
