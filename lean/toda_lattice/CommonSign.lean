import CommonRows
open Filter Topology MeasureTheory Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W V : ℕ} {R : Type} [Fintype R]

open scoped Classical in
def sign (n : Labels R) : ℝ := if ∃ W, ∃ k : Index W R → ℕ,
    tag W R k = n ∧ value (fun _ => -1) k = -1 then -1 else 1

theorem sign_sq (n : Labels R) : sign n * sign n = 1 := by
  unfold sign
  split <;> norm_num

theorem sign_tag (n : Index W R → ℕ) : sign (tag W R n) = value (fun _ => -1) n := by
  classical
  let d := fun (_ : Index W R) => (-1:ℝ)
  have hs : value d n * value d n = 1 := by
    simp only [value,← Finset.prod_mul_distrib,← mul_pow,d]
    simp
  unfold sign
  split
  · rename_i h
    obtain ⟨V,k,hk,he⟩ := h
    let p := le_max_left V W
    let q := le_max_right V W
    have hh : pad (widen p R) k = pad (widen q R) n :=
      (tag (max V W) R).injective (by rw [tag_widen,tag_widen,hk])
    have ht := congrArg (value (fun _ => (-1:ℝ))) hh
    rw [value_widen,value_widen] at ht
    exact he.symm.trans ht
  · rename_i h
    rcases sq_eq_one_iff.mp (show value d n ^ 2 = 1 by rw [sq,hs]) with h1|h1
    · exact h1.symm
    · exact False.elim (h ⟨W,n,rfl,h1⟩)

def signed (x : ambient R) : ambient R := by
  refine ⟨fun n => (sign n:ℂ) * x n,(lp.memℓp x).mono' ?_⟩
  intro n
  unfold sign
  split <;> simp

def reverseAll (R : Type) [Fintype R] : ambient R →L[ℂ] ambient R :=
  LinearMap.mkContinuous
    { toFun := signed
      map_add' := by
        intro x y
        apply lp.ext
        funext i
        exact mul_add _ _ _
      map_smul' := by
        intro r x
        apply lp.ext
        funext i
        exact mul_left_comm _ _ _ } 1 (by
          intro x
          rw [one_mul]
          refine lp.norm_mono (by norm_num) fun n => ?_
          change ‖(sign n:ℂ) * x n‖ ≤ ‖x n‖
          unfold sign
          split <;> simp)

theorem reverse_apply (x : ambient R) (n : Labels R) :
    reverseAll R x n = (sign n:ℂ) * x n := rfl

variable [DecidableEq R]

theorem reverse_embed (x : States W R) :
    reverseAll R ((model W R).embed x) = (model W R).embed (flip W R x) := by
  apply lp.ext
  funext i
  rw [reverse_apply]
  by_cases h : i ∈ Set.range (tag W R)
  · obtain ⟨k,rfl⟩ := h
    rw [sign_tag,Model.parity]
  · rw [Model.outside _ h,Model.outside _ h,mul_zero]

theorem reverse_stable (x : H R) : reverseAll R x.val ∈ common R := by
  have ht : levels R ≤ (common R).comap (reverseAll R).toLinearMap := by
    refine iSup_le fun W => ?_
    rintro _ ⟨y,rfl⟩
    change reverseAll R ((model W R).embed y) ∈ common R
    rw [reverse_embed]
    exact level_le W R ⟨_,rfl⟩
  exact (levels R).topologicalClosure_minimal ht
    ((levels R).isClosed_topologicalClosure.preimage (reverseAll R).continuous) x.property

def S (R : Type) [Fintype R] [DecidableEq R] : H R →L[ℂ] H R :=
  ((reverseAll R).comp (common R).subtypeL).codRestrict (common R) reverse_stable

theorem involution (R : Type) [Fintype R] [DecidableEq R] : Function.Involutive (S R) := by
  intro x
  apply Subtype.ext
  change reverseAll R (reverseAll R x.val) = x.val
  apply lp.ext
  funext i
  rw [reverse_apply,reverse_apply,← mul_assoc,← Complex.ofReal_mul,sign_sq,Complex.ofReal_one,one_mul]

theorem symmetric (x y : H R) : inner ℂ x (S R y) = inner ℂ (S R x) y := by
  change inner ℂ x.val (reverseAll R y.val) = inner ℂ (reverseAll R x.val) y.val
  rw [lp.inner_eq_tsum,lp.inner_eq_tsum]
  apply tsum_congr
  intro i
  rw [reverse_apply,reverse_apply,RCLike.inner_apply,RCLike.inner_apply,map_mul,Complex.conj_ofReal]
  ring

theorem compatible (x : States W R) (y : H R) :
    inner ℂ (inj W R x) (S R y) = inner ℂ x (flip W R (proj W R y)) := by
  have he : S R (inj W R x) = inj W R (flip W R x) := Subtype.ext (reverse_embed x)
  rw [symmetric,he,proj,← ContinuousLinearMap.adjoint_inner_right]
  let h := even_free (field_pos R 0 W).posSemidef
  rw [flip,← parity_inner h x (parity h _),parity_inv h _]

end Toda.Cylinder.Sine
