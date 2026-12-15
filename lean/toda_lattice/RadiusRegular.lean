import NthRadius

open Finset MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {X I : Type} [TopologicalSpace X]

theorem continuous_outer (s : Finset I) (f : I → X → ℝ) (h : ∀ i, Continuous (f i)) :
    Continuous (fun x => (insert 0 (s.image (fun i => f i x))).max' (insert_nonempty _ _)) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using (continuous_const : Continuous (fun _ : X => (0:ℝ)))
  | @insert i s _ ih =>
    have he (x : X) : (insert 0 ((insert i s).image (fun j => f j x))).max' (insert_nonempty _ _) =
        max (f i x) ((insert 0 (s.image (fun j => f j x))).max' (insert_nonempty _ _)) := by
      simp only [image_insert]
      simp only [Finset.insert_comm 0 (f i x)]
      exact max'_insert _ _ (insert_nonempty _ _)
    simp_rw [he]
    exact (h i).max ih

theorem continuous_inner (D : ℝ) (s : Finset I) (f : I → X → ℝ) (h : ∀ i, Continuous (f i)) :
    Continuous (fun x => (insert D (s.image (fun i => f i x))).min' (insert_nonempty _ _)) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using (continuous_const : Continuous (fun _ : X => D))
  | @insert i s _ ih =>
    have he (x : X) : (insert D ((insert i s).image (fun j => f j x))).min' (insert_nonempty _ _) =
        min (f i x) ((insert D (s.image (fun j => f j x))).min' (insert_nonempty _ _)) := by
      simp only [image_insert]
      simp only [Finset.insert_comm D (f i x)]
      exact min'_insert _ _ (insert_nonempty _ _)
    simp_rw [he]
    exact (h i).min ih

variable {P : ℝ} {N : ℕ}

theorem radius_continuous (D : ℝ) (m : ℕ) (i : Fin N) :
    Continuous (fun x : Fin N → Point P => nthRadius D m distance x i) := by
  refine continuous_inner D _ (fun s x => outer distance x i s) ?_
  intro s
  refine continuous_outer s (fun j (x : Fin N → Point P) => distance (x i) (x j)) ?_
  intro j
  unfold distance
  fun_prop

end Toda.NN
