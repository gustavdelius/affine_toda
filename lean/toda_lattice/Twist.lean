import Reflection
open MeasureTheory Filter Topology Toda.Cylinder Toda.Transfer
open scoped ComplexConjugate RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Reflection
variable {D J : Type} [Fintype D] [Fintype J] {n : ℕ}

variable {ν : Measure (Field D)} [IsProbabilityMeasure ν]

theorem interior_even (h : MeasurePreserving Neg.neg ν ν) (n : ℕ) :
    MeasurePreserving Neg.neg (interior ν n) (interior ν n) :=
  measurePreserving_pi (fun _ : Fin n => ν) (fun _ => ν) (f := fun _ => Neg.neg) (fun _ => h)

theorem amp_reflect (h : MeasurePreserving Neg.neg ν ν) (F : Boundary D → Path D n → ℂ)
    (s : Boundary D) : amp ν (reflect F) s = amp ν F (-s) := by
  unfold amp
  rw [← (interior_even h n).integral_comp measurableEmbedding_neg
    (fun x => bare (-s) x * F (-s) x)]
  simp only [bare_neg,reflect]

theorem os_flip (h : MeasurePreserving Neg.neg ν ν) (F G : Boundary D → Path D n → ℂ) :
    os ν (reflect F) G = os ν F (reflect G) := by
  have he : MeasurePreserving Neg.neg (ν.prod ν) (ν.prod ν) := h.prod h
  unfold os
  rw [← he.integral_comp measurableEmbedding_neg
    (fun s => conj (amp ν (reflect F) s) * amp ν G s)]
  simp only [amp_reflect h,neg_neg]

theorem half_reflection (h : MeasurePreserving Neg.neg ν ν)
    {b : J → ℝ} (hb : ∀ i, 0 ≤ b i) (q : J → Field D)
    (F G : Boundary D → Path D n → ℂ) :
    let m := half hb q
    glued ν m F G = os ν (dress m F) (reflect (dress m G)) := by
  intro m
  exact (twisted ν m (fun y => weight_parity _ _ _) F G).trans (os_flip h _ _)

theorem lattice_reflection {R : Type} [Fintype R] [DecidableEq R] {W : ℕ}
    (a : ℝ) {w : J → ℝ} (hw : ∀ i, 0 ≤ w i) {z : Fin (W+1) → J → ℝ}
    (hz : ∀ u i, 0 ≤ z u i) (q : J → Field R)
    (F G : Boundary (Site 0 W × R) → Path (Site 0 W × R) n → ℂ) :
    let m := multiplier a hw hz q
    let μ := rowLaw W R
    glued μ m F G = os μ (dress m F) (reflect (dress m G)) :=
  half_reflection (even_free (field_pos R 0 W).posSemidef)
    (activity_nonneg a hw (z := fun u : Site 0 W => z u.2) (fun u => hz u.2))
    (atSites (Site 0 W) q) F G

end Toda.Reflection
