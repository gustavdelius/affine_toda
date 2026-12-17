module

public import TodaProof.RankTwo
public import TodaProof.CauchyShift
public import TodaAnalysis.Modes

/-! Move the row and column exponentials separately. The Cauchy
denominator cancels in each nonconstant coefficient. -/
@[expose] public section
noncomputable section
namespace Toda.Mixed
open Matrix Toda.Cauchy Toda.Theta

variable {N : Type*} [LinearOrder N] [Fintype N] (P Q u : N → ℂ)
  (hp : ∀ i, P i ≠ 0) (hq : ∀ i, Q i ≠ 0) (h : ∀ i j, P i - Q j ≠ 0)

private theorem entry (p q u v : ℂ) (hp : p ≠ 0) (hq : q ≠ 0) (h : p - q ≠ 0) :
    embed (u * (v / (p - q))) +
      (embed (u*v) * (J 0 1 0 0 * embed 1 + J 0 0 0 (-1) * embed q⁻¹)
      + embed (u*v/p) * (J 0 0 0 1 * embed 1 + J 0 0 (-1) 0 * embed q⁻¹)) =
    embed u * motion p p⁻¹ * embed (v / (p-q)) * motion (-q) (-q⁻¹) := by
  simp only [motion, embed_eq, plus, times, eq_iff]
  refine ⟨?_,?_,?_,?_⟩ <;> simp <;> field_simp <;> ring

include hp hq h in
theorem deformation :
    ((base P Q u).map embed + (columns P Q u).map embed * (flow * (rows Q).map embed)).det =
    (1 + diagonal (fun i => embed (u i) * motion ((P-Q) i) ((P⁻¹-Q⁻¹) i)) *
      (kernel P Q).map embed).det := by
  let r := fun i => embed (u i) * motion (P i) (P i)⁻¹
  let s := fun i => motion (-Q i) (-(Q i)⁻¹)
  have e : (base P Q u).map embed + (columns P Q u).map embed * (flow * (rows Q).map embed) =
      1 + diagonal r * (kernel P Q).map embed * diagonal s := by
    unfold base
    rw [Matrix.map_add _ (map_add embed), Matrix.map_one _ (map_zero embed) (map_one embed),
      add_assoc]
    congr 1
    refine Matrix.ext fun i j => ?_
    rw [Matrix.add_apply, Matrix.map_apply, diagonal_mul, mul_diagonal, diagonal_mul]
    simp only [columns, rows, flow, Matrix.mul_apply, Fin.sum_univ_two, Matrix.map_apply,
      Matrix.of_apply]
    exact entry (P i) (Q j) (u i) (P i - Q i) (hp i) (hq j) (h i j)
  have d : (fun i => s i * r i) =
      fun i => embed (u i) * motion ((P-Q) i) ((P⁻¹-Q⁻¹) i) := by
    funext i
    unfold s r
    rw [Pi.sub_apply, Pi.sub_apply, Pi.inv_apply, Pi.inv_apply, sub_eq_add_neg, sub_eq_add_neg, ← motion_add]
    ring
  rw [e, det_one_add_mul_comm, ← Matrix.mul_assoc, diagonal_mul_diagonal, d]

end Toda.Mixed
