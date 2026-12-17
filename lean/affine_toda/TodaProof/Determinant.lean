module

public import TodaProof.Deform
public import TodaProof.CauchyContinue

/-! The finite sum identity, first at invertible base matrices and then
for all amplitudes by analytic continuation in their common scale. -/
@[expose] public section
noncomputable section
namespace Toda.Mixed
open Matrix Toda.Cauchy Toda.Theta

variable {N : Type*} [LinearOrder N] [Fintype N]

omit [LinearOrder N] [Fintype N] in
private theorem each (s : Finset N) (p q : N → ℂ) (v : ℂ) (u : N → ℂ) :
    let a := v * ∏ i ∈ s, u i
    embed v * (∏ i ∈ s, embed (u i) * motion (p i) (q i)) =
      J a (a * slopes p s) (a * slopes q s) (a * (slopes p s * slopes q s)) := by
  intro a
  rw [Finset.prod_mul_distrib, motion_prod, ← map_prod, ← _root_.mul_assoc, ← map_mul]
  simp only [motion, embed_eq, times, a, slopes, zero_mul, add_zero, mul_one]

theorem identity (P Q u : N → ℂ) (hp : ∀ i, P i ≠ 0) (hq : ∀ i, Q i ≠ 0)
    (h : ∀ i j, P i - Q j ≠ 0) : Eqn P Q u := by
  refine Toda.Cauchy.extend P Q h ?_ u
  intro w good
  let c := fun S : Finset N => (∏ i ∈ S, ∏ k ∈ S with i < k, pair P Q i k) * ∏ i ∈ S, w i
  let p := slopes (P-Q)
  let q := slopes (P⁻¹-Q⁻¹)
  have e : ((base P Q w).map embed + (columns P Q w).map embed * (flow * (rows Q).map embed)).det =
      J (∑ S, c S) (∑ S, c S * p S) (∑ S, c S * q S) (∑ S, c S * (p S * q S)) := by
    rw [deformation P Q w hp hq h, mapped D embed P Q _ h, ← jet_sum]
    exact Finset.sum_congr rfl fun S _ => each S (P-Q) (P⁻¹-Q⁻¹) _ w
  have a := two_by_two _ _ _ good e
  rw [stepQ, stepP, shift_sub P Q w hp h, shift_add P Q w hq h,
    base, base, expansion P Q h, expansion P Q h] at a
  exact a

end Toda.Mixed
