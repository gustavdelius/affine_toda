import Vacuum
import Mathlib.Analysis.InnerProductSpace.Adjoint

open ContinuousLinearMap
open scoped ComplexConjugate InnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer

variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]

def transfer (M K : H →L[ℂ] H) := M.comp (K.comp M)

/-- M is the half-potential multiplier and K is the free kernel. -/
theorem adjoint_parity (P M K : H →L[ℂ] H) (hp : ∀ x, P (P x) = x)
    (hm : ∀ x, adjoint M x = P (M (P x))) (hk : adjoint K = K)
    (hc : ∀ x, K (P x) = P (K x)) :
    adjoint (transfer M K) = P.comp ((transfer M K).comp P) := by
  ext x
  simp only [transfer, adjoint_comp, comp_apply, hm, hk, hp, hc]

theorem krein_form (P T : H →L[ℂ] H) (hp : ∀ x, P (P x) = x)
    (h : adjoint T = P.comp (T.comp P)) (x y : H) :
    inner ℂ (T x) (P y) = inner ℂ x (P (T y)) := by
  rw [← adjoint_inner_right, h, comp_apply, comp_apply, hp]

omit [CompleteSpace H] in
theorem theta_commutes (P M K : H →L[ℂ] H) (J : H → H)
    (hp : ∀ x, P (P x) = x) (hm : ∀ x, J (M x) = P (M (P (J x))))
    (hk : ∀ x, J (K x) = K (J x)) (hc : ∀ x, K (P x) = P (K x)) (x : H) :
    P (J (transfer M K x)) = transfer M K (P (J x)) := by
  simp only [transfer, comp_apply, hm, hk, hc, hp]

/-- Generalised eigenspaces at each order, including every finite
Jordan chain. The convention at order zero gives the identity. -/
def shifted (T : H →L[ℂ] H) (z : ℂ) (x : H) := T x - z • x

omit [CompleteSpace H] in
theorem intertwine (T : H →L[ℂ] H) (θ : H → H)
    (hs : ∀ x y, θ (x-y) = θ x - θ y)
    (ha : ∀ (z : ℂ) x, θ (z • x) = conj z • θ x)
    (hc : ∀ x, θ (T x) = T (θ x)) (z : ℂ) (n : ℕ) (x : H) :
    θ ((shifted T z)^[n] x) = (shifted T (conj z))^[n] (θ x) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply']
    simp only [shifted, hs, hc, ha] at *
    rw [ih]

omit [CompleteSpace H] in
theorem jordan_correspondence (T : H →L[ℂ] H) (θ : H → H)
    (hi : Function.Involutive θ) (hs : ∀ x y, θ (x-y) = θ x - θ y)
    (ha : ∀ (z : ℂ) x, θ (z • x) = conj z • θ x)
    (hc : ∀ x, θ (T x) = T (θ x)) (z : ℂ) (n : ℕ) :
    ∃ e : {x : H // (shifted T z)^[n] x = 0} ≃
          {x : H // (shifted T (conj z))^[n] x = 0}, ∀ x, (e x).val = θ x.val := by
  have hz : θ 0 = 0 := by simpa using hs 0 0
  have h (w : ℂ) (x : H) (hx : (shifted T w)^[n] x = 0) :
      (shifted T (conj w))^[n] (θ x) = 0 := by
    rw [← intertwine T θ hs ha hc, hx, hz]
  exact ⟨⟨fun x => ⟨θ x.val,h z _ x.property⟩,
    fun y => ⟨θ y.val,by simpa using h (conj z) _ y.property⟩,
    fun x => Subtype.ext (hi x.val), fun y => Subtype.ext (hi y.val)⟩, fun _ => rfl⟩

end Toda.Transfer

namespace Toda.Cylinder

/-- The free trace rescales the probability-normalized Gaussian integral.
The trace formula and the spectral expansion are explicit hypotheses. -/
theorem lattice_vacuum {I J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
    (W : ℕ) {a : ℝ} (ha : 0 < a) {n : J → ℝ} (hn : ∀ j, 0 ≤ n j)
    (z : Fin (W+1) → J → ℝ) (hz : ∀ u j, 0 ≤ z u j) (q : J → Field R)
    (e : I → ℂ) (hs : Summable fun i => ‖e i‖)
    (freeTrace : ℕ → ℝ) (hf : ∀ T, 0 < freeTrace T)
    (h : ∀ T : ℕ, (∑' i, e i ^ (T+1)) = (freeTrace T:ℂ) *
      partition (covariance R (green T W)) (activity a n (fun u : Site T W => z u.2))
        (atSites (Site T W) q)) :
    ∃ ρ : ℝ, 0 < ρ ∧ (∃ i, e i = (ρ:ℂ)) ∧ (∀ i, ‖e i‖ ≤ ρ) ∧
      ∀ i, e i ≠ 0 → -Real.log ρ / a ≤ (-Complex.log (e i) / (a:ℂ)).re := by
  apply Spectral.vacuum_energy ha hs
  intro T
  have hh := positivity (T := T) (W := W) a hn
    (z := fun u => z u.2) (fun u j => hz u.2 j) q
  refine ⟨_,mul_pos (hf T) hh.2.2.2,?_⟩
  rw [h, hh.2.2.1, Complex.ofReal_mul]

end Toda.Cylinder
