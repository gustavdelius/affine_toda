module

public import TodaAnalysis.Modes
public import TodaAnalysis.StressDensity

/-! Relate the log Hessians in the canonical densities to the spatial
derivatives of the boundary terms in the convergence theorem. -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
open Complex Toda.Theta MeasureTheory

variable {N : Type*} [Fintype N] {h : ℕ} [NeZero h]

omit [NeZero h] in
theorem spatial_sum (p : N → ℂ) (c : ZMod h → Finset N → ℂ) (x : ℝ) (j : ZMod h) :
    exponentialSum (slopes p) (c j) x = row (moved c p x) 1 j := by
  simp [row, moved, move, exponentialSum]

omit [NeZero h] in
theorem spatial_deriv (p q : N → ℂ) (c : ZMod h → Finset N → ℂ) (x : ℝ) (j : ZMod h)
    (reg : row (moved c p x) 1 j ≠ 0) :
    HasDerivAt (jet p q (c j))
      (hessian (row (moved c p x) 1) (row (moved c p x) (slopes p))
        (row (moved c p x) (slopes q)) (row (moved c p x) (slopes p * slopes q)) j) x := by
  have v : exponentialSum (slopes p) (c j) x ≠ 0 := by rwa [spatial_sum p c x j]
  have d : HasDerivAt (exponentialSum (slopes p) (c j))
      (row (moved c p x) (slopes p) j) x := by
    rw [show row (moved c p x) (slopes p) j = moment (c j) p (slopes p) x
      from (moment_eq _ _ _ _).symm]
    exact derivative_sum _ _ _
  have u : HasDerivAt (moment (c j) p (slopes q))
      (row (moved c p x) (slopes p * slopes q) j) x := by
    rw [show row (moved c p x) (slopes p * slopes q) j = moment (c j) p (slopes p * slopes q) x
      from (moment_eq _ _ _ _).symm, mul_comm (slopes p)]
    exact moment_deriv _ _ _ _
  have e := u.fun_div d v
  rw [spatial_sum p c x j, show moment (c j) p (slopes q) x =
    row (moved c p x) (slopes q) j from moment_eq _ _ _ _] at e
  exact e

theorem spatial_boundary (p q : N → ℂ) (c : ZMod h → Finset N → ℂ) (β : ℝ)
    (x : ℝ) (reg : ∀ j, row (moved c p x) 1 j ≠ 0) {ρ : ℂ}
    (e : ρ = 2 * ∑ j, hessian (row (moved c p x) 1) (row (moved c p x) (slopes p))
        (row (moved c p x) (slopes q)) (row (moved c p x) (slopes p * slopes q)) j) :
    HasDerivAt (boundary p q c (2/β^2)) (ρ / β^2) x := by
  rw [e, mul_div_right_comm, show (2:ℂ) / β^2 = ((2/β^2 : ℝ):ℂ) by simp]
  exact (HasDerivAt.fun_sum (u := Finset.univ)
    (fun j _ => spatial_deriv p q c x j (reg j))).const_mul _

theorem both_integrals (m : ℝ) (mass : N → ℝ) (θ : N → ℂ)
    (c : ZMod h → Finset N → ℂ) (β : ℝ)
    (hm : ∀ i, 0 < mass i) (ha : ∀ i, 0 < (cosh (θ i)).re)
    (hc : ∀ j, c j ∅ ≠ 0) (hd : ∀ j, c j Finset.univ ≠ 0) :
    let p := fun i => (mass i:ℂ)*cosh (θ i)
    let q := fun i => (mass i:ℂ)*sinh (θ i)
    let T := fun x => row (moved c p x) 1
    let P := fun x => row (moved c p x) (slopes p)
    let Q := fun x => row (moved c p x) (slopes q)
    let PP := fun x => row (moved c p x) (slopes p * slopes p)
    let PQ := fun x => row (moved c p x) (slopes p * slopes q)
    let E := fun x => Toda.Hirota.scaledEnergy m (T x) (P x) (Q x) / β^2
    let R := fun x => Toda.Hirota.scaledMomentum (T x) (P x) (Q x) / β^2
    let M := fun i => 2/β^2 * (h : ℝ) * mass i
    (∀ x j, T x j ≠ 0) →
    (∀ x, Toda.Hirota.scaledEnergy m (T x) (P x) (Q x) =
        2 * ∑ j, hessian (T x) (P x) (P x) (PP x) j ∧
      Toda.Hirota.scaledMomentum (T x) (P x) (Q x) =
        2 * ∑ j, hessian (T x) (P x) (Q x) (PQ x) j) →
    (Integrable E ∧ (∫ x, E x) = chargeSum M θ cosh) ∧
    (Integrable R ∧ (∫ x, R x) = chargeSum M θ sinh) := by
  intro p q T P Q PP PQ E R M reg e
  have hn (j : ZMod h) (x : ℝ) : exponentialSum (slopes p) (c j) x ≠ 0 := by
    rw [spatial_sum p c x j]
    exact reg x j
  have en := hirota_integral mass θ c β hm ha hc hd hn cosh E
    (fun x => spatial_boundary p p c β x (reg x) (e x).1)
  have mom := hirota_integral mass θ c β hm ha hc hd hn sinh R
    (fun x => spatial_boundary p q c β x (reg x) (e x).2)
  rw [ZMod.card] at en mom
  exact ⟨en, mom⟩

end Toda.Hirota
