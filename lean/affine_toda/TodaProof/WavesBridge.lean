module

public import TodaAnalysis.Energy
public import TodaProof.Waves
public import TodaProof.Determinant

/-! The algebraic determinant identity implies the differential bilinear
equations everywhere, including at zeros of the tau functions. -/
@[expose] public section
noncomputable section
namespace Toda.Waves
open Complex MeasureTheory Toda.Hirota
open Toda.Classical (particleMass wave pulse)
open Toda.Theta (slopes chargeSum)
variable {N : Type*} [Fintype N] {h : ℕ}

private theorem rescale (c : ZMod h → Finset N → ℂ) (p q r s : N → ℂ) (m : ℂ)
    (hr : ∀ i, r i = m * p i) (hs : ∀ i, s i = m * q i) (e : equation c p q 1) :
    equation c r s m := by
  have a (d v : N → ℂ) (hd : ∀ i, d i = m * v i) (S : Finset N) :
      slopes d S = m * slopes v S := by simp only [slopes, hd, Finset.mul_sum]
  have b (j) (d v : Finset N → ℂ) (z : ℂ) (hd : ∀ S, d S = z * v S) :
      row c d j = z * row c v j := by
    rw [row, row, Finset.mul_sum]
    exact Finset.sum_congr rfl fun S _ => by rw [hd, mul_left_comm]
  intro j
  rw [b j _ _ m (a r p hr), b j _ _ m (a s q hs),
    b j (slopes r * slopes s) (slopes p * slopes q) (m^2) (fun S => by
      simp only [Pi.mul_apply, a r p hr, a s q hs]
      ring)]
  have he := e j
  rw [one_pow, one_mul] at he
  rw [← he]
  ring

variable [LinearOrder N] [NeZero h]
variable (m : ℝ) (a : N → ZMod h) (θ ξ : N → ℂ)

/-- Cauchy determinant of the explicit normalized cyclic tau function. -/
theorem determinant (ha : ∀ i, a i ≠ 0) (hr : Regular a θ) (x t : ℝ) (j : ZMod h) :
    tauN m a θ ξ x t j =
      (1 + Matrix.diagonal (fun i => wave (a i) j * pulse (a i) m (θ i) (ξ i) x t) *
        Toda.Cauchy.kernel (fun i => P (a i) (θ i)) (fun i => Q (a i) (θ i))).det := by
  rw [Toda.Cauchy.expansion _ _ (separate_of_regular a θ ha hr)]
  simp only [tauN, row, Pi.one_apply, mul_one, coeffs, product, Toda.Cauchy.pair]

/-- General differential identity for the N-soliton ansatz away from pair poles.
No nonvanishing condition is imposed on τ or its leading coefficient. -/
theorem solution_of_regular (ha : ∀ i, a i ≠ 0) (hr : Regular a θ) :
    Solution m a θ ξ := by
  intro x t
  let c := coeffs m a θ ξ x t
  let A := fun i => P (a i) (θ i)
  let B := fun i => Q (a i) (θ i)
  let g := fun S : Finset N => ∏ i ∈ S, ∏ k ∈ S with i < k, Toda.Cauchy.pair A B i k
  let w := fun j i => wave (a i) j * pulse (a i) m (θ i) (ξ i) x t
  have coef (j S) : c j S = g S * ∏ i ∈ S, w j i := by
    unfold c coeffs
    rw [product]
    rfl
  apply (bilinear_iff m a θ ξ x t).mp
  apply (equation_iff c (rateX m a θ) (rateT m a θ) m).mp
  refine rescale c (A-B) (A⁻¹-B⁻¹) _ _ _ (rates_add m a θ) (rates_sub m a θ) ?_
  intro j
  have wm (i) : w (j-1) i = w j i * (B i / A i) := by
    unfold w A B
    rw [wave_sub _ (θ i), mul_right_comm]
  have wp (i) : w (j+1) i = w j i * (A i / B i) := by
    unfold w A B
    rw [wave_add _ (θ i), mul_right_comm]
  simp only [row, Pi.one_apply, Pi.mul_apply, mul_one, one_pow, one_mul, coef, wm, wp]
  exact Toda.Mixed.identity A B (w j) (fun i => P_ne _ _) (fun i => Q_ne _ _)
    (separate_of_regular a θ ha hr)

theorem solution (ha : ∀ i, a i ≠ 0) (hi : interactions a θ Finset.univ ≠ 0) :
    Solution m a θ ξ :=
  solution_of_regular m a θ ξ ha (regular_of_product a θ hi)

/-- Both canonical densities and integrals of the explicit cyclic N-soliton.
No equation of motion or total-derivative identity is assumed. -/
theorem regular_slice (β t : ℝ) (hm : 0 < m) (hb : β ≠ 0)
    (ha : ∀ i, a i ≠ 0) (ht : ∀ i, 0 < (cosh (θ i)).re)
    (hi : interactions a θ Finset.univ ≠ 0)
    (reg : ∀ x j, tauN m a θ ξ x t j ≠ 0) :
    let Y := fun x j => log (tauN m a θ ξ x t j)
    let φ := fun x y s => cyclicField β (lift (tauN m a θ ξ x t) (Y x) (tauN m a θ ξ y s))
    let dx := fun x j => deriv (fun y => φ x y t j) x
    let dt := fun x j => deriv (fun s => φ x x s j) t
    let E := fun x => Toda.Theta.energy Toda.Classical.root (fun _ => 1) m β (φ x x t) (dt x) (dx x)
    let R := fun x => Toda.Theta.momentum (dt x) (dx x)
    let M := fun i => 2/β^2 * (h : ℝ) * particleMass m (a i)
    let p := rateX m a θ
    let q := rateT m a θ
    let c := coeffs m a θ ξ 0 t
    (∀ i, 0 < M i) ∧
    (∀ x, HasDerivAt (Toda.Theta.boundary p p c (2/β^2)) (E x) x ∧
      HasDerivAt (Toda.Theta.boundary p q c (2/β^2)) (R x) x) ∧
    (Integrable E ∧ (∫ x, E x) = chargeSum M θ cosh) ∧
    (Integrable R ∧ (∫ x, R x) = chargeSum M θ sinh) := by
  exact Toda.Hirota.regular_slice m a θ ξ β t hm hb ha ht hi (solution m a θ ξ ha hi) reg

end Toda.Waves
