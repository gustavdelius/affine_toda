module

public import TodaAnalysis.Combine
public import TodaAnalysis.StressLift
public import TodaAnalysis.JetsIntegral

/-! Canonical energy and momentum on a regular slice of a bilinear solution. -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
open Complex MeasureTheory
open Toda.Theta (chargeSum slopes)
open Toda.Classical (particleMass particle_positive)
variable {N : Type*} [Fintype N] [LinearOrder N] {h : ℕ} [NeZero h]
variable (m : ℝ) (a : N → ZMod h) (θ ξ : N → ℂ)

def Solution : Prop :=
  ∀ x t j, Toda.Classical.bilinear (fun y => tauN m a θ ξ y t j) x -
      Toda.Classical.bilinear (fun s => tauN m a θ ξ x s j) t =
    (m:ℂ)^2 * (tauN m a θ ξ x t j ^ 2 - tauN m a θ ξ x t (j-1) * tauN m a θ ξ x t (j+1))

theorem on_slice (e : Solution m a θ ξ) (t u v : ℝ) :
    equation (moved (moved (coeffs m a θ ξ 0 t) (rateX m a θ) u) (rateT m a θ) v)
      (rateX m a θ + rateT m a θ) (rateX m a θ - rateT m a θ) m := by
  rw [spacetime, equation_iff]
  exact (bilinear_iff m a θ ξ _ _).mpr (e _ _)

omit [Fintype N] in
theorem shifted_tau (t x : ℝ) :
    moved (coeffs m a θ ξ 0 t) (rateX m a θ) x = coeffs m a θ ξ x t := by
  simpa only [moved_zero, zero_add, sub_zero] using spacetime m a θ ξ 0 t x 0

/-- Local logarithm branches may be chosen separately at every point. -/
theorem hirota_energy (β t : ℝ) (hm : 0 < m) (hb : β ≠ 0)
    (ha : ∀ i, a i ≠ 0) (ht : ∀ i, 0 < (cosh (θ i)).re)
    (hi : interactions a θ Finset.univ ≠ 0) (e : Solution m a θ ξ)
    (Y : ℝ → ZMod h → ℂ) (hy : ∀ x j, exp (Y x j) = tauN m a θ ξ x t j) :
    let φ := fun x y s => cyclicField β (lift (tauN m a θ ξ x t) (Y x) (tauN m a θ ξ y s))
    let dx := fun x j => deriv (fun y => φ x y t j) x
    let dt := fun x j => deriv (fun s => φ x x s j) t
    let E := fun x => Toda.Theta.energy Toda.Classical.root (fun _ => 1) m β (φ x x t) (dt x) (dx x)
    let R := fun x => Toda.Theta.momentum (dt x) (dx x)
    let M := fun i => 2/β^2 * (h : ℝ) * particleMass m (a i)
    (Integrable E ∧ (∫ x, E x) = chargeSum M θ cosh) ∧
    (Integrable R ∧ (∫ x, R x) = chargeSum M θ sinh) := by
  intro φ dx dt E R M
  let p := rateX m a θ
  let q := rateT m a θ
  let c := coeffs m a θ ξ 0 t
  let r := fun x => row (moved c p x)
  have pos i := particle_positive (ha i) hm
  have good (x : ℝ) (j : ZMod h) : r x 1 j ≠ 0 := by
    unfold r c p
    rw [shifted_tau]
    change tauN m a θ ξ x t j ≠ 0
    rw [← hy]
    exact exp_ne_zero _
  have en : E = fun x => scaledEnergy m (r x 1) (r x (slopes p)) (r x (slopes q)) / β^2 := by
    funext x
    unfold r c p
    rw [shifted_tau]
    exact (canonical_solitons m β hb a θ ξ x t (Y x) (hy x)).1
  have mom : R = fun x => scaledMomentum (r x 1) (r x (slopes p)) (r x (slopes q)) / β^2 := by
    funext x
    unfold r c p
    rw [shifted_tau]
    exact (canonical_solitons m β hb a θ ξ x t (Y x) (hy x)).2
  rw [en, mom]
  exact both_integrals m (fun i => particleMass m (a i)) θ c β pos ht
    (coeffs_empty m a θ ξ 0 t) (coeffs_full m a θ ξ 0 t hi) good
    (fun x => densities c p q m (fun i => (light_positive (pos i) (ht i)).1)
      (fun i => (light_positive (pos i) (ht i)).2) (coeffs_empty m a θ ξ 0 t)
      (on_slice m a θ ξ e t) x (good x))

/-- Version with the nonvanishing hypothesis and explicit primitives on the slice. -/
theorem regular_slice (β t : ℝ) (hm : 0 < m) (hb : β ≠ 0)
    (ha : ∀ i, a i ≠ 0) (ht : ∀ i, 0 < (cosh (θ i)).re)
    (hi : interactions a θ Finset.univ ≠ 0) (e : Solution m a θ ξ)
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
  intro Y φ dx dt E R M p q c
  have hy (x j) : exp (Y x j) = tauN m a θ ξ x t j := exp_log (reg x j)
  have pos i := particle_positive (ha i) hm
  refine ⟨fun i => mul_pos (mul_pos (div_pos (by norm_num) (sq_pos_of_ne_zero hb))
    (Nat.cast_pos.mpr (NeZero.pos h))) (pos i), ?_,
    hirota_energy m a θ ξ β t hm hb ha ht hi e Y hy⟩
  intro x
  have good (j : ZMod h) : row (moved c p x) 1 j ≠ 0 := by
    unfold c p
    rw [shifted_tau]
    exact reg x j
  have den := densities c p q m (fun i => (light_positive (pos i) (ht i)).1)
    (fun i => (light_positive (pos i) (ht i)).2) (coeffs_empty m a θ ξ 0 t)
    (on_slice m a θ ξ e t) x good
  have en := spatial_boundary p p c β x good den.1
  have mom := spatial_boundary p q c β x good den.2
  have v : moved c p x = coeffs m a θ ξ x t := shifted_tau m a θ ξ t x
  rw [v] at en mom
  obtain ⟨he,hr⟩ := canonical_solitons m β hb a θ ξ x t (Y x) (hy x)
  change E x = _ at he
  change R x = _ at hr
  rw [he, hr]
  exact ⟨en,mom⟩

end Toda.Hirota
