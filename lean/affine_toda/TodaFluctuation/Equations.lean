module

public import TodaFluctuation.BridgePair
public import TodaFluctuation.Special

/-! Homogeneous and inhomogeneous equations at the folded threshold.
No differential equation or interchange of limits is assumed. -/
@[expose] public section
noncomputable section
namespace Toda.Pair
open Toda.Probe Toda.Folded Toda.Domain
open Toda.Classical (wave)
open Complex Filter Topology
variable {n a : ℕ} [NeZero (2*n)] {m : ℝ} {ξ : ℂ}

theorem equations (ha : 0 < a) (h : a < n) (hm : 0 < m)
    (reg : Regular n a ξ (mass m n a)) :
    let μ := mass m n a
    let z := (mass m n (n-a):ℂ)^2
    let A := op (V m (bg n a ξ μ)) z
    let u := modeHead (n := n) a ξ μ
    let v := modeTangent (n := n) a ξ μ
    A u = 0 ∧ A v = u ∧ (∀ j, Smooth (u j)) ∧ ∀ j, Smooth (v j) := by
  let μ := mass m n a
  let M : ℂ := mass m n n
  let z := M^2-(μ:ℂ)^2
  have he : (mass m n (n-a):ℂ)^2 = z := by
    unfold z M μ
    exact_mod_cast (threshold h m).2.symm
  have hp : 0 < μ := positive ha h.le hm
  let f (w) := incoming n a ξ μ (kappa M w)
  let g : Profile (2*n) := fun j x => wave n j * tangent (C a ξ j) (D n a ξ) μ x
  have jv (i) : Vary (fun w => f w i) (g i) z :=
    varied hp M _ _ _ (reg i)
  have near : ∀ᶠ w in 𝓝 z, modeEq m w (bg n a ξ μ) (f w) := by
    have ne : kappa M z + μ ≠ 0 := by
      rw [show kappa M z = μ from kappa_at hp M, ← two_mul]
      exact mul_ne_zero two_ne_zero (ofReal_ne_zero.mpr hp.ne')
    filter_upwards [((kappa_deriv hp M).continuousAt.add continuousAt_const).eventually_ne ne]
      with w hw
    have s := solution ha h hm reg (kappa M w) hw
    rw [kappa_square] at s
    exact s
  have e : reconstruct (f z) = modeHead a ξ μ := by
    funext i x
    simp only [reconstruct, Pi.sub_apply, f, incoming, z, kappa_at hp, profile_at, modeHead]
  have sm (j) := (jv j).space z
  dsimp only
  rw [he, ← e]
  exact ⟨homogeneous ⟨near.self_of_nhds,sm⟩, lift_equation (fun i => (jv i).tangent)
    (differentiated jv near), fun i => smooth_sub (sm i) (sm (i-1)),
    fun i => smooth_sub (jv i).tangent (jv (i-1)).tangent⟩

end Toda.Pair
