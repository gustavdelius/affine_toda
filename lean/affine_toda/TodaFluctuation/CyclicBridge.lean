module

public import TodaFluctuation.CyclicOrder
public import TodaFluctuation.CyclicField
public import TodaFluctuation.Incident
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Complex

/-! The one-soliton specialization of the incident wave. Every complex
momentum away from the transmission pole admits a rapidity. -/
@[expose] public section
noncomputable section
namespace Toda.Cyclic
open Toda.Classical Toda.Probe Complex ZMod AddChar
variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h) (ξ : ℂ)

def single (j : ZMod h) (x : ℝ) := tau a j m 0 ξ x 0

def scattering (k : ℂ) (j : ZMod h) (x : ℝ) := exp (I*k*x) *
    (wave b j + wave (a+b) j * transmission m a b k * pulse a m 0 ξ x 0) / single m a ξ j x

private theorem one_sum (w : Unit → ℂ) (j : ZMod h) (x : ℝ) :
    (∑ s, static m (fun _ : Unit => a) (fun _ => ξ) w j x s) =
      1 + wave a j * pulse a m 0 ξ x 0 * w () := by
  have u : (Finset.univ : Finset (Finset Unit)) = {∅,{()}} := by decide
  rw [u]
  simp [static, Toda.Hirota.interactions]

private theorem one_background :
    background m (fun _ : Unit => a) (fun _ => ξ) = single m a ξ := by
  funext j x
  rw [background, one_sum]
  simp [single, tau]

private theorem one_signal (k θ : ℂ) (hm : 0 < m) (hb : b ≠ 0)
    (e : cosh θ = I*k / particleMass m b) :
    signal m (fun _ : Unit => a) (fun _ => ξ) b θ / single m a ξ =
      scattering m a b ξ k := by
  have n : (particleMass m b:ℂ) ≠ 0 := ofReal_ne_zero.mpr (particle_positive hb hm).ne'
  have t : X (fun _ : Unit => a) b θ () = transmission m a b k := by
    rw [interaction m a b k θ hm hb e, X]
    unfold Toda.Hirota.interaction
    rw [← neg_sub (angle a:ℂ) (angle b:ℂ), Complex.cos_neg, add_comm (angle b:ℂ)]
  funext j x
  have p : pulse b m θ 0 x 0 = exp (I*k*x) := by
    simp only [pulse, e, ofReal_zero, zero_mul, sub_zero, add_zero]
    congr 1
    field_simp
  simp only [Pi.div_apply, signal, p, one_sum, t, scattering, wave, add_mul, map_add_eq_mul]
  ring

theorem scattering_solution (k : ℂ) (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, tau a j m 0 ξ x 0 ≠ 0) (off : I*k ≠ pole m a b) :
    modeEq m ((particleMass m b:ℂ)^2 - (I*k)^2) (single m a ξ) (scattering m a b ξ k) ∧
    ∀ j, Smooth (scattering m a b ξ k j) := by
  obtain ⟨z,hz⟩ := Complex.cos_surjective (I*k / particleMass m b)
  let θ := z * I
  have e : cosh θ = I*k / particleMass m b := (cosh_mul_I _).trans hz
  have n : (particleMass m b:ℂ) ≠ 0 := ofReal_ne_zero.mpr (particle_positive hb hm).ne'
  have regular : Toda.Waves.Regular (fun _ : Unit => a) 0 := by
    rintro ⟨⟩ ⟨⟩ lt
    exact (lt_irrefl _ lt).elim
  have cl : Clear (fun _ : Unit => a) b θ := by
    intro i
    rw [e, div_sub' n, add_comm (angle b : ℂ)]
    apply div_ne_zero _ n
    apply sub_ne_zero.mpr
    simpa only [pole, ofReal_mul, ofReal_cos, ofReal_add] using off
  have hreg : ∀ j x, background m (fun _ : Unit => a) (fun _ => ξ) j x ≠ 0 := by
    rw [one_background]
    exact reg
  have v := incident m (fun _ : Unit => a) (fun _ => ξ) b θ (fun _ => ha) hb regular cl hreg
  have r : (particleMass m b:ℂ) * cosh θ = I*k := by rw [e, mul_div_cancel₀ _ n]
  rw [one_background, one_signal m a b ξ k θ hm hb e, r] at v
  exact v

theorem zero_solution (hm : 0 < m) (ha : a ≠ 0) (hb : b ≠ 0)
    (reg : ∀ j x, tau a j m 0 ξ x 0 ≠ 0) :
    modeEq m (energy m a b) (single m a ξ) (mode m a b ξ) ∧ ∀ j, Smooth (mode m a b ξ j) := by
  have k : I * (-I * κ m a b) = (κ m a b : ℂ) := by rw [← mul_assoc, mul_neg, I_mul_I, neg_neg, one_mul]
  have off : I * (-I * κ m a b) ≠ pole m a b := by
    rw [k]
    exact fun eq => (gap_positive m a b hm ha hb).ne (ofReal_injective eq.symm)
  have s : scattering m a b ξ (-I*κ m a b) = mode m a b ξ := by
    funext j x
    simp only [scattering, transmission, k, single, mode, sub_self, zero_div, mul_zero, zero_mul, add_zero]
  have v := scattering_solution m a b ξ _ hm ha hb reg off
  rw [s, k] at v
  simpa only [energy, ofReal_sub, ofReal_pow] using v

end Toda.Cyclic
