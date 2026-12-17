module

public import TodaDet.Data
public import TodaContinuum.PhysicalPlane

/-! Fourier projection of the perturbation. The constant column is zero.  -/
@[expose] public section
noncomputable section
namespace Toda.ProfileDet
open Filter Topology Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Modal (mix modes change nonsingular)
open Toda.CyclicLimit (Particle first second)
open Toda.Classical (wave particleMass particle_positive)
open Toda.Cyclic (single channel)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

theorem no_constant (m : ℝ) (a : ZMod h) (ξ : ℂ) (x : ℝ) (b : ZMod h) :
    change (modes h)⁻¹ (modes h) (matrix m a ξ) x b 0 = 0 := by
  rw [change,Matrix.mul_assoc,Matrix.mul_apply]
  have t (j : ZMod h) : (Matrix.of (matrix m a ξ x) * modes h) j 0 = 0 := by
    simp [Matrix.mul_apply,modes,wave,Physical.row_sum]
  simp only [t,mul_zero,Finset.sum_const_zero]

theorem nonconstant (g : ZMod h → ℂ) (t : g 0 = 0) :
    ∑ i, g i = ∑ i : Particle h, g i.val := by
  let s := Finset.univ.filter (fun i : ZMod h => i ≠ 0)
  have e : ∀ i, i ∈ s ↔ i ≠ 0 := by simp [s]
  rw [← Finset.sum_subtype s e g]
  apply (Finset.sum_subset (Finset.subset_univ s) ?_).symm
  intro i _ hi
  have h₀ := not_not.mp (mt (e i).mpr hi)
  exact h₀.symm ▸ t

theorem force (m : ℝ) (a : ZMod h) (ξ z : ℂ) (b c : Particle h) (x : ℝ) :
    f m a ξ z b c x = ∑ d : Particle h,
      (change (modes h)⁻¹ (modes h) (matrix m a ξ) x b.val d.val -
        (Matrix.diagonal (fun i => (particleMass m i : ℂ)^2) :
          Matrix (ZMod h) (ZMod h) ℂ) b.val d.val) * u m a ξ z d c x := by
  simp only [f,y,Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [← CyclicLimit.factors,Matrix.mul_apply]
  simp only [Finset.sum_mul,Finset.mul_sum,mul_assoc]

theorem component (m : ℝ) (a : ZMod h) (ξ z : ℂ) (b c : Particle h) (x : ℝ) :
    applyV (change (modes h)⁻¹ (modes h) (matrix m a ξ))
        (mix (modes h)⁻¹ (incoming m a c.val ξ z)) b.val x / channel c.val 0 =
      (particleMass m b.val : ℂ)^2 * u m a ξ z b c x + f m a ξ z b c x := by
  let T := change (modes h)⁻¹ (modes h) (matrix m a ξ) x b.val
  let U := mix (modes h)⁻¹ (incoming m a c.val ξ z)
  have nz : T 0 * U 0 x = 0 := by rw [show T 0 = 0 from no_constant _ _ _ _ _,zero_mul]
  have d : ∑ j : Particle h, (Matrix.diagonal (fun i => (particleMass m i : ℂ)^2) :
      Matrix (ZMod h) (ZMod h) ℂ) b.val j.val * u m a ξ z j c x =
      (particleMass m b.val : ℂ)^2 * u m a ξ z b c x := by
    rw [Finset.sum_eq_single b]
    · rw [Matrix.diagonal_apply_eq]
    · intro j _ ne
      rw [Matrix.diagonal_apply_ne _ (show b.val ≠ j.val from fun e => ne (Subtype.ext e.symm)),zero_mul]
    · simp
  rw [force]
  simp only [sub_mul,Finset.sum_sub_distrib,d,add_sub_cancel]
  change (∑ i, T i * U i x) / channel c.val 0 = _
  rw [nonconstant (fun i => T i * U i x) nz,Finset.sum_div]
  exact Finset.sum_congr rfl fun j _ => mul_div_assoc _ _ _

end Toda.ProfileDet
