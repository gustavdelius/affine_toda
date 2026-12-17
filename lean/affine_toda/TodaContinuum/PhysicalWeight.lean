module

public import TodaResolvent.RegularSolve

/-! The cyclic edge weights are a constant plus two exponentially decaying
factors. No symmetry of the complex soliton shift is required. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Toda.Classical Toda.Cyclic Toda.Probe Complex Filter Topology
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

def free (h : ℕ) [NeZero h] (m : ℝ) : Matrix (ZMod h) (ZMod h) ℂ :=
  mass Toda.Classical.root (fun _ => 1) (m : ℂ)

theorem eigen (m : ℝ) (b i : ZMod h) :
    ∑ j, free h m i j * wave b j = (particleMass m b : ℂ)^2 * wave b i :=
  congrFun (mass_eigenvector b m) i

theorem free_entry (m : ℝ) (i l : ZMod h) :
    free h m i l = ∑ j, (m:ℂ)^2 * Probe.root j i * Probe.root j l := by
  have r (j k : ZMod h) : Toda.Classical.root (K := ℂ) j k = Probe.root j k := by
    simp only [Toda.Classical.root,Pi.sub_apply,Pi.single_apply,Probe.root,
      eq_sub_iff_add_eq,show k = j ↔ j = k from eq_comm, show k = j+1 ↔ j+1 = k from eq_comm]
  simp only [free,mass,Matrix.of_apply,r,one_mul,Finset.mul_sum,mul_assoc]

def amp (m : ℝ) (a j : ZMod h) (ξ : ℂ) :=
  -(particleMass m a : ℂ)^2 * wave a j * exp ξ

theorem weight_formula (reg : ∀ j x, single m a ξ j x ≠ 0) (j : ZMod h) (x : ℝ) :
    weight m (single m a ξ) j x - (m:ℂ)^2 =
      (Real.exp (particleMass m a*x):ℂ) * (amp m a j ξ * (single m a ξ j x)⁻¹^2) := by
  have n := reg j x
  have e : (m:ℂ)^2 * (single m a ξ j x ^ 2 -
      single m a ξ (j-1) x * single m a ξ (j+1) x) =
      (particleMass m a:ℂ)^2 * (wave a j * pulse a m 0 ξ x 0) := by
    unfold single
    rw [neighbours,← mul_assoc,dispersion]
  have p : pulse a m 0 ξ x 0 = (Real.exp (particleMass m a*x):ℂ) * exp ξ := by
    simp [pulse,Complex.exp_add]
  rw [p] at e
  unfold weight amp
  field_simp
  linear_combination -e

theorem inv_left (hm : 0 < m) (ha : a ≠ 0) (ξ : ℂ) (j : ZMod h) :
    Tendsto (fun x => (single m a ξ j x)⁻¹) atBot (𝓝 1) := by
  simpa [mode,κ,particleMass,angle,wave,single] using mode_left m a 0 ξ j hm ha

theorem inv_scaled (hm : 0 < m) (ha : a ≠ 0) (ξ : ℂ) (j : ZMod h) :
    Tendsto (fun x => (Real.exp (particleMass m a*x) : ℂ) * (single m a ξ j x)⁻¹)
      atTop (𝓝 (exp (-ξ) * wave (-a) j)) := by
  simpa [mode,κ,particleMass,angle,wave,single] using mode_right m a 0 ξ j hm ha

theorem inv_right (hm : 0 < m) (ha : a ≠ 0) (ξ : ℂ) (j : ZMod h) :
    Tendsto (fun x => (single m a ξ j x)⁻¹) atTop (𝓝 0) := by
  refine decaying (p := -particleMass m a) (l := exp (-ξ) * wave (-a) j)
    ((tendsto_const_mul_atBot_of_neg (neg_neg_of_pos (particle_positive ha hm))).mpr tendsto_id) ?_
  rw [neg_neg]
  exact inv_scaled hm ha ξ j

end Toda.Physical
