module

public import TodaContinuum.Fourier
public import TodaContinuum.PhysicalFactors
public import TodaContinuum.MinorBirman

/-! Factorization of the cyclic perturbation in Fourier coordinates.
The free propagator has only the nonconstant channels. The intermediate
finite index enumerates the physical matrix entries before rotation. -/
@[expose] public section
noncomputable section
namespace Toda.CyclicLimit
open Filter Topology MeasureTheory Matrix Toda.Modal
open Toda.Classical (particleMass particle_positive)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

abbrev Particle (h : ℕ) := {b : ZMod h // b ≠ 0}

def first (m : ℝ) (a : ZMod h) (ξ : ℂ) (x : ℝ) : Matrix (Particle h) (Fin h) ℂ :=
  Matrix.of fun b j => ((modes h)⁻¹ * Matrix.of (Physical.U m a ξ x)) b.val (ZMod.finEquiv h j)

def second (h : ℕ) [NeZero h] (_x : ℝ) : Matrix (Fin h) (Particle h) ℂ :=
  Matrix.of fun j b => modes h (ZMod.finEquiv h j) b.val

theorem factors (m : ℝ) (a : ZMod h) (ξ : ℂ) (x : ℝ) (b c : Particle h) :
    (Physical.density (particleMass m a) x : ℂ) * (first m a ξ x * second h x) b c =
      change (modes h)⁻¹ (modes h) (Regular.matrix m a ξ) x b.val c.val -
        (diagonal (fun i => (particleMass m i : ℂ)^2) : Matrix (ZMod h) (ZMod h) ℂ) b.val c.val := by
  have d := diagonalize h m 0
  simp_rw [dispersion] at d
  rw [← d,change,← Matrix.sub_apply,← Matrix.sub_mul,← Matrix.mul_sub]
  rw [Matrix.mul_apply]
  let f (j : ZMod h) := ((modes h)⁻¹ * Matrix.of (Physical.U m a ξ x)) b.val j * modes h j c.val
  have e : ∑ j : Fin h, first m a ξ x b j * second h x j c = ∑ j, f j :=
    Equiv.sum_comp (ZMod.finEquiv h).toEquiv f
  rw [e,Finset.mul_sum,Matrix.mul_apply]
  apply Finset.sum_congr rfl
  intro j _
  unfold f
  rw [← mul_assoc]
  congr 1
  rw [Matrix.mul_apply,Matrix.mul_apply,Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  change _ = _ * Physical.delta m a ξ i j x
  rw [Physical.factor,mul_left_comm]
  rfl

theorem first_cont (hm : 0 < m) (ha : a ≠ 0)
    (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) (b : Particle h) :
    Continuous (fun t : ℝ × Fin h => first m a ξ t.1 b t.2) := by
  apply continuous_prod_of_discrete_right.mpr
  intro j
  simp only [first,Matrix.of_apply,Matrix.mul_apply]
  exact continuous_finsetSum _ fun i _ =>
    (Physical.continuous_U hm ha reg i (ZMod.finEquiv h j)).const_mul _

theorem bounded (hm : 0 < m) (ha : a ≠ 0)
    (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0) :
    ∃ D : ℝ, 0 ≤ D ∧ (∀ x j b, ‖second h x j b‖ ≤ D) ∧
      ∀ x b j, ‖first m a ξ x b j‖ ≤ D := by
  obtain ⟨C,p,t⟩ := Physical.bounded_U hm ha reg
  let B (b : ZMod h) := ∑ i, ‖(modes h)⁻¹ b i‖ * C
  have bp (b) : 0 ≤ B b := by unfold B; positivity
  let D := ∑ i : ZMod h, ∑ j : ZMod h, ‖modes h i j‖
  have dp : 0 ≤ D := by unfold D; positivity
  refine ⟨max D (∑ i, B i),le_max_of_le_left dp,?_,?_⟩
  · intro x j b
    apply le_max_of_le_left
    exact (Finset.single_le_sum (f := fun k => ‖modes h (ZMod.finEquiv h j) k‖)
      (fun _ _ => norm_nonneg _) (Finset.mem_univ b.val)).trans
        (Finset.single_le_sum (f := fun i => ∑ k, ‖modes h i k‖) (fun _ _ => by positivity)
          (Finset.mem_univ (ZMod.finEquiv h j)))
  · intro x b j
    apply le_max_of_le_right
    refine le_trans ?_ (Finset.single_le_sum (f := B) (fun i _ => bp i) (Finset.mem_univ b.val))
    simp only [first,Matrix.of_apply,Matrix.mul_apply,B]
    refine norm_sum_le_of_le _ fun i _ => ?_
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_left (t x _ _) (norm_nonneg _)

end Toda.CyclicLimit
