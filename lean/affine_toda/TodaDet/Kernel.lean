module

public import TodaDet.Scale
public import TodaDet.Weight

/-! The weighted traveling columns and the strictly lower kernel. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory Complex
open Toda.CyclicLimit (Particle sheet first second)
open Toda.Classical (particleMass particle_positive)
open Toda.ProfileDet (u y f)
variable {h : ℕ} [NeZero h] {m d R : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

def P (h : ℕ) [NeZero h] (d R : ℝ) (k : Particle h → ℝ) (s : Site h) (b : Particle h) :=
  second h s.1 s.2 b * front d R (k b) s.1

def Q (m : ℝ) (a : ZMod h) (ξ : ℂ) (R : ℝ) (k : Particle h → ℝ) (b : Particle h) (s : Site h) :=
  back (particleMass m a) R (k b) s.1 / (2 * (k b:ℂ)) * first m a ξ s.1 b s.2

def Y (m : ℝ) (a : ZMod h) (ξ z : ℂ) (R : ℝ) (s : Site h) (b : Particle h) :=
  g (particleMass m a) R s.1 * y m a ξ z s b

def L (m : ℝ) (a : ZMod h) (ξ : ℂ) (R : ℝ) (k : Particle h → ℝ) (s t : Site h) :=
  ∑ b, second h s.1 s.2 b * tri (particleMass m a) R (k b) s.1 t.1 * first m a ξ t.1 b t.2

theorem triangular (m : ℝ) (a : ZMod h) (ξ : ℂ) (R : ℝ) (k : Particle h → ℝ) (s t : Site h)
    (e : s.1 ≤ t.1) : L m a ξ R k s t = 0 := by
  simp only [L,strict _ _ _ e,mul_zero,zero_mul,Finset.sum_const_zero]

theorem kernel_eq (m : ℝ) (a : ZMod h) (ξ : ℂ) (R : ℝ)
    (kr : ∀ b, Regular.rate m b.val z = (k b:ℂ)) (s t : Site h) :
    g (particleMass m a) R s.1 * CyclicLimit.kernel m a ξ z s t * j (particleMass m a) R t.1 =
      L m a ξ R k s t + ∑ b, P h (particleMass m a) R k s b * Q m a ξ R k b t := by
  rw [CyclicLimit.kernel,Minor.entries,Finset.mul_sum,Finset.sum_mul,L,← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro b _
  rw [CyclicLimit.rates,kr,tri,P,Q,front,back]
  ring

theorem U₁ (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (b : Particle h) : BC (fun t : Site h => first m a ξ t.1 b t.2) := by
  obtain ⟨B,p,_,q⟩ := CyclicLimit.bounded hm ha reg
  exact ⟨CyclicLimit.first_cont hm ha reg b,B,p,fun _ => q _ _ _⟩

theorem U₂ (b : Particle h) : BC (fun t : Site h => second h t.1 t.2 b) := by
  have c : Continuous (fun t : Site h => second h t.1 t.2 b) := by
    apply continuous_prod_of_discrete_right.mpr
    intro i
    exact continuous_const (y := second h 0 i b)
  refine ⟨c,∑ i, ‖second h 0 i b‖,Finset.sum_nonneg (fun _ _ => norm_nonneg _),?_⟩
  intro t
  exact Finset.single_le_sum (f := fun i => ‖second h 0 i b‖) (fun _ _ => norm_nonneg _)
    (Finset.mem_univ t.2)

theorem Q_bound (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (close : ∀ b, |k b-R| ≤ particleMass m a/4) (b : Particle h) : BC (Q m a ξ R k b) := by
  unfold Q
  simp only [div_eq_mul_inv]
  exact (((back_bound (close b)).comp continuous_fst).mul (BC.const _)).mul (U₁ hm ha reg b)

theorem L_bound (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (pos : ∀ b, 0 < k b) (close : ∀ b, |k b-R| ≤ particleMass m a/4) :
    Minor.Good (L m a ξ R k) := by
  apply BC.good
  unfold Function.uncurry L
  apply BC.sum
  intro b
  have t : BC (fun p : Site h × Site h => tri (particleMass m a) R (k b) p.1.1 p.2.1) :=
    (tri_bound (close b) (pos b)).comp (g := fun p : Site h × Site h => (p.1.1,p.2.1))
      (by fun_prop)
  exact (((U₂ b).comp continuous_fst).mul t).mul ((U₁ hm ha reg b).comp continuous_snd)

end Toda.Det
