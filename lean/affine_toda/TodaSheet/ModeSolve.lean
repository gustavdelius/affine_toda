module

public import TodaSheet.ModeRecover
public import TodaSheet.ModeWeak
public import TodaResolvent.RegularShape

/-! From scalar weak Green inverses to a right inverse on the sum-zero plane. -/
@[expose] public section
noncomputable section
namespace Toda.FreeMode
open Filter MeasureTheory Toda.Domain Toda.WeakDomain Toda.Modal Toda.CyclicLimit
open Toda.Classical (wave wave_mem particleMass)
variable {h : ℕ} [NeZero h] {m : ℝ} {z : ℂ}

def synthesis (u : Particle h → ℝ → ℂ) (i : ZMod h) :=
  blend (fun b : Particle h => modes h i b.val) u

theorem diagonal (m : ℝ) (u : Particle h → ℝ → ℂ) (i : ZMod h) (x : ℝ) :
    applyV (fun _ j l => Physical.free h m j l) (synthesis u) i x =
      ∑ b : Particle h, (particleMass m b.val : ℂ)^2 * modes h i b.val * u b x := by
  simp only [applyV,synthesis,blend,Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun b _ => ?_
  simp only [← mul_assoc,← Finset.sum_mul]
  exact congrArg (fun t => t * u b x) (Physical.eigen m b.val i)

theorem equation {f : State (ZMod h)} (hf : f ∈ plane h)
    {u w : Particle h → ℝ → ℂ}
    (d : ∀ b, ∀ᵐ x, w b x = (Regular.rate m b.val z)^2 * u b x - project b f x)
    (i : ZMod h) :
    ∀ᵐ x, synthesis w i x = applyV (fun _ j l => Physical.free h m j l) (synthesis u) i x -
      z * synthesis u i x - f i x := by
  filter_upwards [ae_all_iff.mpr d,recover_ae hf i] with x e t
  rw [diagonal,← t]
  simp only [synthesis,blend,Finset.mul_sum,← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [e b]
  linear_combination -modes h i b.val * u b x * Regular.dispersion m b.val z

theorem solve {R : Particle h → H →L[ℂ] H}
    (s : ∀ b (f : H), ∃ u v w : ℝ → ℂ, H2 u v w ∧ R b f =ᵐ[volume] u ∧
      ∀ᵐ x, w x = (Regular.rate m b.val z)^2 * u x - f x)
    {f : State (ZMod h)} (hf : f ∈ plane h) :
    Graph (fun _ i j => Physical.free h m i j) z (assemble R f) f := by
  choose u v w p q d using fun b => s b (project b f)
  refine ⟨synthesis u,synthesis v,synthesis w,
    fun i => h2 (fun b : Particle h => modes h i b.val) p,?_,equation hf d⟩
  intro i
  rw [formula]
  filter_upwards [combine_ae (fun b : Particle h => modes h i b.val)
    (fun b => R b (project b f)),ae_all_iff.mpr q] with x a e
  rw [a]
  exact Finset.sum_congr rfl fun b _ => congrArg (fun t => modes h i b.val * t) (e b)

end Toda.FreeMode
