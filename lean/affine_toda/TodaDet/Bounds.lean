module

public import TodaContinuum.Limit
public import TodaDet.Data
public import TodaContinuum.MinorAction

/-! Bounded continuous scalar factors on the auxiliary space. -/
@[expose] public section
noncomputable section
namespace Toda.Det
open Filter Topology MeasureTheory Complex
open Toda.CyclicLimit (Particle sheet first second)
open Toda.Classical (particleMass particle_positive)
open Toda.ProfileDet (u y f)
variable {h : ℕ} [NeZero h] {m d R : ℝ} {a : ZMod h} {ξ z : ℂ} {k : Particle h → ℝ}

variable {α β C : Type*} [TopologicalSpace α] [TopologicalSpace β]
    {v w : α → ℂ}

structure BC (v : α → ℂ) : Prop where
  cont : Continuous v
  bound : ∃ B : ℝ, 0 ≤ B ∧ ∀ x, ‖v x‖ ≤ B

theorem BC.mul (p : BC v) (q : BC w) : BC (fun x => v x * w x) := by
  obtain ⟨B,b,hb⟩ := p.bound
  obtain ⟨D,t,hd⟩ := q.bound
  refine ⟨p.cont.mul q.cont,B*D,mul_nonneg b t,fun x => ?_⟩
  rw [norm_mul]
  exact mul_le_mul (hb _) (hd _) (norm_nonneg _) b

theorem BC.const (a : ℂ) : BC (fun _ : α => a) :=
  ⟨continuous_const,‖a‖,norm_nonneg _,fun _ => le_rfl⟩

theorem BC.comp (p : BC v) {g : β → α} (hg : Continuous g) : BC (fun t => v (g t)) := by
  obtain ⟨B,b,hb⟩ := p.bound
  exact ⟨p.cont.comp hg,B,b,fun t => hb _⟩

theorem BC.uniform [Fintype C] {V : C → α → ℂ} (p : ∀ c, BC (V c)) :
    ∃ B : ℝ, 0 ≤ B ∧ ∀ c x, ‖V c x‖ ≤ B := by
  choose b hb t using fun c => (p c).bound
  exact ⟨∑ c, b c, Finset.sum_nonneg fun i _ => hb i,fun c x =>
    (t c x).trans (Finset.single_le_sum (f := b) (fun i _ => hb i) (Finset.mem_univ c))⟩

theorem BC.sum [Fintype C] {V : C → α → ℂ} (p : ∀ c, BC (V c)) :
    BC (fun x => ∑ c, V c x) := by
  choose b hb t using fun c => (p c).bound
  exact ⟨continuous_finsetSum _ fun c _ => (p c).cont,∑ c, b c,Finset.sum_nonneg fun i _ => hb i,
    fun x => norm_sum_le_of_le _ fun c _ => t c x⟩

theorem BC.integrable [MeasurableSpace α] [BorelSpace α] {μ : Measure α}
    [IsFiniteMeasure μ] (p : BC v) : Integrable v μ := by
  obtain ⟨B,_,hb⟩ := p.bound
  exact Integrable.of_bound p.cont.aestronglyMeasurable B (Eventually.of_forall hb)

theorem BC.good {K : α → α → ℂ} (p : BC (Function.uncurry K)) : Minor.Good K := by
  obtain ⟨B,b,hb⟩ := p.bound
  exact ⟨p.cont,B,b,fun s t => hb (s,t)⟩

end Toda.Det
