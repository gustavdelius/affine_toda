module

public import TodaNet.Direct

/-! For an actual bound mode, use the first two coefficients of
the incoming family and the nonzero growing part of the second. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
open Toda.SimpleNet (Seed)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

open Toda.Asymptotic (left_mem edge_growth)

theorem retained (reg : ∀ j x, single m a ξ j x ≠ 0)
    (d : Data m a b ξ z 1) :
    ∃ s : Seed (lifted m a ξ z) z 1 (rate m b z) (rate m b z) (channel b) (channel b),
      s.u = incoming m a b ξ z := by
  have cf : ClassicalFamily (lifted m a ξ z) d.tails := by
    refine {d.classical with solves := ?_}
    intro i x
    filter_upwards [d.near] with w hw
    simp only [d.exactWave]
    have t (y : ℝ) : ∑ j, incoming m a b ξ w j y = 0 := by
      rw [as_wave _ _ _ _ _ reg]
      exact Physical.reconstruct_sum _ y
    have e : op (lifted m a ξ z) w (incoming m a b ξ w) =
        op (matrix m a ξ) w (incoming m a b ξ w) := by
      funext j y
      simp only [op,applyV,lifted,add_mul,Finset.sum_add_distrib,← Finset.mul_sum,t,mul_zero,add_zero]
    rw [e,hw.1]
    rfl
  have smooth (n : ℕ) : χ d.q n ∈ twice (ZMod h) :=
    fun i => ⟨cf.df n i,cf.dg n i,cf.ch n i⟩
  have l (n : ℕ) : χ d.q n ∈ square (ZMod h) leftMeasure := fun i => left_mem (d.tails i) n
  have u : χ d.q 0 = incoming m a b ξ z := by
    funext i x
    rw [← d.exactWave]
    exact ((d.tails i).expansion x).coeff_zero 1
  have ar : AnalyticAt ℂ (X m a b) z := by
    rw [← d.common 0]
    exact (d.tails 0).factor
  have ord : analyticOrderAt (X m a b) z = (1:ℕ) := by
    rw [← d.common 0]
    exact (d.tails 0).order
  obtain ⟨B,hb,v⟩ := edge_growth d.tails d.common ar ord
  refine ⟨⟨χ d.q 0,χ d.q 1,le_rfl,smooth 0,l 0,(relations cf).1,smooth 1,l 1,by simp,
    fun _ => ⟨fun i => square_integrable (d.tails i) Nat.zero_lt_one,(relations cf).2 0⟩,
    ?_,d.grow z,B,hb,?_,?_⟩,u⟩
  · rw [u]
    exact fun j => (d.near.self_of_nhds.2.2 j).1
  · intro i
    simpa only [d.exactGrow] using v i
  · exact fun j => (d.near.self_of_nhds.2.2 j).2

end Toda.Net
