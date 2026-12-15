module

public import TodaNet.Support
public import TodaNet.EdgeSheet

/-! The whole subthreshold example for species one in a₄. -/
@[expose] public section
noncomputable section
namespace Toda.Net
open Filter Topology MeasureTheory Complex Toda.Domain Toda.Spectrum Toda.Regular
open Toda.Cyclic (single channel)
open Toda.Classical (particleMass particle_positive)
open Toda.CyclicLimit (Particle sheet)
open Toda.SimpleNet (Seed)
variable {h : ℕ} [NeZero h] {m : ℝ} {a b c : ZMod h} {ξ z : ℂ}

open Toda.WeakDomain Submodule
open Toda.PairNet (order positive swap)
open Toda.SimpleNet (space)

open scoped Real
open Toda.Classical (angle)

theorem zero_mode (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    eigenvalue m a ξ 0 ∧ multiplicity m a ξ 0 = 1 := by
  obtain ⟨u,ne,_,s,g⟩ := Modal.translation hm ha reg
  have hu : u ∈ rootSpace (matrix m a ξ) 0 := by
    rw [s]
    exact Submodule.subset_span (Set.mem_singleton _)
  refine ⟨⟨u,ne,?_⟩,?_⟩
  · change u ∈ {u | Modal.restricted (matrix m a ξ) 0 u 0}
    rwa [on_plane hm ha reg,← g]
  · have t : roots m a ξ 0 = rootSpace (matrix m a ξ) 0 := Modal.physical hm ha reg 0
    rw [multiplicity,t,s,span_eq]
    exact finrank_span_singleton ne

theorem third (hm : 0 < m) :
    particleMass m (1 : ZMod 5) ^ 2 < Cyclic.energy m (1 : ZMod 5) 3 := by
  have r : angle (1 : ZMod 5) = π/5 := by
    rw [angle,show (1:ZMod 5).val = 1 by decide]; norm_num
  have t : angle (3 : ZMod 5) = 3*(π/5) := by
    rw [angle,show (3:ZMod 5).val = 3 by decide]; push_cast; ring
  have s : Real.sin (π/5)^2 < 1/2 := by
    rw [Real.sin_sq,Real.cos_pi_div_five]
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num),Real.sqrt_nonneg 5]
  have c : Real.cos (2*(π/5)) = (√5-1)/4 := by
    rw [Real.cos_two_mul,Real.cos_pi_div_five]
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num)]
  have l : 3/4 < Real.sin (2*(π/5))^2 := by
    rw [Real.sin_sq,c]
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num),Real.sqrt_nonneg 5]
  rw [Cyclic.energy_sine,particleMass,particleMass,r,t,
    show π/5-3*(π/5) = -(2*(π/5)) by ring,Real.sin_neg,neg_sq,
    show 3*(π/5) = π-2*(π/5) by ring,Real.sin_pi_sub,mul_pow,mul_pow (2*m),mul_assoc]
  exact mul_lt_mul_of_pos_left (by nlinarith) (by positivity)

theorem fourth (hm : 0 < m) : Cyclic.κ m (1 : ZMod 5) 4 < 0 := by
  have p := particle_positive (show (4:ZMod 5) ≠ 0 by decide) hm
  have t : angle (1 : ZMod 5) - angle (4 : ZMod 5) = -(3*(π/5)) := by
    rw [angle,angle,show (1:ZMod 5).val = 1 by decide,show (4:ZMod 5).val = 4 by decide]
    push_cast
    ring
  rw [Cyclic.κ,t,Real.cos_neg]
  exact mul_neg_of_pos_of_neg p (Real.cos_neg_of_pi_div_two_lt_of_lt
    (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos]))

theorem a4_below (hm : 0 < m) (reg : ∀ j x, single m (1 : ZMod 5) ξ j x ≠ 0)
    {E : ℝ} (lt : E < particleMass m (1 : ZMod 5)^2) :
    eigenvalue m (1 : ZMod 5) ξ E ↔ E = 0 := by
  have ha : (1:ZMod 5) ≠ 0 := by decide
  refine ⟨?_,fun e => by rw [e,ofReal_zero]; exact (zero_mode hm ha reg).1⟩
  intro he
  obtain ⟨⟨b,hb⟩,e,p,q⟩ := (occurs hm ha reg (z := E)
    ((SimpleNet.real_mem_iff hm (by decide : 2 ≤ 5)).mpr lt)).mp he
  have all : ∀ i : ZMod 5, i ≠ 0 → i = 1 ∨ i = 2 ∨ i = 3 ∨ i = 4 := by decide
  have k := ofReal_injective e
  rcases all b hb with rfl|rfl|rfl|rfl
  · simpa [Cyclic.energy,Cyclic.κ] using k
  · exact ((Cyclic.a4_growth m hm).1.not_ge (le_of_lt (q.resolve_left (show (2 : ZMod 5) ≠ 1 by decide)))).elim
  · exact ((third hm).not_ge (le_trans (ge_of_eq k) lt.le)).elim
  · exact ((fourth hm).not_ge p.le).elim

end Toda.Net
