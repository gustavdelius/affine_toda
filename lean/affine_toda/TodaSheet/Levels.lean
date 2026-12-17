module

public import TodaSheet.Spectrum

/-! Finiteness, sector independence and the complete A₄ species-one spectrum. -/
@[expose] public section
noncomputable section
namespace Toda.Sheet
open Filter Topology MeasureTheory Toda.WeakDomain Toda.Modal
open Toda.CyclicLimit (Particle sheet first second kernel determinant good finite)
open Toda.Classical (particleMass)
open Toda.Weight (Aux)
open Toda.FreeMode (project assemble)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem finite_isolated : {z | Net.isolated m a ξ z}.Finite := by
  apply (Set.finite_range (fun i : Particle h => (Cyclic.energy m a i.val : ℂ))).subset
  intro z p
  obtain ⟨i,e,_⟩ := ((isolated_levels hm ha reg).mp p).2
  exact ⟨i,e.symm⟩

theorem sector {η : ℂ} (r : ∀ j x, Cyclic.single m a η j x ≠ 0) :
    Net.spectrum m a ξ = Net.spectrum m a η := by
  ext z
  rw [classification hm ha reg,classification hm ha r]

theorem union :
    Net.spectrum m a ξ = {z | ray h m z} ∪ {z | Net.isolated m a ξ z} := by
  ext z
  constructor
  · intro p
    by_cases t : z ∈ sheet h m
    · exact Or.inr ((isolated hm ha reg).mpr ⟨t,(on_sheet hm ha reg t).mp p⟩)
    rw [SimpleNet.sheet_iff hm (SimpleNet.two_le ha)] at t
    push Not at t
    exact Or.inl t
  · rintro (p|p)
    · exact (classification hm ha reg).mpr (Or.inl p)
    · exact p.1

omit ha reg in
theorem a4_spectrum (r : ∀ j x, Cyclic.single m (1 : ZMod 5) ξ j x ≠ 0) :
    Net.spectrum m (1 : ZMod 5) ξ = {0} ∪ {z | ray 5 m z} := by
  have a : (1:ZMod 5) ≠ 0 := by decide
  ext z
  constructor
  · intro p
    have q := (nonnegative hm a r p).1
    rcases le_or_gt (particleMass m (1 : ZMod 5)^2) z.re with b|b
    · exact Or.inr ⟨b,q⟩
    have e : (z.re : ℂ) = z := Complex.ext rfl (by simpa using q.symm)
    have h := (SimpleNet.sheet_iff hm (SimpleNet.two_le a) (z := z)).mpr (Or.inl b)
    have t := (on_sheet hm a r h).mp p
    have u := (Net.a4_below hm r b).mp (by rwa [e])
    exact Or.inl (show z = 0 by rw [← e,u,Complex.ofReal_zero])
  · rintro (p|p)
    · rw [show z = 0 from p]
      exact (zero hm a r).1.1
    · exact (classification hm a r).mpr (Or.inl p)

end Toda.Sheet
