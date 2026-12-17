module

public import TodaSheet.Realize
public import TodaNet.Example

/-! Full spectrum and isolated spectrum of the physical cyclic graph. -/
@[expose] public section
noncomputable section
namespace Toda.Sheet
open Filter Topology MeasureTheory Toda.WeakDomain Toda.Modal
open Toda.CyclicLimit (Particle sheet first second kernel determinant good finite)
open Toda.Classical (particleMass)
open Toda.Weight (Aux)
open Toda.FreeMode (project assemble)
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

def ray (h : ℕ) [NeZero h] (m : ℝ) (z : ℂ) :=
  particleMass m (1 : ZMod h)^2 ≤ z.re ∧ z.im = 0

def level (m : ℝ) (a : ZMod h) (z : ℂ) :=
  ∃ i : Particle h, z = Cyclic.energy m a i.val ∧ 0 < Cyclic.κ m a i.val ∧
    (i.val = a ∨ 0 < Cyclic.signTest a i.val)

variable (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
include hm ha reg

theorem on_sheet (hz : z ∈ sheet h m) :
    z ∈ Net.spectrum m a ξ ↔ Net.eigenvalue m a ξ z := by
  rw [← Det.vanish hm ha reg hz,Net.spectrum,Set.mem_compl_iff,resolvent hm ha reg hz,not_ne_iff]

theorem isolated :
    Net.isolated m a ξ z ↔ z ∈ sheet h m ∧ Net.eigenvalue m a ξ z := by
  constructor
  · intro p
    have t := Net.off_ray hm ha reg p
    exact ⟨t,(on_sheet hm ha reg t).mp p.1⟩
  rintro ⟨t,e⟩
  refine ⟨Net.spectral e,?_⟩
  filter_upwards [Net.discrete hm ha reg t,
    mem_nhdsWithin_of_mem_nhds ((CyclicLimit.sheet_open h m).mem_nhds t)] with w n hw
  exact (resolvent hm ha reg hw).mpr (mt (Det.vanish hm ha reg hw).mp n)

theorem classification :
    z ∈ Net.spectrum m a ξ ↔ ray h m z ∨ level m a z := by
  by_cases p : z ∈ sheet h m
  · have n : ¬ ray h m z := by
      have q := (SimpleNet.sheet_iff hm (SimpleNet.two_le ha)).mp p
      exact fun t => q.elim (fun v => (not_lt.mpr t.1) v) (fun v => v t.2)
    rw [or_iff_right n,on_sheet hm ha reg p]
    exact Net.occurs hm ha reg p
  rw [SimpleNet.sheet_iff hm (SimpleNet.two_le ha)] at p
  push Not at p
  have e : (z.re : ℂ) = z := Complex.ext rfl (by simpa using p.2.symm)
  exact iff_of_true ((show z ∈ Net.spectrum m a ξ by simpa only [e] using Net.ray hm ha reg z.re p.1)) (Or.inl p)

theorem nonnegative (s : z ∈ Net.spectrum m a ξ) : z.im = 0 ∧ 0 ≤ z.re := by
  rcases (classification hm ha reg).mp s with p | ⟨i,rfl,_⟩
  · exact ⟨p.2,(sq_nonneg _).trans p.1⟩
  · rw [Complex.ofReal_im,Complex.ofReal_re,Cyclic.energy_sine]
    exact ⟨rfl,by positivity⟩

theorem isolated_levels :
    Net.isolated m a ξ z ↔ z.re < particleMass m (1 : ZMod h)^2 ∧ level m a z := by
  rw [isolated hm ha reg]
  constructor
  · rintro ⟨t,e⟩
    have q := (SimpleNet.sheet_iff hm (SimpleNet.two_le ha)).mp t
    exact ⟨q.resolve_right (not_not.mpr (nonnegative hm ha reg (Net.spectral e)).1),
      (Net.occurs hm ha reg t).mp e⟩
  rintro ⟨p,l⟩
  have t := (SimpleNet.sheet_iff hm (SimpleNet.two_le ha) (z := z)).mpr (Or.inl p)
  exact ⟨t,(Net.occurs hm ha reg t).mpr l⟩

theorem zero : Net.isolated m a ξ 0 ∧ Net.multiplicity m a ξ 0 = 1 := by
  have : Fact (1 < h) := ⟨SimpleNet.two_le ha⟩
  have p := Classical.particle_positive (one_ne_zero : (1 : ZMod h) ≠ 0) hm
  obtain ⟨e,t⟩ := Net.zero_mode hm ha reg
  exact ⟨(isolated hm ha reg).mpr ⟨(SimpleNet.sheet_iff hm (SimpleNet.two_le ha)).mpr
    (Or.inl (pow_pos p 2)),e⟩,t⟩

omit ha reg in
theorem a4 (r : ∀ j x, Cyclic.single m (1 : ZMod 5) ξ j x ≠ 0) :
    (↑(5/4*m^2:ℝ):ℂ) ∈ Net.resolventSet m (1 : ZMod 5) ξ :=
  (resolvent hm (by decide : (1 : ZMod 5) ≠ 0) r (PairNet.a4_sheet hm)).mpr (Det.a4 hm r)

end Toda.Sheet
