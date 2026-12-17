module

public import TodaProof.Operator
public import TodaProof.TailEdge
public import TodaProof.Left

/-! From analytic channel data to a basis of the differential root space.
The remaining homogeneous ODE problem is to bound the dimension on the left. -/
@[expose] public section
noncomputable section
namespace Toda.Spectrum
open Filter Topology MeasureTheory Toda.Domain Toda.Asymptotic Toda.Jordan Submodule

variable {C ι : Type*} [Fintype C] [Fintype ι] {V : ℝ → ι → ι → ℂ}
  {z : ℂ} {p : C → ℕ} {q : C → ι → ℝ → Taylor}

structure Channels (V : ℝ → ι → ι → ℂ) (z : ℂ) (p : C → ℕ) (q : C → ι → ℝ → Taylor) where
  tails : ∀ c i, Tails z (p c) (q c i)
  classical : ∀ c, ClassicalFamily V (tails c)
  X : C → ℂ → ℂ
  common : ∀ c i, (tails c i).X = X c
  analytic : ∀ c, AnalyticAt ℂ (X c) z
  order : ∀ c, analyticOrderAt (X c) z = p c
  κ : C → ℂ
  pos : ∀ c, 0 < (κ c).re
  e : C → ι → ℂ
  independent : LinearIndependent ℂ e
  incoming : ∀ c i, Tendsto (fun x : ℝ => Complex.exp (-κ c*x) * (tails c i).u x z)
    atBot (𝓝 (e c i))
  outgoing : ∀ c i, Tendsto (fun x : ℝ => Complex.exp (-κ c*x) * (tails c i).G x z)
    atTop (𝓝 (e c i))

theorem heads (d : Channels V z p q) : LinearIndependent ℂ (fun c => χ (q c) 0) := by
  apply left_independent (κ := d.κ) d.independent
  intro c i
  have e (x) : χ (q c) 0 i x = (d.tails c i).u x z := ((d.tails c i).expansion x).coeff_zero 1
  simp_rw [e]
  exact d.incoming c i

omit [Fintype C] in
theorem smooth (d : Channels V z p q) (c : C) (j : ℕ) : χ (q c) j ∈ twice ι :=
  fun i => ⟨(d.classical c).df j i, (d.classical c).dg j i, (d.classical c).ch j i⟩

def LeftBound (V : ℝ → ι → ι → ℂ) (z : ℂ) (n : ℕ) : Prop :=
  ∀ K : Submodule ℂ (FieldVec ι), (∀ f ∈ K, f ∈ twice ι ∧ f ∈ square ι leftMeasure ∧
    op V z f = 0) → FiniteDimensional ℂ K ∧ Module.finrank ℂ K ≤ n

theorem complete (d : Channels V z p q) (bound : LeftBound V z (Fintype.card C)) :
    let w := fun c => χ (q c)
    roots V z = (block w p : Set (FieldVec ι)) ∧
    LinearIndependent ℂ (vectors w p) ∧ Module.finrank ℂ (block w p) = ∑ c, p c := by
  intro w
  obtain ⟨T,hT⟩ := extension V z
  have ch : Chains T w := by
    constructor
    · intro c
      exact (hT _ (smooth d c 0)).trans (relations (d.classical c)).1
    · intro c j
      exact (hT _ (smooth d c _)).trans ((relations (d.classical c)).2 j)
  have li : LinearIndependent ℂ (fun c => w c 0) := heads d
  refine ⟨?_, truncated ch li p, dimension ch li p⟩
  let L := twice ι ⊓ square ι leftMeasure
  let R := twice ι ⊓ square ι volume
  have left (c j) : w c j ∈ L := ⟨smooth d c j, fun i => left_mem (d.tails c i) j⟩
  have le : R ≤ L := fun _ hf =>
    ⟨hf.1, fun i => (hf.2 i).mono_measure Measure.restrict_le_self⟩
  rw [transfer V z T hT]
  refine exhaust_left ch L R le ?_ ?_ ?_ ?_
  · apply span_le.mpr
    rintro _ ⟨c,rfl⟩
    exact left _ _
  · let K := LinearMap.ker T ⊓ L
    have low : span ℂ (Set.range (fun c => w c 0)) ≤ K := by
      apply span_le.mpr
      rintro _ ⟨c,rfl⟩
      exact ⟨ch.head c, left c 0⟩
    obtain ⟨fin,high⟩ := bound K (fun f hf =>
      ⟨hf.2.1, hf.2.2, (hT f hf.2.1).symm.trans (LinearMap.mem_ker.mp hf.1)⟩)
    exact (Submodule.eq_of_le_of_finrank_le low (by rw [finrank_span_eq_card li]; exact high)).ge
  · apply span_le.mpr
    rintro _ ⟨⟨c,j⟩,rfl⟩
    exact ⟨smooth d c j, fun i => square_integrable (d.tails c i) j.isLt⟩
  · rw [disjoint_def]
    intro x hx hr
    unfold edge at hx
    obtain ⟨a,rfl⟩ := (mem_span_range_iff_exists_fun ℂ).mp hx
    have zero := edge_independent d.tails d.common d.analytic d.order d.independent d.outgoing
      d.pos a (fun i => (hr.2 i).mono_measure Measure.restrict_le_self)
    exact Finset.sum_eq_zero fun c _ => by rw [zero, zero_smul]

end Toda.Spectrum
