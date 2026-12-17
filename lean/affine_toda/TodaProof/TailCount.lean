module

public import TodaProof.Tail
public import TodaProof.TailModes
public import Mathlib.LinearAlgebra.FiniteDimensional.Basic

/-! Completeness on the left from an asymptotic fundamental system.
Equal rates are grouped before testing the left L² condition. -/
@[expose] public section
noncomputable section
namespace Toda.Asymptotic
open Filter Topology MeasureTheory Complex Toda.Domain Submodule

variable {C ι : Type*} {heads : C → FieldVec ι}

/-- Input from asymptotic integration at −∞. The terms are a decaying
combination, a threshold combination and the occupied nonzero rates.
Each w z groups a single rate, with a nonzero vector after grouping.
Affine threshold data determine the threshold combination. -/
def Expansion (heads : C → FieldVec ι) (f : FieldVec ι) : Prop :=
  ∃ v ∈ span ℂ (Set.range heads), ∃ (g : FieldVec ι) (t u : ι → ℂ)
      (s : Finset ℂ) (w : ℂ → FieldVec ι) (a : ℂ → ι → ℂ),
    f = v + (g + ∑ z ∈ s, w z) ∧
    (∀ i, Tendsto (fun x : ℝ => g i x - x*t i) atBot (𝓝 (u i))) ∧
    (t = 0 → u = 0 → g = 0) ∧
    0 ∉ s ∧ (∀ z ∈ s, z.re ≤ 0) ∧ (∀ z ∈ s, a z ≠ 0) ∧
    ∀ z ∈ s, ∀ i, Tendsto (fun x : ℝ => exp (-z*x) * w z i x) atBot (𝓝 (a z i))

theorem span_left_mem (lh : ∀ c i, MemLp (heads c i) 2 leftMeasure)
    {v : FieldVec ι} (hv : v ∈ span ℂ (Set.range heads)) :
    ∀ i, MemLp (v i) 2 leftMeasure := by
  induction hv using Submodule.span_induction with
  | mem y hy => obtain ⟨c,rfl⟩ := hy; exact lh c
  | zero => exact fun _ => MemLp.zero
  | add x y _ _ hx hy => exact fun i => (hx i).add (hy i)
  | smul a x _ hx => exact fun i => (hx i).const_smul a

theorem left_member (lh : ∀ c i, MemLp (heads c i) 2 leftMeasure)
    {f : FieldVec ι} (l : ∀ i, MemLp (f i) 2 leftMeasure)
    (rep : Expansion heads f) : f ∈ span ℂ (Set.range heads) := by
  classical
  obtain ⟨v,hv,g,t,u,s,w,a,eq,hg,uniq,h0,hneg,ha,hm⟩ := rep
  have lim (i : ι) : Tendsto (fun x => g i x + ∑ z ∈ s, w z i x) far (𝓝 0) := by
    have h := tends_zero ((l i).sub (span_left_mem lh hv i))
    have q : f i - v i = fun x => g i x + ∑ z ∈ s, w z i x := by
      funext x
      simp only [eq, Pi.sub_apply, Pi.add_apply, add_sub_cancel_left, Finset.sum_apply]
    rwa [q] at h
  have es : s = ∅ := by
    by_contra ne
    obtain ⟨b,hb,hmin⟩ := s.exists_min_image (fun z => z.re) (Finset.nonempty_iff_ne_empty.mpr ne)
    apply ha b hb
    funext i
    exact fastest_with_threshold s b hb h0 (hneg b hb) hmin (fun z => w z i) (fun z => a z i)
      (g i) (t i) (u i) (fun z hz => (hm z hz i).mono_left far_le)
      ((hg i).mono_left far_le) (lim i)
  subst s
  simp only [Finset.sum_empty, add_zero] at lim eq
  have zero (i : ι) := threshold_zero (g i) (t i) (u i) ((hg i).mono_left far_le) (lim i)
  have e := uniq (funext fun i => (zero i).1) (funext fun i => (zero i).2)
  rw [eq, e, add_zero]
  exact hv

theorem left_span (K : Submodule ℂ (FieldVec ι))
    (l : ∀ f ∈ K, ∀ i, MemLp (f i) 2 leftMeasure)
    (lh : ∀ c i, MemLp (heads c i) 2 leftMeasure)
    (rep : ∀ f ∈ K, Expansion heads f) : K ≤ span ℂ (Set.range heads) :=
  fun f hf => left_member lh (l f hf) (rep f hf)

/-- The decaying vectors in the asymptotic integration theorem need not be
the distinguished channel solutions. Dimension comparison suffices. -/
theorem left_basis [Fintype C] (K : Submodule ℂ (FieldVec ι)) (seeds : C → FieldVec ι)
    (l : ∀ f ∈ K, ∀ i, MemLp (f i) 2 leftMeasure)
    (ls : ∀ c i, MemLp (seeds c i) 2 leftMeasure) (rep : ∀ f ∈ K, Expansion seeds f)
    (hm : ∀ c, heads c ∈ K) (hi : LinearIndependent ℂ heads) :
    K = span ℂ (Set.range heads) ∧ Module.finrank ℂ K = Fintype.card C := by
  classical
  have low : span ℂ (Set.range heads) ≤ K := span_le.mpr (Set.range_subset_iff.mpr hm)
  have high := left_span K l ls rep
  have := Module.Finite.span_of_finite ℂ (Set.finite_range seeds)
  have eq : span ℂ (Set.range heads) = span ℂ (Set.range seeds) := by
    apply Submodule.eq_of_le_of_finrank_le (low.trans high)
    rw [finrank_span_eq_card hi]
    exact finrank_range_le_card seeds
  have e := le_antisymm (high.trans eq.ge) low
  rw [e, finrank_span_eq_card hi]
  exact ⟨rfl,rfl⟩

end Toda.Asymptotic
