module

public import TodaDet.OdeFeatureSpace

/-! The weighted Birman–Schwinger kernel is the pairing of two bounded,
continuous maps to a finite sum of Lebesgue L² spaces on the whole sheet. -/
@[expose] public section
noncomputable section
namespace Toda.Feature
open MeasureTheory Toda.CyclicLimit
open scoped ComplexConjugate

variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ z : ℂ}

theorem realize (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, Cyclic.single m a ξ j x ≠ 0)
    (hz : z ∈ sheet h m) :
    ∃ (U V : ℝ × Fin h → Space h) (D : ℝ),
      Continuous U ∧ Continuous V ∧ (∀ s, ‖U s‖ ≤ D) ∧ (∀ s, ‖V s‖ ≤ D) ∧
      ∀ s t, inner ℂ (U s) (V t) = CyclicLimit.kernel m a ξ z s t := by
  let k := rates h m z
  let A (i : Particle h) (s : ℝ × Fin h) := conj (second h s.1 s.2 i)
  let B (i : Particle h) (s : ℝ × Fin h) := first m a ξ s.1 i s.2
  have hk (i) : 0 < (k i).re := PairNet.positive hz i
  have hc (i) : 0 < (conj (k i)).re := hk i
  have c (i) : Continuous (A i) := by
    apply continuous_prod_of_discrete_right.mpr
    intro j
    exact continuous_const (y := conj (second h 0 j i))
  obtain ⟨D,_,l,r⟩ := CyclicLimit.bounded hm ha reg
  have p (i s) : ‖A i s‖ ≤ D := by
    unfold A
    rw [Complex.norm_conj]
    exact l _ _ _
  have q (i s) : ‖B i s‖ ≤ D := r _ _ _
  obtain ⟨E,u⟩ := bundle_bound (k := fun i => conj (k i)) hc p
  obtain ⟨F,v⟩ := bundle_bound hk q
  refine ⟨bundle (fun i => conj (k i)) hc A,bundle k hk B,max E F,
    bundle_cont (k := fun i => conj (k i)) hc c,bundle_cont (A := B) hk (first_cont hm ha reg),
    fun s => le_max_of_le_left (u s),fun s => le_max_of_le_right (v s),?_⟩
  intro s t
  rw [PiLp.inner_apply,CyclicLimit.kernel,Minor.entries]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [bundle,PiLp.toLp_apply,A,B,inner_smul_left,inner_smul_right,
    starRingEnd_self_apply,green (hk i)]
  unfold k
  ring

end Toda.Feature
