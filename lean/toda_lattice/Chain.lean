import Mathlib.MeasureTheory.Integral.Marginal
import Mathlib.Analysis.SpecialFunctions.Pow.NNReal
import Mathlib.MeasureTheory.Function.SpecialFunctions.Basic
import Mathlib.Tactic.Linarith
open MeasureTheory Finset
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {X I : Type} [MeasurableSpace X] {μ : Measure X} [IsFiniteMeasure μ]
  {b : X → ℝ≥0∞} {k : X → X → ℝ≥0∞} {γ C : ℝ} {M : ℕ}

theorem meas_sup {A : Type} {f : I → A → ℝ≥0∞} [MeasurableSpace A]
    (s : Finset I) (hf : ∀ i, Measurable (f i)) :
    Measurable (fun x => s.sup (fun i => f i x)) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    simp only [Finset.sup_insert]
    exact (hf i).sup ih

/-- Kernel hypotheses for integrating one more point. b accounts for the
fixed points and the distance cap. -/
structure Step (μ : Measure X) (b : X → ℝ≥0∞) (k : X → X → ℝ≥0∞)
    (γ C : ℝ) (M : ℕ) : Prop where
  base : Measurable b
  kernel : Measurable (Function.uncurry k)
  rate : 0 ≤ γ
  cost : ∀ {A : Type} (s : Finset A) (y : A → X), s.card ≤ M →
    (∫⁻ t, (b t ⊔ s.sup (fun i => k t (y i))) ^ γ ∂μ) ≤
      ENNReal.ofReal C

variable [LinearOrder I]

def link (b : X → ℝ≥0∞) (k : X → X → ℝ≥0∞) (s : Finset I)
    (x : I → X) (i : I) : ℝ≥0∞ :=
  b (x i) ⊔ (s.filter fun j => j < i).sup (fun j => k (x i) (x j))

def chain (b : X → ℝ≥0∞) (k : X → X → ℝ≥0∞) (γ : ℝ) (s : Finset I)
    (x : I → X) : ℝ≥0∞ := ∏ i ∈ s, link b k s x i ^ γ

omit [IsFiniteMeasure μ] in
theorem chain_meas (h : Step μ b k γ C M) (s : Finset I) :
    Measurable (chain b k γ s) := by
  unfold chain link
  apply Finset.measurable_prod
  intro i _
  apply Measurable.pow _ measurable_const
  apply (h.base.comp (measurable_pi_apply i)).sup
  apply meas_sup
  intro j
  exact h.kernel.comp (f := fun x : I → X => (x i,x j)) ((measurable_pi_apply i).prodMk (measurable_pi_apply j))

omit [MeasurableSpace X] in
theorem peel {a : I} {s : Finset I} (ha : ∀ i ∈ s, i < a) (x : I → X) (t : X) :
    chain b k γ (insert a s) (Function.update x a t) =
    (b t ⊔ s.sup (fun i => k t (x i))) ^ γ * chain b k γ s x := by
  have hn : a ∉ s := fun h => lt_irrefl a (ha _ h)
  rw [chain, prod_insert hn, chain]
  congr 1
  · have he : (insert a s).filter (fun j => j < a) = s := by
      ext j; simp only [mem_filter, mem_insert]; grind
    unfold link
    rw [he, Function.update_self]
    have ht := Finset.sup_congr (f := fun i => k t (Function.update x a t i))
      (g := fun i => k t (x i)) (rfl : s = s)
      (fun i hi => by rw [Function.update_of_ne (ha i hi).ne])
    rw [ht]
  · apply prod_congr rfl
    intro i hi
    have he : (insert a s).filter (fun j => j < i) = s.filter (fun j => j < i) := by
      ext j; simp only [mem_filter, mem_insert]; grind
    unfold link
    rw [he, Function.update_of_ne (ha i hi).ne]
    have ht := Finset.sup_congr (f := fun j => k (x i) (Function.update x a t j))
      (g := fun j => k (x i) (x j)) (rfl : s.filter (fun j => j < i) = _)
      (fun j hj => by rw [Function.update_of_ne (ha j (mem_filter.mp hj).1).ne])
    rw [ht]

theorem chain_bound (h : Step μ b k γ C M) (s : Finset I) (x : I → X) (hs : s.card ≤ M) :
    lmarginal (fun _ : I => μ) s (chain b k γ s) x ≤
      ENNReal.ofReal C ^ s.card := by
  induction s using Finset.induction_on_max with
  | empty =>
    simp [chain]
  | insert a s ha ih =>
    have hn : a ∉ s := fun hm => lt_irrefl a (ha _ hm)
    rw [card_insert_of_notMem hn] at hs
    let A := ENNReal.ofReal C
    rw [lmarginal_insert' _ (chain_meas h _) hn]
    have hu (y : I → X) :
        (∫⁻ t, chain b k γ (insert a s) (Function.update y a t) ∂μ) ≤ A * chain b k γ s y := by
      simp_rw [peel ha]
      have hm : Measurable (fun t => (b t ⊔ s.sup (fun i => k t (y i))) ^ γ) := by
        apply Measurable.pow _ measurable_const
        exact h.base.sup (meas_sup s (fun i => h.kernel.comp (measurable_id.prodMk measurable_const)))
      rw [lintegral_mul_const _ hm]
      exact mul_le_mul_left (h.cost s y (by omega)) _
    refine (lmarginal_mono (μ := fun _ : I => μ) (s := s) hu x).trans ?_
    have hf : A ≠ ⊤ := ENNReal.ofReal_ne_top
    unfold lmarginal at *
    rw [lintegral_const_mul' A _ hf]
    refine (mul_le_mul_right (ih (by omega)) A).trans (le_of_eq ?_)
    dsimp [A]
    rw [card_insert_of_notMem hn, pow_succ, mul_comm]

end Toda.NN
