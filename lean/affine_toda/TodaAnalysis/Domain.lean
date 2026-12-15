module

public import TodaAnalysis.Schrodinger
public import TodaAnalysis.HalfLines
public import Mathlib.Tactic.LinearCombination

/-! Analytic eigenfunctions give chains in the domains of powers of A − z. -/
@[expose] public section
noncomputable section
namespace Toda.Domain
open Toda.Jordan Filter Topology MeasureTheory

variable {ι : Type*} {z : ℂ} {p : ℕ} {q : ι → ℝ → Taylor}
  {V : ℝ → ι → ι → ℂ}

def χ (q : ι → ℝ → Taylor) (n : ℕ) (i : ι) (x : ℝ) := (q i x).coeff n

private theorem weighted (d : ∀ i, Tails z p (q i)) (x : ℝ) (v : ι → ℂ) (t : Finset ι) :
    ∃ P : Taylor, HasFPowerSeriesAt (fun a => ∑ j ∈ t, v j * (d j).u x a) P z ∧
      ∀ n, P.coeff n = ∑ j ∈ t, v j * χ q n j x := by
  classical
  induction t using Finset.induction_on with
  | empty =>
    refine ⟨series (fun _ => 0), hasFPowerSeriesAt_iff.mpr ?_, fun n => by simp [coeff]⟩
    exact Eventually.of_forall fun a => by simp [coeff, hasSum_zero]
  | @insert j t hj ih =>
    obtain ⟨P,hP,eq⟩ := ih
    simp only [Finset.sum_insert hj]
    refine ⟨_, (((d j).expansion x).const_smul (c := v j)).add hP, fun n => ?_⟩
    change v j * χ q n j x + P.coeff n = _
    rw [eq]

variable [Fintype ι]

/-- Local analytic solution with Taylor expansion valid through two spatial derivatives. -/
structure ClassicalFamily (V : ℝ → ι → ι → ℂ) (d : ∀ i, Tails z p (q i)) : Prop where
  df : ∀ n i x, DifferentiableAt ℝ (χ q n i) x
  dg : ∀ n i x, DifferentiableAt ℝ (deriv (χ q n i)) x
  ch : ∀ n i, Continuous (deriv (deriv (χ q n i)))
  twice : ∀ i x, HasFPowerSeriesAt (fun a => deriv (deriv (fun y => (d i).u y a)) x)
    (series (fun n => deriv (deriv (χ q n i)) x)) z
  solves : ∀ i x, ∀ᶠ a in 𝓝 z, op V a (fun j y => (d j).u y a) i x = 0

variable {d : ∀ i, Tails z p (q i)}

theorem relations (h : ClassicalFamily V d) :
    op V z (χ q 0) = 0 ∧ ∀ n, op V z (χ q (n+1)) = χ q n := by
  have r (n : ℕ) (i : ι) (x : ℝ) :
      op V z (χ q n) i x = shift (fun k => χ q k i x) n := by
    obtain ⟨P,hP,eq⟩ := weighted d x (V x i) Finset.univ
    have hs := (hP.sub (((d i).expansion x).const_smul (c := z))).sub (h.twice i x)
    have he := hs.eq_formalMultilinearSeries_of_eventually
      (shifted ((d i).expansion x) (ContinuousLinearMap.id ℂ ℂ)) (by
        filter_upwards [h.solves i x] with a ha
        simp only [op, applyV] at ha
        simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, ContinuousLinearMap.id_apply]
        linear_combination ha)
    have u := congrArg (fun Q : Taylor => Q.coeff n) he
    change P.coeff n - z * χ q n i x -
      (series (fun k => deriv (deriv (χ q k i)) x)).coeff n =
      (series (shift (fun k => χ q k i x))).coeff n at u
    rw [eq, coeff, coeff] at u
    exact u
  exact ⟨funext fun i => funext (r 0 i), fun n => funext fun i => funext (r (n+1) i)⟩

def powerDomain (V : ℝ → ι → ι → ℂ) (z : ℂ) (n : ℕ) (u : FieldVec ι) : Prop :=
  ∀ k < n, domain ((op V z)^[k] u)

theorem chain_member (pot : Potential V) (h : ClassicalFamily V d) {n : ℕ} (hn : n < p) :
    powerDomain V z (n+1) (χ q n) ∧ (op V z)^[n+1] (χ q n) = 0 := by
  obtain ⟨head, step⟩ := relations h
  have l (j) (hj : j < p) : L2 (χ q j) := fun i => square_integrable (d i) hj
  have dom (j) (hj : j < p) : domain (χ q j) := by
    apply graph_domain pot z (h.df j) (h.dg j) (h.ch j) (l j hj)
    cases j with
    | zero => rw [head]; exact fun i => MemLp.zero
    | succ j => rw [step]; exact l j (by omega)
  induction n with
  | zero =>
    refine ⟨fun k hk => ?_, head⟩
    have e : k = 0 := by omega
    rw [e]
    exact dom 0 hn
  | succ n ih =>
    obtain ⟨prev, zero⟩ := ih (by omega)
    constructor
    · intro k hk
      cases k with
      | zero => exact dom _ hn
      | succ k =>
        rw [Function.iterate_succ_apply, step]
        exact prev k (by omega)
    · rw [Function.iterate_succ_apply, step, zero]

theorem chain_neutral (pot : Potential V) (h : ClassicalFamily V d) (hp : 1 < p)
    (hs : ∀ x i j, V x i j = V x j i) :
    (∫ x, ∑ i, χ q 0 i x * χ q 0 i x) = 0 := by
  have a : domain (χ q 0) := (chain_member pot h (show 0 < p by omega)).1 0 (by decide)
  have b : domain (χ q 1) := (chain_member pot h hp).1 0 (by decide)
  obtain ⟨head, step⟩ := relations h
  refine self_orthogonal V z hs a b
    (fun i x => (h.df 0 i x).hasDerivAt) (fun i x => (h.dg 0 i x).hasDerivAt)
    (fun i x => (h.df 1 i x).hasDerivAt) (fun i x => (h.dg 1 i x).hasDerivAt) ?_ ?_
  · intro i x
    exact (sub_eq_zero.mp (congrFun (congrFun head i) x)).symm
  · intro i x
    have e := congrFun (congrFun (step 0) i) x
    simp only [op, applyV] at e
    linear_combination -e

end Toda.Domain
