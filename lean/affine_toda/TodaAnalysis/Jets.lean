module

public import TodaSpectral.ThetaCharge
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-! A finite Hirota series along an arbitrary direction. Weighting the
subsets by moments lets us transport the raw derivatives to another slice. -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
open Complex Filter Topology Toda.Theta

variable {N : Type*}

def move (c : Finset N → ℂ) (a : N → ℂ) (x : ℝ) (s : Finset N) :=
  c s * exp (slopes a s * x)

theorem move_zero (c : Finset N → ℂ) (a : N → ℂ) : move c a 0 = c := by
  funext s
  simp [move]

theorem move_comm (c : Finset N → ℂ) (a b : N → ℂ) (x y : ℝ) :
    move (move c a x) b y = move (move c b y) a x := by
  funext s
  exact mul_right_comm _ _ _

theorem move_add (c : Finset N → ℂ) (a : N → ℂ) (x y : ℝ) :
    move (move c a x) a y = move c a (x+y) := by
  funext s
  rw [move, move, move, mul_assoc, ← exp_add, ofReal_add, mul_add]

variable [Fintype N]

def moment (c : Finset N → ℂ) (a : N → ℂ) (r : Finset N → ℂ) (x : ℝ) :=
  exponentialSum (slopes a) (fun s => c s * r s) x

theorem moment_zero (c : Finset N → ℂ) (a : N → ℂ) (r : Finset N → ℂ) :
    moment c a r 0 = ∑ s, c s * r s := by
  simp [moment, exponentialSum]

theorem moment_eq (c : Finset N → ℂ) (a : N → ℂ) (r : Finset N → ℂ) (x : ℝ) :
    moment c a r x = ∑ s, move c a x s * r s := by
  unfold moment exponentialSum move
  exact Finset.sum_congr rfl fun s _ => mul_right_comm _ _ _

theorem moment_move (c : Finset N → ℂ) (a b : N → ℂ) (r : Finset N → ℂ) (x y : ℝ) :
    moment (move c a x) b r y = moment (move c b y) a r x := by
  rw [moment_eq, moment_eq, move_comm]

theorem moment_deriv (c : Finset N → ℂ) (a : N → ℂ) (r : Finset N → ℂ) (x : ℝ) :
    HasDerivAt (moment c a r) (moment c a (fun s => r s * slopes a s) x) x := by
  unfold moment
  simpa only [mul_assoc] using derivative_sum (slopes a) (fun s => c s * r s) x

theorem moment_analytic (c : Finset N → ℂ) (a : N → ℂ) (r : Finset N → ℂ) (x : ℝ) :
    AnalyticAt ℝ (moment c a r) x := by
  unfold moment exponentialSum
  refine Finset.analyticAt_fun_sum _ ?_
  intro s _
  have h : AnalyticAt ℝ (fun t : ℝ => slopes a s * (t : ℂ)) x :=
    analyticAt_const.mul (ofRealCLM.analyticAt _)
  exact analyticAt_const.mul (analyticAt_cexp.restrictScalars.comp h)

theorem moment_limit (c : Finset N → ℂ) (a : N → ℂ) (r : Finset N → ℂ)
    (ha : ∀ i, 0 < (a i).re) : Tendsto (moment c a r) atBot (𝓝 (c ∅ * r ∅)) := by
  have e : ∀ s : Finset N, s ≠ ∅ →
      Tendsto (fun x => (slopes a s - slopes a ∅).re * x) atBot atBot := by
    intro s hs
    refine (tendsto_const_mul_atBot_of_pos ?_).mpr tendsto_id
    simp only [slopes, Finset.sum_empty, sub_zero, re_sum]
    exact Finset.sum_pos (fun i _ => ha i) (Finset.nonempty_iff_ne_empty.mpr hs)
  have h := leading (slopes a) (fun s => c s * r s) ∅ atBot e
  unfold moment
  simpa only [show slopes a ∅ = 0 by simp [slopes], zero_mul, exp_zero, div_one] using h

/-- Both null directions have a decaying vacuum end, including for complex rapidities. -/
theorem light_positive {m : ℝ} {θ : ℂ} (hm : 0 < m) (ht : 0 < (cosh θ).re) :
    0 < ((m:ℂ)*cosh θ + m*sinh θ).re ∧ 0 < ((m:ℂ)*cosh θ - m*sinh θ).re := by
  have eq := congrArg Complex.re (two_cosh θ)
  rw [two_mul, add_re, add_re, exp_re, exp_re, neg_im, Real.cos_neg, ← add_mul] at eq
  have pos : 0 < Real.cos θ.im := by
    apply pos_of_mul_pos_right (a := Real.exp θ.re + Real.exp (-θ).re)
    · rw [← eq]
      exact add_pos ht ht
    · exact (add_pos (Real.exp_pos _) (Real.exp_pos _)).le
  rw [← mul_add, ← mul_sub, cosh_add_sinh, cosh_sub_sinh]
  simp only [mul_re, ofReal_re, ofReal_im, zero_mul, sub_zero, exp_re, neg_im, Real.cos_neg]
  exact ⟨mul_pos hm (mul_pos (Real.exp_pos _) pos), mul_pos hm (mul_pos (Real.exp_pos _) pos)⟩

end Toda.Hirota
