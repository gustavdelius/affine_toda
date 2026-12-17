module

public import TodaAnalysis.Stress
public import Mathlib.Analysis.Analytic.Uniqueness
public import Mathlib.Analysis.Calculus.MeanValue

/-! Continue a chiral conservation law across any characteristic zeros by
clearing the denominators. Only the evaluation point has to be regular. -/
@[expose] public section
noncomputable section
namespace Toda.Hirota
open Filter Topology Set

theorem zero_tail {f : ℝ → ℂ} (h : ∀ᶠ x in atBot, HasDerivAt f 0 x)
    (l : Tendsto f atBot (𝓝 0)) : ∀ᶠ x in atBot, f x = 0 := by
  obtain ⟨b,hb⟩ := eventually_atBot.mp h
  have hd : DifferentiableOn ℝ f (Iio b) :=
    fun x hx => (hb x (le_of_lt hx)).differentiableAt.differentiableWithinAt
  have hz : EqOn (deriv f) 0 (Iio b) := fun x hx => (hb x (le_of_lt hx)).deriv
  filter_upwards [eventually_lt_atBot b] with x hx
  have e : f =ᶠ[atBot] fun _ => f x := by
    filter_upwards [eventually_lt_atBot b] with y hy
    exact isOpen_Iio.is_const_of_deriv_eq_zero (convex_Iio b).isPreconnected hd hz hy hx
  exact tendsto_nhds_unique tendsto_const_nhds (l.congr' e)

private theorem propagate {f : ℝ → ℂ} (ha : ∀ x, AnalyticAt ℝ f x)
    (h : ∀ᶠ x in atBot, f x = 0) (z : ℝ) : f z = 0 := by
  obtain ⟨b,hb⟩ := eventually_atBot.mp h
  have e : f =ᶠ[𝓝 (b-1)] fun _ => 0 := by
    filter_upwards [gt_mem_nhds (show b-1 < b by linarith)] with x hx
    exact hb x (le_of_lt hx)
  have hf : AnalyticOnNhd ℝ f univ := fun x _ => ha x
  exact congrFun (hf.eq_of_eventuallyEq (fun _ _ => analyticAt_const) e) z

variable {h : ℕ} [NeZero h]

def numerator (T U V : ZMod h → ℂ) :=
  ∑ j, (V j * T (j+1) - U j * U (j+1)) *
    ∏ k ∈ Finset.univ.erase j, (T k * T (k+1))

theorem clear (T U V : ZMod h → ℂ) (ht : ∀ j, T j ≠ 0) :
    numerator T U V = stress T U V * ∏ j, (T j * T (j+1)) := by
  unfold numerator stress
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro j _
  rw [← Finset.mul_prod_erase _ (fun k => T k * T (k+1)) (Finset.mem_univ j),
    ← mul_assoc]
  congr 1
  field_simp [ht]


theorem stress_zero (T U V : ℝ → ZMod h → ℂ) (c : ZMod h → ℂ)
    (hc : ∀ j, c j ≠ 0)
    (ht : ∀ j x, AnalyticAt ℝ (fun y => T y j) x)
    (hu : ∀ j x, AnalyticAt ℝ (fun y => U y j) x)
    (hv : ∀ j x, AnalyticAt ℝ (fun y => V y j) x)
    (lt : ∀ j, Tendsto (fun y => T y j) atBot (𝓝 (c j)))
    (lu : ∀ j, Tendsto (fun y => U y j) atBot (𝓝 0))
    (lv : ∀ j, Tendsto (fun y => V y j) atBot (𝓝 0))
    (hd : ∀ x, (∀ j, T x j ≠ 0) →
      HasDerivAt (fun y => stress (T y) (U y) (V y)) 0 x)
    (z : ℝ) (hz : ∀ j, T z j ≠ 0) : stress (T z) (U z) (V z) = 0 := by
  have reg : ∀ᶠ x in atBot, ∀ j, T x j ≠ 0 :=
    eventually_all.mpr fun j => (lt j).eventually_ne (hc j)
  have lim : Tendsto (fun x => stress (T x) (U x) (V x)) atBot (𝓝 0) := by
    unfold stress
    rw [show (0:ℂ) = ∑ _j : ZMod h, (0:ℂ) by simp]
    apply tendsto_finsetSum
    intro j _
    simpa only [Pi.div_def, Pi.mul_def, Pi.sub_def, zero_div, zero_mul, sub_zero] using
      ((lv j).div (lt j) (hc j)).sub (((lu j).div (lt j) (hc j)).mul
        ((lu (j+1)).div (lt (j+1)) (hc (j+1))))
  have an (x : ℝ) : AnalyticAt ℝ (fun y => numerator (T y) (U y) (V y)) x := by
    unfold numerator
    refine Finset.analyticAt_fun_sum _ fun j _ => ?_
    exact (((hv j x).mul (ht (j+1) x)).sub ((hu j x).mul (hu (j+1) x))).mul
      (Finset.analyticAt_fun_prod _ fun k _ => (ht k x).mul (ht (k+1) x))
  have e : ∀ᶠ x in atBot, numerator (T x) (U x) (V x) = 0 := by
    filter_upwards [reg, zero_tail (reg.mono hd) lim] with x hx he
    rw [clear _ _ _ hx, he, zero_mul]
  have v := propagate an e z
  rw [clear _ _ _ hz] at v
  exact (mul_eq_zero.mp v).resolve_right
    (Finset.prod_ne_zero_iff.mpr fun j _ => mul_ne_zero (hz j) (hz (j+1)))

end Toda.Hirota
