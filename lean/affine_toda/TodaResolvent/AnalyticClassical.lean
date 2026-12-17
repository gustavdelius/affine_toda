module

public import TodaResolvent.AnalyticVary
public import TodaAnalysis.Local

/-! Taylor coefficients of cyclic waves satisfy the spatial regularity and
termwise differentiation requirements of the Jordan-chain theorem. -/
@[expose] public section
noncomputable section
namespace Toda.HalfPlane
open Complex Filter Topology Toda.Regular Toda.Cyclic Toda.Domain Toda.Jordan
open scoped ContDiff
variable {z : ℂ} {f : ℂ → ℝ → ℂ}

theorem mixed (h : Expr z f) (n : ℕ) :
    ∃ g, Expr z g ∧ ∀ᶠ w in 𝓝 z, ∀ x,
      iteratedDeriv n (fun a => f a x) w = g w x ∧
      iteratedDeriv n (fun a => deriv (deriv (f a)) x) w = deriv (deriv (g w)) x := by
  induction n with
  | zero => exact ⟨f,h,Eventually.of_forall fun w x => by simp⟩
  | succ n ih =>
    obtain ⟨g,hg,eg⟩ := ih
    obtain ⟨q,hq,eq⟩ := variation hg
    refine ⟨q,hq,?_⟩
    filter_upwards [eventually_eventually_nhds.mpr eg,eq] with w ew hw
    intro x
    rw [iteratedDeriv_succ, iteratedDeriv_succ]
    have a : iteratedDeriv n (fun b => f b x) =ᶠ[𝓝 w] fun b => g b x :=
      ew.mono fun b e => (e x).1
    have b : iteratedDeriv n (fun b => deriv (deriv (f b)) x) =ᶠ[𝓝 w]
        fun b => deriv (deriv (g b)) x := ew.mono fun _ e => (e x).2
    exact ⟨a.deriv_eq.trans (hw.val x).deriv, b.deriv_eq.trans (hw.bend x).deriv⟩

theorem second_analytic (h : Expr z f) (x : ℝ) :
    AnalyticAt ℂ (fun w => deriv (deriv (f w)) x) z := by
  obtain ⟨_,_,t⟩ := variation h
  exact analyticAt_iff_eventually_differentiableAt.mpr
    (t.mono fun _ e => (e.bend x).differentiableAt)

variable {ι : Type*} {p : ℕ} {q : ι → ℝ → Taylor}

theorem smooth_coeff (d : ∀ i, Tails z p (q i)) (i : ι)
    (h : Expr z (fun w x => (d i).u x w)) (n : ℕ) :
    ContDiff ℝ ∞ (χ q n i) ∧
    ∀ x, deriv (deriv (χ q n i)) x =
      iteratedDeriv n (fun a => deriv (deriv (fun y => (d i).u y a)) x) z / n.factorial := by
  obtain ⟨g,hg,e⟩ := mixed h n
  have a : χ q n i = fun x => g z x / n.factorial := by
    funext x
    rw [normalized d, (e.self_of_nhds x).1]
  rw [a]
  refine ⟨(spatial hg z).div_const _,?_⟩
  intro x
  have r : deriv (fun x => g z x / (n.factorial:ℂ)) =
      fun x => deriv (g z) x / (n.factorial:ℂ) := funext fun x => deriv_div_const _
  rw [r,deriv_div_const,(e.self_of_nhds x).2]

theorem from_expr [Fintype ι] {V : ℝ → ι → ι → ℂ} (d : ∀ i, Tails z p (q i))
    (h : ∀ i, Expr z (fun w x => (d i).u x w))
    (sol : ∀ᶠ w in 𝓝 z, op V w (fun i x => (d i).u x w) = 0) : ClassicalFamily V d := by
  have c n i := contDiff_infty_iff_deriv.mp (smooth_coeff d i (h i) n).1
  have t n i := contDiff_infty_iff_deriv.mp (c n i).2
  refine ⟨fun n i => (c n i).1, fun n i => (t n i).1, fun n i => (t n i).2.continuous, ?_, ?_⟩
  · intro i x
    convert (second_analytic (h i) x).hasFPowerSeriesAt using 1
    ext n
    simp only [FormalMultilinearSeries.apply_eq_prod_smul_coeff, coeff,
      FormalMultilinearSeries.coeff_ofScalars, (smooth_coeff d i (h i) _).2]
  · exact fun i x => sol.mono fun w hw => congrFun (congrFun hw i) x

variable {h : ℕ} [NeZero h] (m : ℝ) (a b : ZMod h) (ξ : ℂ)
  {k A B : ℂ → ℂ}

theorem classical (reg : ∀ i x, single m a ξ i x ≠ 0)
    (ak : AnalyticAt ℂ k z) (aA : AnalyticAt ℂ A z) (aB : AnalyticAt ℂ B z)
    {V : ℝ → ZMod h → ZMod h → ℂ} {s : ZMod h → ℝ → Taylor}
    (d : ∀ i, Tails z p (s i))
    (rep : ∀ i x w, (d i).u x w = profile m a b ξ (k w) (A w) (B w) i x)
    (sol : ∀ᶠ w in 𝓝 z, op V w (profile m a b ξ (k w) (A w) (B w)) = 0) :
    ClassicalFamily V d := by
  apply from_expr d
  · intro i
    simp only [rep]
    exact profile_expr m a b ξ i reg ak aA aB
  · simpa only [rep] using! sol

end Toda.HalfPlane
